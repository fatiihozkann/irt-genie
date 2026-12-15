# IRT-GENIE: Network-Constrained In-Silico Item Response Theory
# and Optimal Scale Assembly
#
# Core R module implementing:
#   1. Exact Samejima (1969) Graded Response Model (GRM) item/test information
#   2. Domain-general lexical intensity & valence feature extraction + VIF screening
#   3. Embedding-derived EGA / UVA / bootEGA network features
#   4. Regularized in-silico GRM parameter calibration (log-slope & log-spacing thresholds)
#   5. Joint network-constrained MILP scale assembly (Rglpk) + baseline/oracle comparators

suppressPackageStartupMessages({
  library(EGAnet)
  library(glmnet)
  library(Rglpk)
  library(Matrix)
})

#' Exact Samejima (1969) Graded Response Model Item Fisher Information
#'
#' Computes Fisher item information across a latent trait grid under the
#' standard logistic GRM parameterization (D = 1.0, matching `mirt`).
#'
#' @param a Positive scalar discrimination parameter.
#' @param b_vec Numeric vector of strictly increasing threshold parameters (length C - 1).
#' @param theta_grid Numeric vector of latent trait evaluation points.
#' @return Numeric vector of Fisher information values at `theta_grid`.
grm_item_info <- function(a, b_vec, theta_grid) {
  b_vec <- sort(as.numeric(b_vec))
  M <- length(b_vec)
  Q <- length(theta_grid)
  p_star <- matrix(0, nrow = Q, ncol = M + 2)
  p_star[, 1] <- 1.0
  p_star[, M + 2] <- 0.0
  for (m in seq_len(M)) {
    eta <- a * (theta_grid - b_vec[m])
    p_star[, m + 1] <- 1.0 / (1.0 + exp(-eta))
  }
  info <- numeric(Q)
  for (k in seq_len(M + 1)) {
    p_hi <- p_star[, k]
    p_lo <- p_star[, k + 1]
    pk <- pmax(p_hi - p_lo, 1e-12)
    dp_hi <- a * p_hi * (1.0 - p_hi)
    dp_lo <- a * p_lo * (1.0 - p_lo)
    dpk <- dp_hi - dp_lo
    info <- info + (dpk^2) / pk
  }
  info
}

#' Compute Item Information Matrix Across a Pool of Items
#'
#' @param a_vec Numeric vector of length P.
#' @param b_mat Numeric matrix (P x M) of thresholds.
#' @param theta_grid Numeric vector of length Q.
#' @return Matrix (P x Q) of Fisher information values.
grm_info_matrix <- function(a_vec, b_mat, theta_grid) {
  P <- length(a_vec)
  Q <- length(theta_grid)
  out <- matrix(0, nrow = P, ncol = Q)
  for (j in seq_len(P)) {
    out[j, ] <- grm_item_info(a_vec[j], b_mat[j, ], theta_grid)
  }
  out
}

#' Extract Domain-General Lexical Intensity, Hedging, and Polarity Cues
#'
#' Extracts surface psycholinguistic cues without construct-label leakage and
#' provides Variance Inflation Factor (VIF) diagnostics.
#'
#' @param texts Character vector of item statements.
#' @return Data frame of numeric lexical features (n x 6).
extract_lexical_intensity_cues <- function(texts) {
  txt <- tolower(as.character(texts))
  words_list <- strsplit(gsub("[^a-z' ]", " ", txt), "\\s+")
  n_words <- vapply(words_list, function(w) sum(nzchar(w)), numeric(1))
  n_chars <- nchar(gsub("\\s+", "", txt))

  count_patterns <- function(patterns) {
    pat <- paste0("\\b(", paste(patterns, collapse = "|"), ")\\b")
    vapply(gregexpr(pat, txt, perl = TRUE), function(m) {
      if (length(m) == 1 && m[1] == -1) 0L else length(m)
    }, integer(1))
  }

  high_freq_words <- c(
    "always", "constantly", "never", "completely", "extremely", "every",
    "deeply", "thrive", "terrified", "overwhelmed", "meticulous", "obsessed",
    "readily", "ahead", "daily", "all", "everything"
  )
  mild_hedge_words <- c(
    "sometimes", "occasionally", "somewhat", "slightly", "tend", "often",
    "minor", "small", "usually", "generally", "easily", "frequent", "frequently"
  )
  pos_social_words <- c(
    "enjoy", "love", "kind", "empathy", "empathetic", "help", "helping",
    "forgive", "share", "organized", "efficiently", "accuracy", "schedule",
    "routine", "curious", "creative", "explore", "exploring", "energized",
    "friends", "enthusiastic", "compassionate", "trustworthy", "cooperative"
  )
  neg_distress_words <- c(
    "not", "no", "anxious", "worry", "worrying", "sad", "down", "upset",
    "stressed", "stress", "unease", "dread", "nervous", "mood", "uncertain",
    "fear", "depressed", "insecure", "irritable", "angry", "bored"
  )

  high_freq_quant <- count_patterns(high_freq_words)
  mild_hedging_quant <- count_patterns(mild_hedge_words)
  social_pos_cue <- count_patterns(pos_social_words)
  neg_distress_cue <- count_patterns(neg_distress_words)
  log_word_count <- log(pmax(n_words, 1))
  char_per_word <- n_chars / pmax(n_words, 1)

  data.frame(
    high_freq_quant = as.numeric(high_freq_quant),
    mild_hedging_quant = as.numeric(mild_hedging_quant),
    social_pos_cue = as.numeric(social_pos_cue),
    neg_distress_cue = as.numeric(neg_distress_cue),
    log_word_count = as.numeric(log_word_count),
    char_per_word = as.numeric(char_per_word),
    stringsAsFactors = FALSE
  )
}

#' Compute Variance Inflation Factors (VIF) for a Feature Matrix
#'
#' @param X Numeric matrix or data.frame.
#' @return Named numeric vector of VIF values.
compute_vif <- function(X) {
  X <- as.data.frame(X)
  p <- ncol(X)
  vifs <- numeric(p)
  names(vifs) <- colnames(X)
  for (j in seq_len(p)) {
    fit <- lm(X[, j] ~ ., data = X[, -j, drop = FALSE])
    r2 <- summary(fit)$r.squared
    vifs[j] <- 1.0 / max(1.0 - r2, 1e-8)
  }
  vifs
}

#' Compute Embedding-Derived EGA, UVA wTO, Network Loadings, and bootEGA Features
#'
#' Follows AI-GENIE convention where rows of `emb_matrix` are embedding
#' dimensions (D) and columns are items (P).
#'
#' @param emb_matrix Numeric matrix (D x P).
#' @param ega_model Character: "TMFG" or "glasso".
#' @param boot_iter Integer number of bootEGA resamples (default 100).
#' @param uva_cutoff Numeric wTO threshold for redundancy flagging (default 0.20).
#' @param seed Random seed for bootEGA reproducibility.
#' @return List containing `ega`, `wc`, `net_loading`, `centroid_cos`, `wto_mat`, `stability`, `uva`.
compute_embedding_network_features <- function(emb_matrix,
                                               ega_model = "TMFG",
                                               boot_iter = 100,
                                               uva_cutoff = 0.20,
                                               seed = 42) {
  P <- ncol(emb_matrix)
  if (is.null(colnames(emb_matrix))) {
    colnames(emb_matrix) <- paste0("V", seq_len(P))
  }
  item_ids <- colnames(emb_matrix)

  ega_obj <- EGAnet::EGA(
    data = emb_matrix,
    model = ega_model,
    algorithm = "walktrap",
    plot.EGA = FALSE,
    verbose = FALSE
  )
  wc <- as.integer(ega_obj$wc)
  names(wc) <- item_ids

  nl_obj <- EGAnet::net.loads(ega_obj)$std
  nl_mat <- as.matrix(nl_obj)
  nl_mat <- nl_mat[item_ids, , drop = FALSE]
  dom_nl <- apply(abs(nl_mat), 1, max, na.rm = TRUE)
  names(dom_nl) <- item_ids

  uva_obj <- EGAnet::UVA(
    data = emb_matrix,
    cut.off = uva_cutoff,
    reduce = FALSE,
    auto = TRUE,
    verbose = FALSE
  )
  wto_mat <- as.matrix(uva_obj$wto$matrix)
  wto_mat <- wto_mat[item_ids, item_ids, drop = FALSE]
  diag(wto_mat) <- 0

  # Within-community cosine similarity to community centroid
  emb_norm <- sweep(emb_matrix, 2, sqrt(colSums(emb_matrix^2)) + 1e-12, "/")
  centroid_cos <- numeric(P)
  names(centroid_cos) <- item_ids
  for (c_id in unique(wc[!is.na(wc)])) {
    idx <- which(wc == c_id)
    if (length(idx) == 1) {
      centroid_cos[idx] <- 1.0
    } else {
      c_vec <- rowMeans(emb_norm[, idx, drop = FALSE])
      c_vec <- c_vec / (sqrt(sum(c_vec^2)) + 1e-12)
      centroid_cos[idx] <- as.numeric(crossprod(emb_norm[, idx, drop = FALSE], c_vec))
    }
  }

  # bootEGA item stability (dimension-resampling per AI-GENIE)
  boot_iter_num <- as.numeric(boot_iter)
  seed_num <- as.numeric(seed)
  if (length(boot_iter_num) != 1L || !is.finite(boot_iter_num) || boot_iter_num < 1) {
    stop("boot_iter must be a finite positive scalar.")
  }
  if (length(seed_num) != 1L || !is.finite(seed_num)) {
    stop("seed must be a finite scalar.")
  }
  set.seed(as.integer(seed_num))
  boot_obj <- tryCatch({
    EGAnet::bootEGA(
      data = emb_matrix,
      model = ega_model,
      algorithm = "walktrap",
      iter = boot_iter_num,
      type = "resampling",
      ncores = 1,
      plot.typicalStructure = FALSE,
      verbose = FALSE,
      seed = seed_num
    )
  }, error = function(e) {
    stop("EGAnet::bootEGA() failed in compute_embedding_network_features(): ",
         conditionMessage(e), call. = FALSE)
  })

  st_raw <- tryCatch(
    boot_obj$stability$item.stability$item.stability$empirical.dimensions,
    error = function(e) NULL
  )
  if (is.null(st_raw) || length(st_raw) == 0L) {
    stop("Failed to extract item stability vector from EGAnet::bootEGA() output.",
         call. = FALSE)
  }
  if (is.null(names(st_raw)) || !all(item_ids %in% names(st_raw))) {
    stop("Extracted bootEGA item stability names do not cover all item_ids.",
         call. = FALSE)
  }
  stab <- as.numeric(st_raw[item_ids])
  if (length(stab) != P || any(!is.finite(stab)) || any(stab < 0 | stab > 1)) {
    stop("Extracted bootEGA item stability contains invalid or out-of-range values.",
         call. = FALSE)
  }
  names(stab) <- item_ids

  list(
    ega = ega_obj,
    wc = wc,
    net_loading = dom_nl,
    centroid_cos = centroid_cos,
    wto_mat = wto_mat,
    stability = stab,
    uva = uva_obj
  )
}

#' Fit In-Silico Regularized GRM Parameter Calibrator
#'
#' Parameterizes GRM items via log(a), mean threshold location b_bar, and
#' strictly positive log-threshold spacings log(b_{m+1} - b_m).
#'
#' @param X_features Numeric feature matrix (N_items x D_features).
#' @param a_emp Numeric vector of empirical discriminations.
#' @param b_mat_emp Numeric matrix (N_items x M) of ordered empirical thresholds.
#' @param alpha Elastic-net mixing parameter (0 = ridge, 1 = lasso).
#' @param pca_dims Optional integer number of SVD/PCA components if embedding cols are tagged.
#' @param emb_cols Optional logical or integer index of dense embedding columns in X_features.
#' @param nfolds CV folds for lambda selection.
#' @param seed Random seed.
#' @param cue_cols Optional integer vector of interpretable cue column indices in `X_features` to receive `cue_penalty`.
#' @param cue_penalty Numeric penalty multiplier applied to `cue_cols` in `glmnet::cv.glmnet()` (default 0.08).
#' @return Fitted calibrator object for `predict_insilico_irt()`.
fit_insilico_irt <- function(X_features,
                             a_emp,
                             b_mat_emp,
                             alpha = 0.0,
                             pca_dims = NULL,
                             emb_cols = NULL,
                             nfolds = 5,
                             seed = 42,
                             cue_cols = NULL,
                             cue_penalty = 0.08) {
  X_raw <- as.matrix(X_features)
  storage.mode(X_raw) <- "numeric"
  M <- ncol(b_mat_emp)

  is_cue_raw <- rep(FALSE, ncol(X_raw))
  if (!is.null(cue_cols) && length(cue_cols) > 0L) {
    is_cue_raw[cue_cols] <- TRUE
  }

  # Optional leakage-free SVD compression of dense embedding block inside training fold
  pca_info <- NULL
  if (!is.null(pca_dims) && !is.null(emb_cols) && length(emb_cols) > pca_dims) {
    emb_tr <- X_raw[, emb_cols, drop = FALSE]
    other_tr <- X_raw[, -emb_cols, drop = FALSE]
    emb_center <- colMeans(emb_tr)
    emb_centered <- sweep(emb_tr, 2, emb_center, "-")
    sv <- svd(emb_centered, nu = pca_dims, nv = pca_dims)
    emb_scores <- emb_centered %*% sv$v[, seq_len(pca_dims), drop = FALSE]
    colnames(emb_scores) <- paste0("EmbPC_", seq_len(pca_dims))
    X_design <- cbind(other_tr, emb_scores)
    is_cue_design <- c(is_cue_raw[-emb_cols], rep(FALSE, pca_dims))
    pca_info <- list(
      emb_cols = emb_cols,
      emb_center = emb_center,
      v = sv$v[, seq_len(pca_dims), drop = FALSE],
      pca_dims = pca_dims
    )
  } else {
    X_design <- X_raw
    is_cue_design <- is_cue_raw
  }

  pen_factors <- ifelse(is_cue_design, as.numeric(cue_penalty), 1.0)

  # Standardize design columns using training-fold moments only
  col_means <- colMeans(X_design)
  col_sds <- apply(X_design, 2, sd)
  col_sds[is.na(col_sds) | col_sds < 1e-8] <- 1.0
  X_scaled <- scale(X_design, center = col_means, scale = col_sds)

  y_log_a <- log(pmax(as.numeric(a_emp), 0.1))
  b_sorted <- t(apply(b_mat_emp, 1, sort))
  y_b_mean <- rowMeans(b_sorted)
  y_log_deltas <- matrix(0, nrow = nrow(b_sorted), ncol = M - 1)
  for (m in seq_len(M - 1)) {
    y_log_deltas[, m] <- log(pmax(b_sorted[, m + 1] - b_sorted[, m], 0.05))
  }

  fit_one <- function(y, offset_seed) {
    set.seed(seed + offset_seed)
    glmnet::cv.glmnet(
      x = X_scaled,
      y = y,
      alpha = alpha,
      penalty.factor = pen_factors,
      nfolds = min(nfolds, length(y)),
      standardize = FALSE
    )
  }

  fit_a <- fit_one(y_log_a, 1)
  fit_b <- fit_one(y_b_mean, 2)
  fit_deltas <- lapply(seq_len(M - 1), function(m) fit_one(y_log_deltas[, m], 10 + m))

  # Compute training-fold in-sample prediction dispersion ratio for optional empirical Bayes variance matching
  pred_b_tr <- as.numeric(predict(fit_b, newx = X_scaled, s = "lambda.min"))
  sd_ratio_b <- sd(y_b_mean) / max(sd(pred_b_tr), 1e-6)

  list(
    fit_a = fit_a,
    fit_b = fit_b,
    fit_deltas = fit_deltas,
    M = M,
    pca_info = pca_info,
    col_means = col_means,
    col_sds = col_sds,
    mean_b_tr = mean(y_b_mean),
    sd_ratio_b = min(max(sd_ratio_b, 1.0), 2.5)
  )
}

#' Predict In-Silico GRM Parameters and Item Information Matrix
#'
#' @param fit_obj Fitted object from `fit_insilico_irt()`.
#' @param X_new Numeric matrix of features for held-out items.
#' @param theta_grid Numeric vector for information evaluation.
#' @param match_b_variance Logical: rescale predicted b_bar dispersion to match training SD (reduces ridge shrinkage attenuation).
#' @param subscale_vec Optional vector of subscale/construct labels for within-subscale dispersion restoration.
#' @param target_within_sd Optional positive target SD for `b_mean_hat` within each subscale in `subscale_vec`.
#' @return List with `a_hat`, `b_mean_hat`, `b_mat_hat`, and `info_mat_hat`.
predict_insilico_irt <- function(fit_obj,
                                 X_new,
                                 theta_grid = seq(-3, 3, by = 0.1),
                                 match_b_variance = FALSE,
                                 subscale_vec = NULL,
                                 target_within_sd = NULL) {
  X_raw <- as.matrix(X_new)
  storage.mode(X_raw) <- "numeric"

  if (!is.null(fit_obj$pca_info)) {
    pi <- fit_obj$pca_info
    emb_te <- X_raw[, pi$emb_cols, drop = FALSE]
    other_te <- X_raw[, -pi$emb_cols, drop = FALSE]
    emb_centered <- sweep(emb_te, 2, pi$emb_center, "-")
    emb_scores <- emb_centered %*% pi$v
    colnames(emb_scores) <- paste0("EmbPC_", seq_len(pi$pca_dims))
    X_design <- cbind(other_te, emb_scores)
  } else {
    X_design <- X_raw
  }

  X_scaled <- sweep(X_design, 2, fit_obj$col_means, "-")
  X_scaled <- sweep(X_scaled, 2, fit_obj$col_sds, "/")

  log_a_hat <- as.numeric(predict(fit_obj$fit_a, newx = X_scaled, s = "lambda.min"))
  a_hat <- pmin(pmax(exp(log_a_hat), 0.35), 4.5)

  b_mean_hat <- as.numeric(predict(fit_obj$fit_b, newx = X_scaled, s = "lambda.min"))
  if (match_b_variance) {
    b_mean_hat <- fit_obj$mean_b_tr + fit_obj$sd_ratio_b * (b_mean_hat - mean(b_mean_hat))
  }
  if (!is.null(subscale_vec) && !is.null(target_within_sd) && target_within_sd > 0) {
    for (sc in unique(subscale_vec)) {
      idx_sc <- which(subscale_vec == sc)
      if (length(idx_sc) >= 2L) {
        sd_sc <- stats::sd(b_mean_hat[idx_sc])
        if (!is.na(sd_sc) && sd_sc > 1e-6) {
          mu_sc <- mean(b_mean_hat[idx_sc])
          stretch <- min(as.numeric(target_within_sd) / sd_sc, 3.0)
          b_mean_hat[idx_sc] <- mu_sc + stretch * (b_mean_hat[idx_sc] - mu_sc)
        }
      }
    }
  }

  M <- fit_obj$M
  n_new <- nrow(X_scaled)
  deltas_hat <- matrix(0, nrow = n_new, ncol = M - 1)
  for (m in seq_len(M - 1)) {
    ld <- as.numeric(predict(fit_obj$fit_deltas[[m]], newx = X_scaled, s = "lambda.min"))
    deltas_hat[, m] <- pmin(pmax(exp(ld), 0.15), 3.0)
  }

  # Reconstruct centered ordered thresholds b_{j1} < ... < b_{jM} whose mean equals b_mean_hat
  b_mat_hat <- matrix(0, nrow = n_new, ncol = M)
  for (j in seq_len(n_new)) {
    raw_b <- c(0, cumsum(deltas_hat[j, ]))
    b_mat_hat[j, ] <- raw_b - mean(raw_b) + b_mean_hat[j]
  }

  info_mat_hat <- grm_info_matrix(a_hat, b_mat_hat, theta_grid)

  list(
    a_hat = a_hat,
    b_mean_hat = b_mean_hat,
    b_mat_hat = b_mat_hat,
    info_mat_hat = info_mat_hat
  )
}

#' Solve Joint Network-Constrained MILP Optimal Scale Assembly (Single Subscale)
#'
#' Selects K items maximizing Test Information (Maximin Broadband or Target-Weighted)
#' subject to pairwise UVA conflict constraints and bootEGA stability gating.
#'
#' @param info_mat Numeric matrix (P_sub x Q) of item information across `theta_grid`.
#' @param target_k Integer number of items to select.
#' @param wto_mat Numeric symmetric matrix (P_sub x P_sub) of wTO redundancy values.
#' @param wto_cutoff Numeric wTO conflict cutoff (default 0.20).
#' @param stability_vec Optional numeric vector of bootEGA stabilities (length P_sub).
#' @param stability_cutoff Numeric stability threshold (default 0.75).
#' @param theta_grid Numeric vector of length Q.
#' @param mode Character: "maximin_broadband", "weighted_integral", "high_cutoff", "low_cutoff".
#' @param lambda_maximin Weight on maximin floor vs. weighted integral objective in [0, 1].
#' @param active_theta_range Numeric length-2 vector defining floor constraint window.
#' @return List with `selected_idx`, `status`, `effective_wto`, `obj_val`.
irt_genie_select_subscale <- function(info_mat,
                                      target_k,
                                      wto_mat = NULL,
                                      wto_cutoff = 0.20,
                                      stability_vec = NULL,
                                      stability_cutoff = 0.75,
                                      theta_grid = seq(-3, 3, by = 0.1),
                                      mode = c("maximin_broadband", "weighted_integral", "high_cutoff", "low_cutoff"),
                                      lambda_maximin = 0.70,
                                      active_theta_range = c(-2.0, 2.0)) {
  mode <- match.arg(mode)
  P <- nrow(info_mat)
  Q <- ncol(info_mat)
  if (target_k >= P) {
    return(list(selected_idx = seq_len(P), status = 0L, effective_wto = Inf, obj_val = NA_real_))
  }

  # Stability eligibility mask with graceful fallback if fewer than target_k items pass threshold
  eligible <- rep(TRUE, P)
  if (!is.null(stability_vec)) {
    eligible <- stability_vec >= stability_cutoff
    if (sum(eligible) < target_k) {
      ord <- order(stability_vec, decreasing = TRUE)
      eligible[ord[seq_len(min(P, target_k))]] <- TRUE
    }
  }

  # Define target theta weights w(theta) and floor window
  if (mode == "maximin_broadband") {
    w_obj <- ifelse(theta_grid >= active_theta_range[1] & theta_grid <= active_theta_range[2], 1.0, 0.15)
    w_obj <- w_obj / sum(w_obj)
    floor_idx <- which(theta_grid >= active_theta_range[1] & theta_grid <= active_theta_range[2])
    eff_lambda <- lambda_maximin
  } else if (mode == "weighted_integral") {
    w_obj <- dnorm(theta_grid, mean = 0, sd = 1)
    w_obj <- w_obj / sum(w_obj)
    floor_idx <- which(theta_grid >= -1.5 & theta_grid <= 1.5)
    eff_lambda <- 0.0
  } else if (mode == "high_cutoff") {
    w_obj <- ifelse(theta_grid >= 1.0 & theta_grid <= 2.5, 1.0, 0.05)
    w_obj <- w_obj / sum(w_obj)
    floor_idx <- which(theta_grid >= 1.2 & theta_grid <= 2.4)
    eff_lambda <- lambda_maximin
  } else if (mode == "low_cutoff") {
    w_obj <- ifelse(theta_grid >= -2.5 & theta_grid <= -1.0, 1.0, 0.05)
    w_obj <- w_obj / sum(w_obj)
    floor_idx <- which(theta_grid >= -2.4 & theta_grid <= -1.2)
    eff_lambda <- lambda_maximin
  }

  # Weighted mean information per item
  item_w_info <- as.numeric(info_mat %*% w_obj)

  # Attempt MILP with progressive wTO relaxation if conflict graph makes quota infeasible
  wto_try <- c(wto_cutoff, seq(wto_cutoff + 0.02, 0.60, by = 0.02), Inf)

  for (curr_wto in wto_try) {
    # Decision vars: z_1, ..., z_P (binary), eta (continuous >= 0)
    n_vars <- P + 1L
    obj <- c((1.0 - eff_lambda) * item_w_info, eff_lambda)
    types <- c(rep("B", P), "C")

    rows_list <- list()
    dirs <- character(0)
    rhs <- numeric(0)

    # 1. Exact quota sum(z) == target_k
    r_quota <- rep(0, n_vars)
    r_quota[seq_len(P)] <- 1
    rows_list[[length(rows_list) + 1]] <- r_quota
    dirs <- c(dirs, "==")
    rhs <- c(rhs, target_k)

    # 2. Stability exclusion constraints
    if (any(!eligible)) {
      for (j in which(!eligible)) {
        r_stab <- rep(0, n_vars)
        r_stab[j] <- 1
        rows_list[[length(rows_list) + 1]] <- r_stab
        dirs <- c(dirs, "==")
        rhs <- c(rhs, 0)
      }
    }

    # 3. Pairwise UVA wTO conflict constraints: z_i + z_j <= 1
    if (!is.null(wto_mat) && is.finite(curr_wto)) {
      for (i in seq_len(P - 1)) {
        for (j in seq((i + 1), P)) {
          if (wto_mat[i, j] >= curr_wto) {
            r_conf <- rep(0, n_vars)
            r_conf[i] <- 1
            r_conf[j] <- 1
            rows_list[[length(rows_list) + 1]] <- r_conf
            dirs <- c(dirs, "<=")
            rhs <- c(rhs, 1)
          }
        }
      }
    }

    # 4. Maximin floor constraints: sum_j I_j(theta_q) z_j - eta >= 0
    if (eff_lambda > 0 && length(floor_idx) > 0) {
      for (q in floor_idx) {
        r_fl <- c(info_mat[, q], -1.0)
        rows_list[[length(rows_list) + 1]] <- r_fl
        dirs <- c(dirs, ">=")
        rhs <- c(rhs, 0)
      }
    }

    mat <- do.call(rbind, rows_list)
    sol <- Rglpk::Rglpk_solve_LP(
      obj = obj,
      mat = mat,
      dir = dirs,
      rhs = rhs,
      types = types,
      max = TRUE
    )

    if (sol$status == 0L) {
      z_sol <- round(sol$solution[seq_len(P)])
      return(list(
        selected_idx = which(z_sol == 1),
        status = sol$status,
        effective_wto = curr_wto,
        obj_val = sol$optimum
      ))
    }
  }

  # Emergency fallback (should never trigger because curr_wto = Inf has no conflicts)
  ord <- order(item_w_info, decreasing = TRUE)
  list(selected_idx = ord[seq_len(target_k)], status = -1L, effective_wto = Inf, obj_val = NA_real_)
}

#' Standard AI-GENIE Heuristic Baseline Selector (Greedy UVA + bootEGA + Top Network Loading)
#'
#' Mirrors AIGENIE::reduce_redundancy_uva + iterative stability + top-K ranking by
#' embedding network loading (without IRT location/information optimization).
aigenie_baseline_select_subscale <- function(emb_sub,
                                             net_loading_sub,
                                             target_k,
                                             uva_cutoff = 0.20,
                                             stability_sub = NULL,
                                             stability_cutoff = 0.75) {
  P <- ncol(emb_sub)
  if (is.null(colnames(emb_sub))) {
    colnames(emb_sub) <- paste0("V", seq_len(P))
  }
  ids <- colnames(emb_sub)
  names(net_loading_sub) <- ids

  # Iterative greedy UVA removal matching AI-GENIE
  curr_mat <- emb_sub
  for (sweep in seq_len(20)) {
    if (ncol(curr_mat) <= target_k) break
    uva_res <- tryCatch({
      EGAnet::UVA(
        data = curr_mat,
        cut.off = uva_cutoff,
        reduce = TRUE,
        reduce.method = "remove",
        auto = TRUE,
        verbose = FALSE
      )
    }, error = function(e) NULL)
    if (is.null(uva_res) || is.null(uva_res$redundant) || length(uva_res$redundant) == 0) break
    if (is.null(uva_res$reduced_data) || is.null(ncol(uva_res$reduced_data)) || ncol(uva_res$reduced_data) < target_k) break
    curr_mat <- uva_res$reduced_data
  }
  surv_ids <- colnames(curr_mat)

  # Apply bootEGA stability gate if enough survive
  if (!is.null(stability_sub)) {
    names(stability_sub) <- ids
    stable_ids <- surv_ids[stability_sub[surv_ids] >= stability_cutoff]
    if (length(stable_ids) >= target_k) {
      surv_ids <- stable_ids
    } else if (length(surv_ids) > target_k) {
      ord_st <- surv_ids[order(stability_sub[surv_ids], decreasing = TRUE)]
      surv_ids <- ord_st[seq_len(target_k)]
    }
  }

  # Rank survivors by standardized network loading (centroid alignment)
  surv_idx <- match(surv_ids, ids)
  if (length(surv_idx) > target_k) {
    ord_nl <- surv_idx[order(net_loading_sub[surv_idx], decreasing = TRUE)]
    surv_idx <- ord_nl[seq_len(target_k)]
  }
  sort(surv_idx)
}
