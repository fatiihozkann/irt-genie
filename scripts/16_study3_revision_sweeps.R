suppressPackageStartupMessages({
  library(EGAnet)
  library(igraph)
  library(Rglpk)
  library(parallel)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
out_dir  <- file.path(base_dir, "results")
setwd(base_dir)
pdf(NULL)
source(file.path(base_dir, "R", "irt_genie.R"))

sim_grm_responses <- function(theta, a_vec, b_mat) {
  N <- length(theta); P <- length(a_vec); M <- ncol(b_mat)
  resp <- matrix(1L, nrow = N, ncol = P)
  u <- matrix(runif(N * P), nrow = N, ncol = P)
  for (j in seq_len(P)) {
    p_cum <- matrix(0, nrow = N, ncol = M)
    for (m in seq_len(M)) p_cum[, m] <- 1.0 / (1.0 + exp(-a_vec[j] * (theta - b_mat[j, m])))
    resp[, j] <- 1L + rowSums(u[, j] < p_cum)
  }
  resp
}

eap_score_grm <- function(resp_sub, a_sub, b_sub, q_grid = seq(-4, 4, by = 0.1)) {
  N <- nrow(resp_sub); P <- ncol(resp_sub); Q <- length(q_grid); M <- ncol(b_sub)
  prior_log <- dnorm(q_grid, mean = 0, sd = 1, log = TRUE)
  log_lik_mat <- matrix(rep(prior_log, each = N), nrow = N, ncol = Q)
  for (j in seq_len(P)) {
    p_star <- matrix(0, nrow = Q, ncol = M + 2)
    p_star[, 1] <- 1.0; p_star[, M + 2] <- 0.0
    for (m in seq_len(M)) p_star[, m + 1] <- 1.0 / (1.0 + exp(-a_sub[j] * (q_grid - b_sub[j, m])))
    cat_log_p <- matrix(0, nrow = M + 1, ncol = Q)
    for (c in seq_len(M + 1)) cat_log_p[c, ] <- log(pmax(p_star[, c] - p_star[, c + 1], 1e-12))
    log_lik_mat <- log_lik_mat + cat_log_p[resp_sub[, j], , drop = FALSE]
  }
  max_ll <- apply(log_lik_mat, 1, max)
  w <- exp(log_lik_mat - max_ll)
  w <- w / rowSums(w)
  as.numeric(w %*% q_grid)
}

F_factors  <- 5L
P_per_fac  <- 20L
P_total    <- F_factors * P_per_fac
K_select   <- 6L
D_emb      <- 512L
N_resp     <- 1000L
theta_grid <- seq(-3, 3, by = 0.1)
idx_m2p2   <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_hi_cut <- which(theta_grid >= 1.25 & theta_grid <= 2.50)
trait_offsets <- c(-1.3, -1.0, 0.2, -0.1, -0.9)

# Helper to generate one pool + network diagnostics for a given regime and attenuation coeff
gen_pool_and_net <- function(regime, gamma_att, seed_val) {
  set.seed(seed_val)
  true_fac <- rep(seq_len(F_factors), each = P_per_fac)
  item_ids <- paste0("I_", sprintf("%03d", seq_len(P_total)))
  role <- rep(c(rep("clean", 12), rep("doublet", 6), rep("unstable", 2)), times = F_factors)
  dbl_id <- rep(c(rep(0, 12), 1, 1, 2, 2, 3, 3, 0, 0), times = F_factors)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    nz <- dbl_id[idx_f] > 0
    dbl_id[idx_f[nz]] <- dbl_id[idx_f[nz]] + (f - 1L) * 3L
  }

  a_true <- runif(P_total, 1.30, 2.50)
  a_true[role == "unstable"] <- runif(sum(role == "unstable"), 0.85, 1.30)

  b_mean_true <- numeric(P_total)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    if (regime == "Unstratified Skewed") {
      b_mean_true[idx_f] <- rnorm(P_per_fac, mean = trait_offsets[f], sd = 0.42)
    } else {
      tiers <- rep(c(-1.75, -0.90, 0.0, 0.90, 1.75), length.out = P_per_fac)
      b_mean_true[idx_f] <- sample(tiers) + runif(P_per_fac, -0.25, 0.25)
    }
  }
  for (d_id in seq_len(F_factors * 3L)) {
    d_idx <- which(dbl_id == d_id)
    b_mean_true[d_idx[2]] <- b_mean_true[d_idx[1]] + rnorm(1, 0, 0.08)
    a_true[d_idx[2]] <- a_true[d_idx[1]] + rnorm(1, 0, 0.08)
  }

  b_mat_true <- matrix(0, nrow = P_total, ncol = 4)
  for (j in seq_len(P_total)) {
    deltas <- runif(3, 0.65, 1.05)
    raw_b <- c(0, cumsum(deltas))
    b_mat_true[j, ] <- raw_b - mean(raw_b) + b_mean_true[j]
  }
  for (d_id in seq_len(F_factors * 3L)) {
    d_idx <- which(dbl_id == d_id)
    b_mat_true[d_idx[2], ] <- sort(b_mat_true[d_idx[1], ] + rnorm(4, 0, 0.06))
  }
  b_mean_true <- rowMeans(b_mat_true)
  stopifnot(max(abs(b_mean_true - rowMeans(b_mat_true))) < 1e-10)
  info_true <- grm_info_matrix(a_true, b_mat_true, theta_grid)

  U_fac <- qr.Q(qr(matrix(rnorm(D_emb * F_factors), nrow = D_emb, ncol = F_factors)))
  U_int <- rnorm(D_emb); U_int <- U_int - as.numeric(U_fac %*% crossprod(U_fac, U_int))
  U_int <- U_int / sqrt(sum(U_int^2))
  n_dbl <- F_factors * 3L
  U_dbl <- matrix(rnorm(D_emb * n_dbl), nrow = D_emb, ncol = n_dbl)
  U_dbl <- sweep(U_dbl, 2, sqrt(colSums(U_dbl^2)), "/")

  emb_mat <- matrix(0, nrow = D_emb, ncol = P_total)
  colnames(emb_mat) <- item_ids
  for (j in seq_len(P_total)) {
    f <- true_fac[j]
    ext_dist <- abs(b_mean_true[j] - trait_offsets[f])
    lam_fac <- pmin(pmax(0.45 + 0.16 * (a_true[j] - 1.3) - gamma_att * ext_dist, 0.30), 0.85)
    v <- lam_fac * U_fac[, f]
    if (role[j] == "unstable") {
      f2 <- (f %% F_factors) + 1L
      v <- 0.42 * U_fac[, f] + 0.38 * U_fac[, f2]
    }
    if (dbl_id[j] > 0) v <- v + 0.65 * U_dbl[, dbl_id[j]]
    v <- v + 0.25 * (b_mean_true[j] / 2.0) * U_int
    v <- v + rnorm(D_emb, 0, 0.032)
    emb_mat[, j] <- v / sqrt(sum(v^2))
  }

  ega_res <- EGAnet::EGA(data = emb_mat, model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE)
  wc <- as.integer(ega_res$wc)
  nl <- as.numeric(apply(abs(as.matrix(EGAnet::net.loads(ega_res)$std)[item_ids, , drop = FALSE]), 1, max, na.rm = TRUE))
  uva_res <- EGAnet::UVA(data = emb_mat, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
  wto_mat <- as.matrix(uva_res$wto$matrix)[item_ids, item_ids]
  diag(wto_mat) <- 0

  B_boot <- 30L
  match_mat <- matrix(0L, nrow = B_boot, ncol = P_total)
  for (b_idx in seq_len(B_boot)) {
    rows_b <- sample.int(D_emb, D_emb, replace = TRUE)
    ega_b <- tryCatch(
      EGAnet::EGA(data = emb_mat[rows_b, , drop = FALSE], model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE),
      error = function(e) NULL
    )
    if (is.null(ega_b)) {
      match_mat[b_idx, ] <- NA_integer_
    } else {
      wc_b <- as.integer(ega_b$wc)
      mapped <- integer(P_total)
      for (cb in unique(wc_b[!is.na(wc_b)])) {
        idx_cb <- which(wc_b == cb)
        emp_modes <- wc[idx_cb]; emp_modes <- emp_modes[!is.na(emp_modes)]
        if (length(emp_modes) > 0) {
          tab_m <- table(emp_modes)
          mapped[idx_cb] <- as.integer(names(tab_m)[which.max(tab_m)])
        }
      }
      match_mat[b_idx, ] <- as.integer(mapped == wc)
    }
  }
  stab <- colMeans(match_mat, na.rm = TRUE); stab[is.na(stab)] <- 0; names(stab) <- item_ids

  theta_resp <- matrix(rnorm(N_resp * F_factors), nrow = N_resp, ncol = F_factors)
  resp_list <- vector("list", F_factors)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    resp_list[[f]] <- sim_grm_responses(theta_resp[, f], a_true[idx_f], b_mat_true[idx_f, , drop = FALSE])
  }

  list(
    true_fac = true_fac, role = role, dbl_id = dbl_id,
    a_true = a_true, b_mean_true = b_mean_true, b_mat_true = b_mat_true,
    info_true = info_true, emb_mat = emb_mat, nl = nl, wto_mat = wto_mat, stab = stab,
    theta_resp = theta_resp, resp_list = resp_list
  )
}

eval_selectors <- function(pool, info_hat, methods = c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE High-Cutoff", "Oracle IRT-GENIE")) {
  out <- vector("list", length(methods))
  for (mi in seq_along(methods)) {
    meth <- methods[mi]
    min_info_v <- numeric(F_factors); hi_info_v <- numeric(F_factors)
    b_span_v <- numeric(F_factors); unstab_v <- integer(F_factors)
    rmse_low_v <- numeric(F_factors); rmse_mid_v <- numeric(F_factors); rmse_high_v <- numeric(F_factors)
    for (f in seq_len(F_factors)) {
      idx_f <- which(pool$true_fac == f)
      emb_sub  <- pool$emb_mat[, idx_f, drop = FALSE]
      wto_sub  <- pool$wto_mat[idx_f, idx_f, drop = FALSE]
      stab_sub <- pool$stab[idx_f]
      nl_sub   <- pool$nl[idx_f]
      info_h_sub <- info_hat[idx_f, , drop = FALSE]
      info_t_sub <- pool$info_true[idx_f, , drop = FALSE]

      if (meth == "Standard AI-GENIE") {
        sel_loc <- aigenie_baseline_select_subscale(
          emb_sub, nl_sub, K_select, uva_cutoff = 0.20,
          stability_sub = stab_sub, stability_cutoff = 0.75
        )
      } else if (meth == "IRT-GENIE Broadband") {
        sel_loc <- irt_genie_select_subscale(
          info_h_sub, K_select, wto_sub, 0.20, stab_sub, 0.75,
          theta_grid, "maximin_broadband", 0.75
        )$selected_idx
      } else if (meth == "IRT-GENIE High-Cutoff") {
        sel_loc <- irt_genie_select_subscale(
          info_h_sub, K_select, wto_sub, 0.20, stab_sub, 0.75,
          theta_grid, "high_cutoff", 0.75
        )$selected_idx
      } else {
        sel_loc <- irt_genie_select_subscale(
          info_t_sub, K_select, wto_sub, 0.20, stab_sub, 0.75,
          theta_grid, "maximin_broadband", 0.75
        )$selected_idx
      }

      sel_glob <- idx_f[sel_loc]
      tif <- colSums(pool$info_true[sel_glob, , drop = FALSE])
      min_info_v[f] <- min(tif[idx_m2p2])
      hi_info_v[f]  <- mean(tif[idx_hi_cut])
      b_span_v[f]   <- diff(range(pool$b_mean_true[sel_glob]))
      unstab_v[f]   <- sum(pool$role[sel_glob] == "unstable")

      th <- pool$theta_resp[, f]
      th_hat <- eap_score_grm(
        pool$resp_list[[f]][, sel_loc, drop = FALSE],
        pool$a_true[sel_glob],
        pool$b_mat_true[sel_glob, , drop = FALSE]
      )
      err2 <- (th_hat - th)^2
      rmse_low_v[f]  <- sqrt(mean(err2[th <= -1.5]))
      rmse_mid_v[f]  <- sqrt(mean(err2[abs(th) <= 1.0]))
      rmse_high_v[f] <- sqrt(mean(err2[th >= 1.5]))
    }
    out[[mi]] <- data.frame(
      method = meth,
      min_info = mean(min_info_v),
      high_info = mean(hi_info_v),
      b_range = mean(b_span_v),
      unstable = sum(unstab_v),
      rmse_low = mean(rmse_low_v),
      rmse_mid = mean(rmse_mid_v),
      rmse_high = mean(rmse_high_v),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}

dc <- parallel::detectCores(); if (is.na(dc) || dc < 1L) dc <- 1L
n_cores <- max(1L, min(8L, dc - 1L))
R_sweep <- 50L

# ==============================================================================
# 0. REALIZED PREDICTION CORRELATIONS BY REGIME (ORIGINAL STUDY 3 EQUATION)
# ==============================================================================
real_rows <- list()
for (reg in c("Unstratified Skewed", "Continuum-Stratified")) {
  res_list <- mclapply(seq_len(100L), function(rep_id) {
    set.seed(20261203 + ifelse(reg == "Unstratified Skewed", 0L, 10000L) + rep_id)
    true_fac <- rep(seq_len(F_factors), each = P_per_fac)
    role <- rep(c(rep("clean", 12), rep("doublet", 6), rep("unstable", 2)), times = F_factors)
    dbl_id <- rep(c(rep(0, 12), 1, 1, 2, 2, 3, 3, 0, 0), times = F_factors)
    for (f in seq_len(F_factors)) {
      idx_f <- which(true_fac == f); nz <- dbl_id[idx_f] > 0
      dbl_id[idx_f[nz]] <- dbl_id[idx_f[nz]] + (f - 1L) * 3L
    }
    a_true <- runif(P_total, 1.30, 2.50)
    a_true[role == "unstable"] <- runif(sum(role == "unstable"), 0.85, 1.30)
    b_mean_true <- numeric(P_total)
    for (f in seq_len(F_factors)) {
      idx_f <- which(true_fac == f)
      if (reg == "Unstratified Skewed") b_mean_true[idx_f] <- rnorm(P_per_fac, mean = trait_offsets[f], sd = 0.42)
      else {
        tiers <- rep(c(-1.75, -0.90, 0.0, 0.90, 1.75), length.out = P_per_fac)
        b_mean_true[idx_f] <- sample(tiers) + runif(P_per_fac, -0.25, 0.25)
      }
    }
    for (d_id in seq_len(F_factors * 3L)) {
      d_idx <- which(dbl_id == d_id)
      b_mean_true[d_idx[2]] <- b_mean_true[d_idx[1]] + rnorm(1, 0, 0.08)
      a_true[d_idx[2]] <- a_true[d_idx[1]] + rnorm(1, 0, 0.08)
    }
    a_hat <- pmin(pmax(0.55 * a_true + 0.45 * mean(a_true) + rnorm(P_total, 0, 0.34), 0.5), 4.0)
    b_mean_hat <- 0.74 * b_mean_true + 0.26 * mean(b_mean_true) + rnorm(P_total, 0, 0.42)
    # Overall and within-factor correlations
    b_true_dm <- b_mean_true - ave(b_mean_true, true_fac)
    b_hat_dm  <- b_mean_hat  - ave(b_mean_hat, true_fac)
    a_true_dm <- a_true - ave(a_true, true_fac)
    a_hat_dm  <- a_hat  - ave(a_hat, true_fac)
    c(r_a = cor(a_true, a_hat), r_a_within = cor(a_true_dm, a_hat_dm),
      r_b = cor(b_mean_true, b_mean_hat), r_b_within = cor(b_true_dm, b_hat_dm),
      sd_b_true = sd(b_mean_true), sd_b_hat = sd(b_mean_hat))
  }, mc.cores = n_cores)
  mat <- do.call(rbind, res_list)
  real_rows[[length(real_rows) + 1]] <- data.frame(
    regime = reg, as.list(colMeans(mat)), stringsAsFactors = FALSE
  )
}
real_df <- do.call(rbind, real_rows)
write.csv(real_df, file.path(out_dir, "study3_realized_corrs.csv"), row.names = FALSE)
cat("=== REALIZED CORRELATIONS (ORIGINAL STUDY 3 EQUATION) ===\n")
print(real_df)

# ==============================================================================
# 1. SWEEP A: WITHIN-TRAIT PREDICTION ACCURACY (CONTINUUM-STRATIFIED, R=50)
# ==============================================================================
r_targets <- c(0.30, 0.38, 0.50, 0.60, 0.75, 0.90)
shrink_cfgs <- list(
  list(label = "Heavy Shrinkage (70%)", scale_b = 0.30),
  list(label = "Calibrated Spread (25% Shrink)", scale_b = 0.75)
)

acc_reps <- mclapply(seq_len(R_sweep), function(rep_id) {
  pool <- gen_pool_and_net("Continuum-Stratified", gamma_att = 0.08, seed_val = 20261215 + rep_id)
  rows <- list()
  # Evaluate Standard AI-GENIE and Oracle once per rep
  base_eval <- eval_selectors(pool, pool$info_true, methods = c("Standard AI-GENIE", "Oracle IRT-GENIE"))
  # Standard normal noise draws reused across r_targets for paired precision
  set.seed(900000 + rep_id)
  eps_a <- rnorm(P_total)
  eps_b <- rnorm(P_total)

  for (sc in shrink_cfgs) {
    for (rt in r_targets) {
      # Controlled within-trait correlation r_a ~ 0.25, r_b = rt
      ra_t <- 0.25
      a_z <- (pool$a_true - mean(pool$a_true)) / sd(pool$a_true)
      a_hat <- pmin(pmax(mean(pool$a_true) + 0.50 * sd(pool$a_true) * (ra_t * a_z + sqrt(1 - ra_t^2) * eps_a), 0.5), 4.0)

      b_hat <- numeric(P_total)
      for (f in seq_len(F_factors)) {
        idx_f <- which(pool$true_fac == f)
        bf <- pool$b_mean_true[idx_f]
        bz <- (bf - mean(bf)) / sd(bf)
        # Grand mean shift (-0.83) under heavy shrinkage, or factor mean under calibrated spread
        center_f <- if (sc$scale_b <= 0.35) -0.83 else mean(bf)
        b_hat[idx_f] <- center_f + sc$scale_b * sd(bf) * (rt * bz + sqrt(1 - rt^2) * eps_b[idx_f])
      }
      b_mat_hat <- matrix(0, nrow = P_total, ncol = 4)
      for (j in seq_len(P_total)) {
        d_hat <- pmax(diff(pool$b_mat_true[j, ]) + rnorm(3, 0, 0.10), 0.25)
        rb <- c(0, cumsum(d_hat))
        b_mat_hat[j, ] <- rb - mean(rb) + b_hat[j]
      }
      info_hat <- grm_info_matrix(a_hat, b_mat_hat, theta_grid)

      ev <- eval_selectors(pool, info_hat, methods = c("IRT-GENIE Broadband", "IRT-GENIE High-Cutoff"))
      ev <- rbind(base_eval, ev)
      ev$rep_id <- rep_id
      ev$shrink_regime <- sc$label
      ev$target_r_b_within <- rt
      ev$realized_r_b_within <- cor(
        pool$b_mean_true - ave(pool$b_mean_true, pool$true_fac),
        b_hat - ave(b_hat, pool$true_fac)
      )
      rows[[length(rows) + 1]] <- ev
    }
  }
  do.call(rbind, rows)
}, mc.cores = n_cores)

acc_all <- do.call(rbind, acc_reps)
acc_sum <- aggregate(
  cbind(min_info, high_info, b_range, unstable, rmse_low, rmse_mid, rmse_high, realized_r_b_within) ~ shrink_regime + target_r_b_within + method,
  data = acc_all, FUN = mean
)
write.csv(acc_sum, file.path(out_dir, "study3_accuracy_sweep.csv"), row.names = FALSE)
cat("\n=== SWEEP A: WITHIN-TRAIT ACCURACY SWEEP ===\n")
print(acc_sum[acc_sum$method %in% c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE High-Cutoff"), ])

# ==============================================================================
# 2. SWEEP B: EXTREMITY ATTENUATION COEFFICIENT SWEEP (0.00, 0.04, 0.08, 0.12)
# ==============================================================================
gammas <- c(0.00, 0.04, 0.08, 0.12)
att_reps <- mclapply(seq_len(R_sweep), function(rep_id) {
  rows <- list()
  for (g in gammas) {
    pool <- gen_pool_and_net("Continuum-Stratified", gamma_att = g, seed_val = 20262000 + rep_id)
    # Realized extremity correlation r(nl, |b_j - mu_f|)
    ext_d <- abs(pool$b_mean_true - trait_offsets[pool$true_fac])
    r_ext <- cor(pool$nl, ext_d)

    # Primary calibration equation
    set.seed(800000 + rep_id)
    a_hat <- pmin(pmax(0.55 * pool$a_true + 0.45 * mean(pool$a_true) + rnorm(P_total, 0, 0.34), 0.5), 4.0)
    b_hat <- 0.74 * pool$b_mean_true + 0.26 * mean(pool$b_mean_true) + rnorm(P_total, 0, 0.42)
    b_mat_hat <- matrix(0, nrow = P_total, ncol = 4)
    for (j in seq_len(P_total)) {
      d_hat <- pmax(diff(pool$b_mat_true[j, ]) + rnorm(3, 0, 0.10), 0.25)
      rb <- c(0, cumsum(d_hat))
      b_mat_hat[j, ] <- rb - mean(rb) + b_hat[j]
    }
    info_hat <- grm_info_matrix(a_hat, b_mat_hat, theta_grid)
    ev <- eval_selectors(pool, info_hat)
    ev$rep_id <- rep_id
    ev$gamma_att <- g
    ev$r_nl_extremity <- r_ext
    rows[[length(rows) + 1]] <- ev
  }
  do.call(rbind, rows)
}, mc.cores = n_cores)

att_all <- do.call(rbind, att_reps)
att_sum <- aggregate(
  cbind(min_info, high_info, b_range, unstable, rmse_low, rmse_mid, rmse_high, r_nl_extremity) ~ gamma_att + method,
  data = att_all, FUN = mean
)
write.csv(att_sum, file.path(out_dir, "study3_attenuation_sweep.csv"), row.names = FALSE)
cat("\n=== SWEEP B: EXTREMITY ATTENUATION SWEEP ===\n")
print(att_sum)
