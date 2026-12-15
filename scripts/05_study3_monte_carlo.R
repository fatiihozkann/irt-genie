# Study 3: Controlled Monte Carlo Simulation (R = 100 Replications x 2 Pool Regimes)
# Compares Standard AI-GENIE vs. IRT-GENIE Broadband Maximin vs. IRT-GENIE High-Cutoff vs. Oracle
# Across Unstratified Skewed Pools and Continuum-Stratified Pools.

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

set.seed(20261203)

# Exact Adjusted Rand Index (Hubert & Arabie, 1985)
calc_ari <- function(c1, c2) {
  tab <- table(c1, c2)
  n <- sum(tab)
  if (n <= 1) return(1.0)
  sum_comb_tab <- sum(choose(tab, 2))
  sum_comb_r <- sum(choose(rowSums(tab), 2))
  sum_comb_c <- sum(choose(colSums(tab), 2))
  tot_comb <- choose(n, 2)
  expected <- (sum_comb_r * sum_comb_c) / tot_comb
  max_idx <- 0.5 * (sum_comb_r + sum_comb_c)
  if (abs(max_idx - expected) < 1e-12) return(1.0)
  (sum_comb_tab - expected) / (max_idx - expected)
}

# Simulate 5-category GRM responses for N respondents and P_sub items
sim_grm_responses <- function(theta, a_vec, b_mat) {
  N <- length(theta)
  P <- length(a_vec)
  M <- ncol(b_mat)
  resp <- matrix(1L, nrow = N, ncol = P)
  u <- matrix(runif(N * P), nrow = N, ncol = P)
  for (j in seq_len(P)) {
    # Cumulative probabilities P(Y >= k+1 | theta) = P*_k
    p_cum <- matrix(0, nrow = N, ncol = M)
    for (m in seq_len(M)) {
      p_cum[, m] <- 1.0 / (1.0 + exp(-a_vec[j] * (theta - b_mat[j, m])))
    }
    # Since P*_1 >= P*_2 >= ... >= P*_M, category = 1 + sum_m 1(u_ij < P*_m)
    # Wait: P(Y=1) = 1 - P*_1, P(Y=2) = P*_1 - P*_2, ..., P(Y=5) = P*_4
    # Equivalently, u < P*_m gives exact category probabilities!
    resp[, j] <- 1L + rowSums(u[, j] < p_cum)
  }
  resp
}

# Fast analytical EAP theta scoring on quadrature grid for a selected subscale
eap_score_grm <- function(resp_sub, a_sub, b_sub, q_grid = seq(-4, 4, by = 0.1)) {
  N <- nrow(resp_sub)
  P <- ncol(resp_sub)
  Q <- length(q_grid)
  M <- ncol(b_sub)
  prior_log <- dnorm(q_grid, mean = 0, sd = 1, log = TRUE)

  # Precompute log P(Y_j = c | theta_q) for each item j, category c in 1..5, grid q
  log_lik_mat <- matrix(rep(prior_log, each = N), nrow = N, ncol = Q)
  for (j in seq_len(P)) {
    p_star <- matrix(0, nrow = Q, ncol = M + 2)
    p_star[, 1] <- 1.0
    p_star[, M + 2] <- 0.0
    for (m in seq_len(M)) {
      p_star[, m + 1] <- 1.0 / (1.0 + exp(-a_sub[j] * (q_grid - b_sub[j, m])))
    }
    cat_log_p <- matrix(0, nrow = M + 1, ncol = Q)
    for (c in seq_len(M + 1)) {
      cat_log_p[c, ] <- log(pmax(p_star[, c] - p_star[, c + 1], 1e-12))
    }
    yj <- resp_sub[, j]
    log_lik_mat <- log_lik_mat + cat_log_p[yj, , drop = FALSE]
  }
  # Log-sum-exp stabilization
  max_ll <- apply(log_lik_mat, 1, max)
  w <- exp(log_lik_mat - max_ll)
  w <- w / rowSums(w)
  as.numeric(w %*% q_grid)
}

R_reps     <- 100L
F_factors  <- 5L
P_per_fac  <- 20L
P_total    <- F_factors * P_per_fac
K_select   <- 6L
D_emb      <- 512L
N_resp     <- 1000L
theta_grid <- seq(-3, 3, by = 0.1)
idx_m2p2   <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_hi_cut <- which(theta_grid >= 1.25 & theta_grid <= 2.50)

trait_offsets <- c(-1.3, -1.0, 0.2, -0.1, -0.9) # Empirical Big Five social-desirability offsets

run_one_rep <- function(regime, rep_id) {
  set.seed(20261203 + ifelse(regime == "Unstratified Skewed", 0L, 10000L) + rep_id)
  true_fac <- rep(seq_len(F_factors), each = P_per_fac)
  item_ids <- paste0("I_", sprintf("%03d", seq_len(P_total)))

  # Item roles within each 20-item factor:
  # 1..12: clean | 13..18: 3 doublet pairs | 19..20: 2 cross-loading unstable items
  role <- rep(c(rep("clean", 12), rep("doublet", 6), rep("unstable", 2)), times = F_factors)
  dbl_id <- rep(c(rep(0, 12), 1, 1, 2, 2, 3, 3, 0, 0), times = F_factors)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    nz <- dbl_id[idx_f] > 0
    dbl_id[idx_f[nz]] <- dbl_id[idx_f[nz]] + (f - 1L) * 3L
  }

  # Generate true GRM parameters
  a_true <- runif(P_total, 1.30, 2.50)
  a_true[role == "unstable"] <- runif(sum(role == "unstable"), 0.85, 1.30)

  b_mean_true <- numeric(P_total)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    if (regime == "Unstratified Skewed") {
      b_mean_true[idx_f] <- rnorm(P_per_fac, mean = trait_offsets[f], sd = 0.42)
    } else {
      # Continuum-Stratified across [-2.0, +2.0] with slight jitter
      tiers <- rep(c(-1.75, -0.90, 0.0, 0.90, 1.75), length.out = P_per_fac)
      b_mean_true[idx_f] <- sample(tiers) + runif(P_per_fac, -0.25, 0.25)
    }
  }
  # Ensure doublet pairs share almost identical difficulty and high discrimination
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
  # Match doublet thresholds closely and recompute exact b_mean_true
  for (d_id in seq_len(F_factors * 3L)) {
    d_idx <- which(dbl_id == d_id)
    b_mat_true[d_idx[2], ] <- sort(b_mat_true[d_idx[1], ] + rnorm(4, 0, 0.06))
  }
  b_mean_true <- rowMeans(b_mat_true)
  stopifnot(max(abs(b_mean_true - rowMeans(b_mat_true))) < 1e-10)

  info_true <- grm_info_matrix(a_true, b_mat_true, theta_grid)

  # Generate D=512 embedding matrix with latent factors + doublet nuisance + extremity attenuation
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
    # Extremity attenuation: items far from trait centroid carry higher intensity-axis / residual variance
    ext_dist <- abs(b_mean_true[j] - trait_offsets[f])
    lam_fac <- pmin(pmax(0.45 + 0.16 * (a_true[j] - 1.3) - 0.08 * ext_dist, 0.30), 0.85)
    v <- lam_fac * U_fac[, f]
    if (role[j] == "unstable") {
      f2 <- (f %% F_factors) + 1L
      v <- 0.42 * U_fac[, f] + 0.38 * U_fac[, f2]
    }
    if (dbl_id[j] > 0) {
      v <- v + 0.65 * U_dbl[, dbl_id[j]]
    }
    # Orthogonal semantic intensity axis encoding b_mean_true
    v <- v + 0.25 * (b_mean_true[j] / 2.0) * U_int
    v <- v + rnorm(D_emb, 0, 0.032)
    emb_mat[, j] <- v / sqrt(sum(v^2))
  }

  # Network Psychometrics on Embeddings (EGA + UVA + bootEGA)
  ega_res <- EGAnet::EGA(data = emb_mat, model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE)
  wc <- as.integer(ega_res$wc)
  nl <- as.numeric(apply(abs(as.matrix(EGAnet::net.loads(ega_res)$std)[item_ids, , drop = FALSE]), 1, max, na.rm = TRUE))
  uva_res <- EGAnet::UVA(data = emb_mat, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
  wto_mat <- as.matrix(uva_res$wto$matrix)[item_ids, item_ids]
  diag(wto_mat) <- 0

  # Bootstrap EGA item stability (B = 30 dimension-resampling draws)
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
      # Align each bootstrap cluster to its modal empirical community
      mapped <- integer(P_total)
      for (cb in unique(wc_b[!is.na(wc_b)])) {
        idx_cb <- which(wc_b == cb)
        emp_modes <- wc[idx_cb]
        emp_modes <- emp_modes[!is.na(emp_modes)]
        if (length(emp_modes) > 0) {
          tab_m <- table(emp_modes)
          best_c <- as.integer(names(tab_m)[which.max(tab_m)])
          mapped[idx_cb] <- best_c
        }
      }
      match_mat[b_idx, ] <- as.integer(mapped == wc)
    }
  }
  stab <- colMeans(match_mat, na.rm = TRUE)
  stab[is.na(stab)] <- 0
  names(stab) <- item_ids
  n_boot_fail <- sum(is.na(match_mat[, 1]))

  nmi_val <- igraph::compare(true_fac, wc, method = "nmi")
  ari_val <- calc_ari(true_fac, wc)

  # Calibrated In-Silico Predicted GRM Parameters (matching Study 2A empirical LOSO fidelity: r_a ~ 0.55, r_b ~ 0.76)
  a_hat <- pmin(pmax(0.55 * a_true + 0.45 * mean(a_true) + rnorm(P_total, 0, 0.34), 0.5), 4.0)
  b_mean_hat <- 0.74 * b_mean_true + 0.26 * mean(b_mean_true) + rnorm(P_total, 0, 0.42)
  b_mat_hat <- matrix(0, nrow = P_total, ncol = 4)
  for (j in seq_len(P_total)) {
    d_hat <- pmax(diff(b_mat_true[j, ]) + rnorm(3, 0, 0.10), 0.25)
    rb <- c(0, cumsum(d_hat))
    b_mat_hat[j, ] <- rb - mean(rb) + b_mean_hat[j]
  }
  info_hat <- grm_info_matrix(a_hat, b_mat_hat, theta_grid)

  # Realized calibration correlations directly from primary simulation draws
  a_tr_w <- a_true - ave(a_true, true_fac)
  a_ht_w <- a_hat  - ave(a_hat,  true_fac)
  b_tr_w <- b_mean_true - ave(b_mean_true, true_fac)
  b_ht_w <- b_mean_hat  - ave(b_mean_hat,  true_fac)
  realized_r_a        <- cor(a_true, a_hat)
  realized_r_a_within <- cor(a_tr_w, a_ht_w)
  realized_r_b        <- cor(b_mean_true, b_mean_hat)
  realized_r_b_within <- cor(b_tr_w, b_ht_w)
  realized_sd_b_true  <- sd(b_mean_true)
  realized_sd_b_hat   <- sd(b_mean_hat)

  # Simulate N = 1,000 human respondents per replication (independent factor scores N(0,1))
  theta_resp <- matrix(rnorm(N_resp * F_factors), nrow = N_resp, ncol = F_factors)

  # Select K_select = 6 items per factor and evaluate structural, information, and scoring metrics
  methods <- c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE High-Cutoff", "Oracle IRT-GENIE")
  rep_rows <- vector("list", length(methods))

  # Pre-simulate full factor responses to compute exact EAP scoring & true doublet survival
  resp_list <- vector("list", F_factors)
  for (f in seq_len(F_factors)) {
    idx_f <- which(true_fac == f)
    resp_list[[f]] <- sim_grm_responses(theta_resp[, f], a_true[idx_f], b_mat_true[idx_f, , drop = FALSE])
  }

  for (mi in seq_along(methods)) {
    meth <- methods[mi]
    min_info_vec <- numeric(F_factors)
    hi_info_vec  <- numeric(F_factors)
    b_span_vec   <- numeric(F_factors)
    dbl_surv_vec <- integer(F_factors)
    unstab_vec   <- integer(F_factors)
    rmse_low_v   <- numeric(F_factors)
    rmse_mid_v   <- numeric(F_factors)
    rmse_high_v  <- numeric(F_factors)

    for (f in seq_len(F_factors)) {
      idx_f <- which(true_fac == f)
      emb_sub  <- emb_mat[, idx_f, drop = FALSE]
      wto_sub  <- wto_mat[idx_f, idx_f, drop = FALSE]
      nl_sub   <- nl[idx_f]
      stab_sub <- stab[idx_f]

      if (meth == "Standard AI-GENIE") {
        sel <- aigenie_baseline_select_subscale(emb_sub, nl_sub, K_select, uva_cutoff = 0.20, stability_sub = stab_sub, stability_cutoff = 0.75)
      } else if (meth == "IRT-GENIE Broadband") {
        sel <- irt_genie_select_subscale(info_hat[idx_f, , drop = FALSE], K_select, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
      } else if (meth == "IRT-GENIE High-Cutoff") {
        sel <- irt_genie_select_subscale(info_hat[idx_f, , drop = FALSE], K_select, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
      } else {
        sel <- irt_genie_select_subscale(info_true[idx_f, , drop = FALSE], K_select, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
      }

      sel_global <- idx_f[sel]
      sel_info_true <- colSums(info_true[sel_global, , drop = FALSE])
      min_info_vec[f] <- min(sel_info_true[idx_m2p2])
      hi_info_vec[f]  <- mean(sel_info_true[idx_hi_cut])
      b_span_vec[f]   <- max(b_mean_true[sel_global]) - min(b_mean_true[sel_global])

      sel_dbl <- dbl_id[sel_global]
      dbl_pos <- sel_dbl[sel_dbl > 0]
      dbl_surv_vec[f] <- sum(duplicated(dbl_pos))
      unstab_vec[f]   <- sum(role[sel_global] == "unstable")

      # EAP respondent score recovery
      th_hat <- eap_score_grm(resp_list[[f]][, sel, drop = FALSE], a_true[sel_global], b_mat_true[sel_global, , drop = FALSE])
      th_tr  <- theta_resp[, f]
      lo_i <- th_tr <= -1.5
      mi_i <- th_tr >= -1.0 & th_tr <= 1.0
      hi_i <- th_tr >= 1.5
      rmse_low_v[f]  <- sqrt(mean((th_hat[lo_i] - th_tr[lo_i])^2))
      rmse_mid_v[f]  <- sqrt(mean((th_hat[mi_i] - th_tr[mi_i])^2))
      rmse_high_v[f] <- sqrt(mean((th_hat[hi_i] - th_tr[hi_i])^2))
    }

    rep_rows[[mi]] <- data.frame(
      regime = regime,
      rep = rep_id,
      method = meth,
      ega_nmi = nmi_val,
      ega_ari = ari_val,
      min_info_m2p2 = mean(min_info_vec),
      high_cut_info = mean(hi_info_vec),
      b_mean_range = mean(b_span_vec),
      doublet_pairs_retained = sum(dbl_surv_vec),
      unstable_items_retained = sum(unstab_vec),
      rmse_theta_low = mean(rmse_low_v),
      rmse_theta_mid = mean(rmse_mid_v),
      rmse_theta_high = mean(rmse_high_v),
      n_boot_fail = n_boot_fail,
      r_a = realized_r_a,
      r_a_within = realized_r_a_within,
      r_b = realized_r_b,
      r_b_within = realized_r_b_within,
      sd_b_true = realized_sd_b_true,
      sd_b_hat = realized_sd_b_hat,
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rep_rows)
}

dc <- parallel::detectCores()
if (is.na(dc) || dc < 1L) dc <- 1L
n_cores <- max(1L, min(8L, dc - 1L))
cat("Running Study 3 Monte Carlo Simulation (2 Regimes x", R_reps, "Replications on", n_cores, "cores)...\n")
t0 <- proc.time()
all_reps <- list()
for (reg in c("Unstratified Skewed", "Continuum-Stratified")) {
  cat("  Regime:", reg, "...\n")
  reg_res <- parallel::mclapply(seq_len(R_reps), function(r) run_one_rep(reg, r), mc.cores = n_cores)
  all_reps <- c(all_reps, reg_res)
  cat("    Finished", reg, "in", round((proc.time() - t0)[3], 1), "s\n")
}

mc_df <- do.call(rbind, all_reps)
write.csv(mc_df, file.path(out_dir, "study3_mc_replications.csv"), row.names = FALSE)

# Export realized calibration correlations & bootstrap failure counts directly from primary MC
mc_one <- subset(mc_df, method == "Standard AI-GENIE")
realized_corrs <- aggregate(
  cbind(r_a, r_a_within, r_b, r_b_within, sd_b_true, sd_b_hat, n_boot_fail) ~ regime,
  data = mc_one,
  FUN = mean
)
write.csv(realized_corrs, file.path(out_dir, "study3_realized_corrs.csv"), row.names = FALSE)

mc_mean <- aggregate(
  cbind(ega_nmi, ega_ari, min_info_m2p2, high_cut_info, b_mean_range, doublet_pairs_retained, unstable_items_retained, rmse_theta_low, rmse_theta_mid, rmse_theta_high) ~ regime + method,
  data = mc_df,
  FUN = mean
)
mc_sd <- aggregate(
  cbind(min_info_m2p2, high_cut_info, rmse_theta_low, rmse_theta_high) ~ regime + method,
  data = mc_df,
  FUN = sd
)
colnames(mc_sd)[3:6] <- paste0(colnames(mc_sd)[3:6], "_sd")
mc_summary <- merge(mc_mean, mc_sd, by = c("regime", "method"))
write.csv(mc_summary, file.path(out_dir, "study3_mc_summary.csv"), row.names = FALSE)

cat("\n=== STUDY 3 MONTE CARLO SUMMARY (R = 100 PER REGIME) ===\n")
print(mc_summary, digits = 3)
