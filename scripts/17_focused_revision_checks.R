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

cat("EGAnet version:", as.character(packageVersion("EGAnet")), "\n")

# ==============================================================================
# 1. STUDY 2B OUTER-FOLD TAIL-TARGET INDEPENDENCE CHECK
# ==============================================================================
tr <- read.csv(file.path(out_dir, "irt_trait_summary.csv"), stringsAsFactors = FALSE)
ai_tr <- subset(tr, model != "Human-BFI")
llms <- sort(unique(ai_tr$model))
traits <- sort(unique(ai_tr$trait))

fold_rows <- list()
for (held_out in llms) {
  train_df <- subset(ai_tr, model != held_out)
  for (tt in traits) {
    sub <- subset(train_df, trait == tt)
    m_low  <- mean(sub$info_per_item_low)
    m_high <- mean(sub$info_per_item_high)
    def_tail <- ifelse(m_low < m_high, "lower [-2.5,-1.0]", "upper [+1.0,+2.5]")
    fold_rows[[length(fold_rows) + 1]] <- data.frame(
      held_out_llm = held_out, trait = tt,
      train_mean_I_low = m_low, train_mean_I_high = m_high,
      deficient_tail = def_tail, stringsAsFactors = FALSE
    )
  }
}
fold_df <- do.call(rbind, fold_rows)
write.csv(fold_df, file.path(out_dir, "study2_tail_fold_independence.csv"), row.names = FALSE)
cat("\n=== STUDY 2B OUTER-FOLD TAIL-TARGET INDEPENDENCE ===\n")
print(table(fold_df$trait, fold_df$deficient_tail))

# ==============================================================================
# 2. STUDY 3: 2x2 FACTORIAL (SHRINKAGE x CENTERING) + FULL MCSE FOR SWEEPS A & B
# ==============================================================================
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

F_factors  <- 5L; P_per_fac <- 20L; P_total <- 100L; K_select <- 6L
D_emb      <- 512L; N_resp <- 1000L
theta_grid <- seq(-3, 3, by = 0.1)
idx_m2p2   <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_hi_cut <- which(theta_grid >= 1.25 & theta_grid <= 2.50)
trait_offsets <- c(-1.3, -1.0, 0.2, -0.1, -0.9)

gen_pool_and_net <- function(gamma_att, seed_val) {
  set.seed(seed_val)
  true_fac <- rep(seq_len(F_factors), each = P_per_fac)
  item_ids <- paste0("I_", sprintf("%03d", seq_len(P_total)))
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
    tiers <- rep(c(-1.75, -0.90, 0.0, 0.90, 1.75), length.out = P_per_fac)
    b_mean_true[idx_f] <- sample(tiers) + runif(P_per_fac, -0.25, 0.25)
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

  emb_mat <- matrix(0, nrow = D_emb, ncol = P_total); colnames(emb_mat) <- item_ids
  for (j in seq_len(P_total)) {
    f <- true_fac[j]
    ext_dist <- abs(b_mean_true[j] - trait_offsets[f])
    lam_fac <- pmin(pmax(0.45 + 0.16 * (a_true[j] - 1.3) - gamma_att * ext_dist, 0.30), 0.85)
    v <- lam_fac * U_fac[, f]
    if (role[j] == "unstable") { f2 <- (f %% F_factors) + 1L; v <- 0.42 * U_fac[, f] + 0.38 * U_fac[, f2] }
    if (dbl_id[j] > 0) v <- v + 0.65 * U_dbl[, dbl_id[j]]
    v <- v + 0.25 * (b_mean_true[j] / 2.0) * U_int + rnorm(D_emb, 0, 0.032)
    emb_mat[, j] <- v / sqrt(sum(v^2))
  }
  ega_res <- EGAnet::EGA(data = emb_mat, model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE)
  wc <- as.integer(ega_res$wc)
  nl <- as.numeric(apply(abs(as.matrix(EGAnet::net.loads(ega_res)$std)[item_ids, , drop = FALSE]), 1, max, na.rm = TRUE))
  uva_res <- EGAnet::UVA(data = emb_mat, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
  wto_mat <- as.matrix(uva_res$wto$matrix)[item_ids, item_ids]; diag(wto_mat) <- 0
  B_boot <- 30L; match_mat <- matrix(0L, nrow = B_boot, ncol = P_total)
  for (b_idx in seq_len(B_boot)) {
    rows_b <- sample.int(D_emb, D_emb, replace = TRUE)
    ega_b <- tryCatch(EGAnet::EGA(data = emb_mat[rows_b, , drop = FALSE], model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE), error = function(e) NULL)
    if (is.null(ega_b)) { match_mat[b_idx, ] <- NA_integer_ } else {
      wc_b <- as.integer(ega_b$wc); mapped <- integer(P_total)
      for (cb in unique(wc_b[!is.na(wc_b)])) {
        idx_cb <- which(wc_b == cb); emp_modes <- wc[idx_cb]; emp_modes <- emp_modes[!is.na(emp_modes)]
        if (length(emp_modes) > 0) { tab_m <- table(emp_modes); mapped[idx_cb] <- as.integer(names(tab_m)[which.max(tab_m)]) }
      }
      match_mat[b_idx, ] <- as.integer(mapped == wc)
    }
  }
  stab <- colMeans(match_mat, na.rm = TRUE); stab[is.na(stab)] <- 0; names(stab) <- item_ids
  n_boot_fail <- sum(is.na(match_mat[, 1]))
  theta_resp <- matrix(rnorm(N_resp * F_factors), nrow = N_resp, ncol = F_factors)
  resp_list <- lapply(seq_len(F_factors), function(f) {
    idx_f <- which(true_fac == f)
    sim_grm_responses(theta_resp[, f], a_true[idx_f], b_mat_true[idx_f, , drop = FALSE])
  })
  list(true_fac = true_fac, role = role, dbl_id = dbl_id, a_true = a_true, b_mean_true = b_mean_true,
       b_mat_true = b_mat_true, info_true = info_true, emb_mat = emb_mat, nl = nl, wto_mat = wto_mat,
       stab = stab, n_boot_fail = n_boot_fail, theta_resp = theta_resp, resp_list = resp_list)
}

eval_one <- function(pool, info_hat, meth) {
  min_info_v <- numeric(F_factors); hi_info_v <- numeric(F_factors); b_span_v <- numeric(F_factors)
  unstab_v <- integer(F_factors); rmse_low_v <- numeric(F_factors); rmse_mid_v <- numeric(F_factors); rmse_high_v <- numeric(F_factors)
  for (f in seq_len(F_factors)) {
    idx_f <- which(pool$true_fac == f)
    if (meth == "Standard AI-GENIE") {
      sel_loc <- aigenie_baseline_select_subscale(pool$emb_mat[, idx_f, drop = FALSE], pool$nl[idx_f], K_select, uva_cutoff = 0.20, stability_sub = pool$stab[idx_f], stability_cutoff = 0.75)
    } else if (meth == "IRT-GENIE Broadband") {
      sel_loc <- irt_genie_select_subscale(info_hat[idx_f, , drop = FALSE], K_select, pool$wto_mat[idx_f, idx_f, drop = FALSE], 0.20, pool$stab[idx_f], 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
    } else if (meth == "IRT-GENIE High-Cutoff") {
      sel_loc <- irt_genie_select_subscale(info_hat[idx_f, , drop = FALSE], K_select, pool$wto_mat[idx_f, idx_f, drop = FALSE], 0.20, pool$stab[idx_f], 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
    } else {
      sel_loc <- irt_genie_select_subscale(pool$info_true[idx_f, , drop = FALSE], K_select, pool$wto_mat[idx_f, idx_f, drop = FALSE], 0.20, pool$stab[idx_f], 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
    }
    sel_glob <- idx_f[sel_loc]
    tif <- colSums(pool$info_true[sel_glob, , drop = FALSE])
    min_info_v[f] <- min(tif[idx_m2p2]); hi_info_v[f] <- mean(tif[idx_hi_cut])
    b_span_v[f] <- diff(range(pool$b_mean_true[sel_glob])); unstab_v[f] <- sum(pool$role[sel_glob] == "unstable")
    th <- pool$theta_resp[, f]
    th_hat <- eap_score_grm(pool$resp_list[[f]][, sel_loc, drop = FALSE], pool$a_true[sel_glob], pool$b_mat_true[sel_glob, , drop = FALSE])
    err2 <- (th_hat - th)^2
    rmse_low_v[f] <- sqrt(mean(err2[th <= -1.5])); rmse_mid_v[f] <- sqrt(mean(err2[abs(th) <= 1.0])); rmse_high_v[f] <- sqrt(mean(err2[th >= 1.5]))
  }
  data.frame(method = meth, min_info = mean(min_info_v), high_info = mean(hi_info_v), b_range = mean(b_span_v),
             unstable = sum(unstab_v), rmse_low = mean(rmse_low_v), rmse_mid = mean(rmse_mid_v), rmse_high = mean(rmse_high_v),
             n_boot_fail = pool$n_boot_fail,
             stringsAsFactors = FALSE)
}

dc <- parallel::detectCores(); if (is.na(dc) || dc < 1L) dc <- 1L
n_cores <- max(1L, min(8L, dc - 1L))
R_sweep <- 50L

# 2x2 factorial at r_b_within = 0.38 (plus full sweep with SDs/MCSEs for Figure 5D)
cfgs_2x2 <- list(
  list(label = "25% Shrink / Factor Mean",   scale_b = 0.75, center_mode = "factor"),
  list(label = "70% Shrink / Factor Mean",   scale_b = 0.30, center_mode = "factor"),
  list(label = "25% Shrink / Neg Mean -0.83", scale_b = 0.75, center_mode = "neg"),
  list(label = "70% Shrink / Neg Mean -0.83", scale_b = 0.30, center_mode = "neg")
)

f2x2_reps <- mclapply(seq_len(R_sweep), function(rep_id) {
  pool <- gen_pool_and_net(gamma_att = 0.08, seed_val = 20261215 + rep_id)
  set.seed(900000 + rep_id)
  eps_a <- rnorm(P_total); eps_b <- rnorm(P_total)
  ra_t <- 0.25; rb_t <- 0.38
  a_z <- (pool$a_true - mean(pool$a_true)) / sd(pool$a_true)
  a_hat <- pmin(pmax(mean(pool$a_true) + 0.50 * sd(pool$a_true) * (ra_t * a_z + sqrt(1 - ra_t^2) * eps_a), 0.5), 4.0)

  base_ev <- eval_one(pool, pool$info_true, "Standard AI-GENIE")
  ora_ev  <- eval_one(pool, pool$info_true, "Oracle IRT-GENIE")

  rows <- list()
  for (cfg in cfgs_2x2) {
    b_hat <- numeric(P_total)
    for (f in seq_len(F_factors)) {
      idx_f <- which(pool$true_fac == f)
      bf <- pool$b_mean_true[idx_f]
      bz <- (bf - mean(bf)) / sd(bf)
      c_val <- if (cfg$center_mode == "factor") mean(bf) else -0.83
      b_hat[idx_f] <- c_val + cfg$scale_b * sd(bf) * (rb_t * bz + sqrt(1 - rb_t^2) * eps_b[idx_f])
    }
    b_mat_hat <- matrix(0, nrow = P_total, ncol = 4)
    for (j in seq_len(P_total)) {
      d_hat <- pmax(diff(pool$b_mat_true[j, ]) + rnorm(3, 0, 0.10), 0.25)
      rb <- c(0, cumsum(d_hat))
      b_mat_hat[j, ] <- rb - mean(rb) + b_hat[j]
    }
    info_hat <- grm_info_matrix(a_hat, b_mat_hat, theta_grid)
    ev_bb <- eval_one(pool, info_hat, "IRT-GENIE Broadband")
    ev_hc <- eval_one(pool, info_hat, "IRT-GENIE High-Cutoff")
    ev <- rbind(ev_bb, ev_hc)
    ev$rep_id <- rep_id
    ev$cell <- cfg$label
    ev$base_min_info <- base_ev$min_info
    ev$base_high_info <- base_ev$high_info
    ev$diff_min_info <- ev$min_info - base_ev$min_info
    ev$diff_high_info <- ev$high_info - base_ev$high_info
    ev$realized_r_b_within <- cor(pool$b_mean_true - ave(pool$b_mean_true, pool$true_fac), b_hat - ave(b_hat, pool$true_fac))
    ev$sd_b_hat <- sd(b_hat)
    rows[[length(rows) + 1]] <- ev
  }
  base_ev$rep_id <- rep_id; base_ev$cell <- "Baseline"; base_ev$base_min_info <- base_ev$min_info
  base_ev$base_high_info <- base_ev$high_info; base_ev$diff_min_info <- 0; base_ev$diff_high_info <- 0
  base_ev$realized_r_b_within <- NA; base_ev$sd_b_hat <- NA
  ora_ev$rep_id <- rep_id; ora_ev$cell <- "Oracle"; ora_ev$base_min_info <- base_ev$min_info
  ora_ev$base_high_info <- base_ev$high_info; ora_ev$diff_min_info <- ora_ev$min_info - base_ev$min_info
  ora_ev$diff_high_info <- ora_ev$high_info - base_ev$high_info; ora_ev$realized_r_b_within <- 1; ora_ev$sd_b_hat <- sd(pool$b_mean_true)
  rbind(base_ev, ora_ev, do.call(rbind, rows))
}, mc.cores = n_cores)

f2x2_df <- do.call(rbind, f2x2_reps)
write.csv(f2x2_df, file.path(out_dir, "study3_2x2_replications.csv"), row.names = FALSE)

# Summarize with means, SDs, paired diff, MCSE, and 95% MC CI
sum_2x2 <- do.call(rbind, lapply(split(f2x2_df, paste(f2x2_df$cell, f2x2_df$method, sep = "||")), function(d) {
  n <- nrow(d); tc <- qt(0.975, df = n - 1)
  md <- mean(d$diff_min_info); mcse <- sd(d$diff_min_info) / sqrt(n)
  data.frame(
    cell = d$cell[1], method = d$method[1], R = n,
    min_info_mean = mean(d$min_info), min_info_sd = sd(d$min_info),
    high_info_mean = mean(d$high_info), high_info_sd = sd(d$high_info),
    b_range_mean = mean(d$b_range), b_range_sd = sd(d$b_range),
    unstable_mean = mean(d$unstable), unstable_sd = sd(d$unstable),
    rmse_low_mean = mean(d$rmse_low), rmse_low_sd = sd(d$rmse_low),
    rmse_mid_mean = mean(d$rmse_mid), rmse_mid_sd = sd(d$rmse_mid),
    rmse_high_mean = mean(d$rmse_high), rmse_high_sd = sd(d$rmse_high),
    diff_min_mean = md, diff_min_mcse = mcse,
    diff_min_ci95_lo = md - tc * mcse, diff_min_ci95_hi = md + tc * mcse,
    sd_b_hat = mean(d$sd_b_hat, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}))
write.csv(sum_2x2, file.path(out_dir, "study3_2x2_summary.csv"), row.names = FALSE)
cat("\n=== STUDY 3: 2x2 FACTORIAL SUMMARY (R = 50, r_b_within = 0.38) ===\n")
print(sum_2x2[, c("cell", "method", "min_info_mean", "min_info_sd", "high_info_mean", "rmse_low_mean", "rmse_high_mean", "diff_min_mean", "diff_min_mcse", "diff_min_ci95_lo", "diff_min_ci95_hi")])

# Paired 2x2 factorial main effects and interaction for IRT-GENIE Broadband
bb <- subset(f2x2_df, method == "IRT-GENIE Broadband")
w <- reshape(bb[, c("rep_id", "cell", "min_info")], idvar = "rep_id", timevar = "cell", direction = "wide")
fm25 <- w[["min_info.25% Shrink / Factor Mean"]]
fm70 <- w[["min_info.70% Shrink / Factor Mean"]]
nm25 <- w[["min_info.25% Shrink / Neg Mean -0.83"]]
nm70 <- w[["min_info.70% Shrink / Neg Mean -0.83"]]

c_center <- 0.5 * ((fm25 - nm25) + (fm70 - nm70))
c_shrink <- 0.5 * ((fm70 - fm25) + (nm70 - nm25))
c_inter  <- (fm70 - fm25) - (nm70 - nm25)

mk_c <- function(nm, v) {
  n <- length(v); m <- mean(v); se <- sd(v) / sqrt(n); tc <- qt(0.975, df = n - 1)
  data.frame(contrast = nm, estimate = m, mcse = se, ci95_lo = m - tc * se, ci95_hi = m + tc * se, stringsAsFactors = FALSE)
}
contrasts_df <- rbind(
  mk_c("Centering main effect (Factor - Neg)", c_center),
  mk_c("Shrinkage main effect (70% - 25%)", c_shrink),
  mk_c("Centering x Shrinkage interaction", c_inter)
)
write.csv(contrasts_df, file.path(out_dir, "study3_2x2_contrasts.csv"), row.names = FALSE)
cat("\n=== STUDY 3: 2x2 FACTORIAL CONTRASTS (R = 50) ===\n")
print(contrasts_df)
