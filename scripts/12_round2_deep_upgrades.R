# Round 2 Deep Upgrades: Empirical Sensitivity Checks, Realistic MC, & Split-Surrogate Study 4 Evaluation
suppressPackageStartupMessages({
  library(readxl)
  library(mirt)
  library(psych)
  library(EGAnet)
  library(igraph)
  library(glmnet)
  library(Rglpk)
  library(irtgenie)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
emp_dir  <- file.path(base_dir, "data", "empirical")
emb_dir  <- file.path(base_dir, "data", "embeddings")
out_dir  <- file.path(base_dir, "results")
setwd(base_dir)
pdf(NULL)

theta_grid <- seq(-3, 3, by = 0.1)
theta_fine <- seq(-3, 3, by = 0.05)
phi_w <- dnorm(theta_fine); phi_w <- phi_w / sum(phi_w)

clean_prolific <- function(raw_path) {
  data <- as.data.frame(read_excel(raw_path))
  data <- data[-1, ]
  keep <- data$Finished == "True" &
    !is.na(data$Q11) &
    data$consent == "I consent to participate in this study"
  items <- data[keep, grepl("item", colnames(data))]
  ordinal <- apply(items, 1:2, function(x) {
    switch(
      tolower(trimws(as.character(x))),
      "strongly disagree" = 1,
      "disagree" = 2,
      "neither agree nor disagree" = 3,
      "agree" = 4,
      "strongly agree" = 5,
      NA_real_
    )
  })
  zero_sd <- apply(ordinal, 1, sd, na.rm = TRUE) != 0
  max_straight <- apply(ordinal, 1, function(x) {
    max(
      sum(x == 1, na.rm = TRUE), sum(x == 2, na.rm = TRUE),
      sum(x == 3, na.rm = TRUE), sum(x == 4, na.rm = TRUE),
      sum(x == 5, na.rm = TRUE)
    ) / ncol(items)
  })
  keep2 <- zero_sd & (max_straight < 0.95)
  as.data.frame(ordinal[keep2, ])
}

models_cfg <- list(
  list(name = "Gemma-2", folder = "gemma-2", raw = "gemma-2_RAW.xlsx", csv = "gemma-2_big-five.csv"),
  list(name = "GPT-3.5", folder = "gpt-3.5", raw = "gpt-3.5_RAW.xlsx", csv = "gpt-35_big-five.csv"),
  list(name = "GPT-4o",  folder = "gpt-4o",  raw = "gpt-4o_RAW.xlsx",  csv = "gpt-4o_big-five.csv"),
  list(name = "Llama-3", folder = "llama-3", raw = "llama-3_RAW.xlsx", csv = "llama-3_big-five.csv"),
  list(name = "Mixtral", folder = "mixtral", raw = "mixtral_RAW.xlsx", csv = "mixtral_big-five.csv")
)

# =========================================================================
# 1. STUDY 1: 5-ITEM LENGTH-STANDARDIZED SE, BFI KEYING, & K=154 CHECK
# =========================================================================
cat("=== 1. STUDY 1 ROUND 2 CHECKS ===\n")
t_full <- read.csv(file.path(out_dir, "study1_trait_full.csv"), stringsAsFactors = FALSE)
tif_df <- read.csv(file.path(out_dir, "irt_tif_curves.csv"), stringsAsFactors = FALSE)
items_ext <- read.csv(file.path(out_dir, "study1_items_with_emb_netload.csv"), stringsAsFactors = FALSE)

# 5-item standardized coverage & SE_5 across models and traits
std5_rows <- list()
for (i in seq_len(nrow(t_full))) {
  m <- t_full$model[i]; tr <- t_full$trait[i]
  sub_tif <- tif_df[tif_df$model == m & tif_df$trait == tr, ]
  sub_tif <- sub_tif[order(sub_tif$theta), ]
  info5_fine <- 5.0 * approx(sub_tif$theta, sub_tif$info_per_item, xout = theta_fine)$y
  std5_rows[[i]] <- data.frame(
    model = m,
    trait = tr,
    se5_m2 = 1 / sqrt(max(5.0 * t_full$info_item_m2[i], 1e-6)),
    se5_0  = 1 / sqrt(max(5.0 * t_full$info_item_0[i], 1e-6)),
    se5_p2 = 1 / sqrt(max(5.0 * t_full$info_item_p2[i], 1e-6)),
    pop_cov5_rel80 = sum(phi_w[info5_fine >= 4.0]),
    stringsAsFactors = FALSE
  )
}
std5_df <- do.call(rbind, std5_rows)
std5_df$source_group <- ifelse(std5_df$model == "Human-BFI", "Human-BFI", "AI-GENIE (5-LLM)")
std5_trait <- aggregate(cbind(se5_m2, se5_0, se5_p2, pop_cov5_rel80) ~ trait + source_group, data = std5_df, FUN = mean)
std5_model <- aggregate(cbind(se5_m2, se5_0, se5_p2, pop_cov5_rel80) ~ model, data = std5_df, FUN = mean)
write.csv(std5_trait, file.path(out_dir, "study1_round2_std5_trait.csv"), row.names = FALSE)
write.csv(std5_model, file.path(out_dir, "study1_round2_std5_model.csv"), row.names = FALSE)
print(std5_trait, digits = 3)
print(std5_model, digits = 3)

# Human-BFI pos- vs reverse-keyed summary
data("bfi.dictionary", package = "psych")
bfi_it <- subset(items_ext, model == "Human-BFI")
bfi_it$keying <- bfi.dictionary[bfi_it$item_id, "Keying"]
cat("Human-BFI b_mean by keying (pos=1 vs rev=-1):\n")
print(aggregate(cbind(a, b_mean, b_min, b_max, b_span) ~ keying, data = bfi_it, FUN = mean), digits = 3)

# K=154 sensitivity check (dropping the 2 zero-floor Mixtral items)
ai_156 <- subset(items_ext, model != "Human-BFI")
ai_154 <- subset(ai_156, pct_floor > 0)
stopifnot(nrow(ai_154) == 154L)
k154_corr <- data.frame(
  predictor = c("Empirical EGA Network Loading", "In-Silico BGE-768 EGA Loading", "In-Silico MiniLM-384 EGA Loading", "Empirical bootEGA Stability"),
  r_a_154      = c(cor(ai_154$net_loading, ai_154$a), cor(ai_154$bge_emb_netload, ai_154$a), cor(ai_154$minilm_emb_netload, ai_154$a), cor(ai_154$boot_stability, ai_154$a)),
  r_b_mean_154 = c(cor(ai_154$net_loading, ai_154$b_mean), cor(ai_154$bge_emb_netload, ai_154$b_mean), cor(ai_154$minilm_emb_netload, ai_154$b_mean), cor(ai_154$boot_stability, ai_154$b_mean)),
  r_b_span_154 = c(cor(ai_154$net_loading, ai_154$b_span), cor(ai_154$bge_emb_netload, ai_154$b_span), cor(ai_154$minilm_emb_netload, ai_154$b_span), cor(ai_154$boot_stability, ai_154$b_span)),
  stringsAsFactors = FALSE
)
write.csv(k154_corr, file.path(out_dir, "study1_round2_k154_corr.csv"), row.names = FALSE)
cat("Study 1 K = 154 sensitivity correlations:\n")
print(k154_corr, digits = 3)

# =========================================================================
# 2. STUDY 2: K=154 & LEAKAGE-FREE CHECKS, M4-BW / M5-BW, LINEAGE CHECK, MILP-NETLOAD
# =========================================================================
cat("\n=== 2. STUDY 2 ROUND 2 CHECKS ===\n")
ai_idx <- which(items_ext$model != "Human-BFI")
ai_df  <- items_ext[ai_idx, ]
bge_ai  <- as.matrix(read.csv(file.path(emb_dir, "bge_base_768.csv")))[ai_idx, , drop = FALSE]
mini_ai <- as.matrix(read.csv(file.path(emb_dir, "minilm_384.csv")))[ai_idx, , drop = FALSE]
axes_ai <- read.csv(file.path(emb_dir, "semantic_axes.csv"), stringsAsFactors = FALSE)[ai_idx, , drop = FALSE]
judges_df <- read.csv(file.path(emb_dir, "ollama_item_judgments.csv"), stringsAsFactors = FALSE)
b_ai_156 <- as.matrix(read.csv(file.path(out_dir, "study2_emp_b_156.csv")))

# Also load empirical GRM item info & UVA matrices
emp_wto_list <- list()
true_info_ai <- matrix(0, nrow = nrow(ai_df), ncol = length(theta_grid))
for (cfg in models_cfg) {
  df_c <- clean_prolific(file.path(emp_dir, cfg$folder, "data", cfg$raw))
  surv_c <- read.csv(file.path(emp_dir, cfg$folder, cfg$csv), stringsAsFactors = FALSE)
  emp_uva <- EGAnet::UVA(data = df_c, cut.off = 0.25, reduce = FALSE, auto = TRUE, verbose = FALSE)
  w_emp <- as.matrix(emp_uva$wto$matrix); diag(w_emp) <- 0
  emp_wto_list[[cfg$name]] <- list(survey = surv_c, wto = w_emp)
  for (tr in c("agreeableness", "conscientiousness", "extraversion", "neuroticism", "openness")) {
    e_idx <- which(tolower(surv_c$characteristic) == tr)
    g_mod <- mirt(df_c[, e_idx, drop = FALSE], 1, itemtype = "graded", verbose = FALSE, technical = list(NCYCLES = 2000))
    ai_sub <- which(ai_df$model == cfg$name & ai_df$trait == tr)
    for (loc_j in seq_along(ai_sub)) {
      true_info_ai[ai_sub[loc_j], ] <- as.numeric(iteminfo(extract.item(g_mod, loc_j), matrix(theta_grid, ncol = 1)))
    }
  }
}

lex_cues <- extract_lexical_intensity_cues(ai_df$item_text)
X_cues <- cbind(
  lex_cues,
  bge_intensity_axis = axes_ai$bge_intensity_axis,
  bge_valence_axis   = axes_ai$bge_valence_axis,
  bge_emb_netload    = ai_df$bge_emb_netload
)
judge_cues <- judges_df[, c("llama_logit_loc", "mistral_logit_loc", "ens_extremity", "ens_clarity")]
X_M4 <- cbind(as.matrix(X_cues), bge_ai)
X_M5 <- cbind(as.matrix(X_cues), as.matrix(judge_cues), bge_ai)

ai_models <- c("Gemma-2", "GPT-3.5", "GPT-4o", "Llama-3", "Mixtral")
run_loso_sub <- function(X_mat, b_mat, subset_mask, label, cue_cols = NULL, cue_penalty = 0.08) {
  sub_idx <- which(subset_mask)
  Xs <- X_mat[sub_idx, , drop = FALSE]
  as <- ai_df$a[sub_idx]
  bs <- b_mat[sub_idx, , drop = FALSE]
  ms <- ai_df$model[sub_idx]
  ts <- ai_df$trait[sub_idx]
  infos <- true_info_ai[sub_idx, , drop = FALSE]

  n <- length(sub_idx)
  pa <- numeric(n); pb <- numeric(n); pbm <- matrix(0, n, 4); pi <- matrix(0, n, length(theta_grid))
  ma <- numeric(n); mb <- numeric(n); tb <- rowMeans(bs)

  for (hm in ai_models) {
    tr <- ms != hm; te <- ms == hm
    fit <- fit_insilico_irt(Xs[tr, , drop = FALSE], as[tr], bs[tr, , drop = FALSE], alpha = 0, nfolds = 5L, seed = 42L, cue_cols = cue_cols, cue_penalty = cue_penalty)
    pr <- predict_insilico_irt(fit, Xs[te, , drop = FALSE], theta_grid = theta_grid)
    pa[te] <- pr$a_hat; pb[te] <- pr$b_mean_hat; pbm[te, ] <- pr$b_mat_hat; pi[te, ] <- pr$info_mat_hat
    for (j in which(te)) {
      st <- tr & (ts == ts[j])
      ma[j] <- mean(as[st]); mb[j] <- mean(tb[st])
    }
  }
  r_info <- mean(vapply(seq_len(n), function(j) cor(infos[j, ], pi[j, ]), numeric(1)))
  data.frame(
    model_spec = label,
    k_items = n,
    r_a = cor(as, pa),
    r_a_within = cor(as - ma, pa - ma),
    r_b = cor(tb, pb),
    r_b_within = cor(tb - mb, pb - mb),
    rho_b = cor(tb, pb, method = "spearman"),
    rmse_b = sqrt(mean((tb - pb)^2)),
    sd_pred_b = sd(pb),
    r_b1 = cor(bs[, 1], pbm[, 1]),
    r_b4 = cor(bs[, 4], pbm[, 4]),
    mean_info_r = r_info,
    stringsAsFactors = FALSE
  )
}

keep_154 <- ai_df$pct_floor > 0
keep_156 <- rep(TRUE, nrow(ai_df))

s2_checks <- rbind(
  run_loso_sub(X_M4, b_ai_156, keep_156, "M4 (K=156, uniform ridge)"),
  run_loso_sub(X_M4, b_ai_156, keep_154, "M4 (K=154, complete 5-cat items)"),
  run_loso_sub(X_M5, b_ai_156, keep_156, "M5 (K=156, uniform ridge)"),
  run_loso_sub(X_M5, b_ai_156, keep_154, "M5 (K=154, complete 5-cat items)"),
  run_loso_sub(X_M4, b_ai_156, keep_156, "M4-BW (K=156, cue_penalty=0.08)", cue_cols = 1:9, cue_penalty = 0.08),
  run_loso_sub(X_M5, b_ai_156, keep_156, "M5-BW (K=156, cue_penalty=0.08)", cue_cols = 1:13, cue_penalty = 0.08)
)

# Lineage-free Mistral-only check on Llama-3 fold (vs dual Llama3.1+Mistral judge)
X_M2b_dual <- cbind(as.matrix(judge_cues), bge_emb_netload = ai_df$bge_emb_netload)
X_M2b_mistral <- as.matrix(data.frame(
  mistral_logit_loc = judges_df$mistral_logit_loc,
  mistral_extremity = judges_df$mistral_extremity,
  mistral_clarity   = judges_df$mistral_clarity,
  bge_emb_netload   = ai_df$bge_emb_netload
))
fit_dual <- fit_insilico_irt(X_M2b_dual[ai_df$model != "Llama-3", ], ai_df$a[ai_df$model != "Llama-3"], b_ai_156[ai_df$model != "Llama-3", ], alpha = 0, nfolds = 5L, seed = 42L)
fit_mist <- fit_insilico_irt(X_M2b_mistral[ai_df$model != "Llama-3", ], ai_df$a[ai_df$model != "Llama-3"], b_ai_156[ai_df$model != "Llama-3", ], alpha = 0, nfolds = 5L, seed = 42L)
pr_dual <- predict_insilico_irt(fit_dual, X_M2b_dual[ai_df$model == "Llama-3", ], theta_grid)
pr_mist <- predict_insilico_irt(fit_mist, X_M2b_mistral[ai_df$model == "Llama-3", ], theta_grid)
tb_ll <- rowMeans(b_ai_156[ai_df$model == "Llama-3", ])
cat(sprintf("Llama-3 fold M2b r_b: Dual judges = %.3f | Mistral-only (lineage-free) = %.3f\n",
            cor(tb_ll, pr_dual$b_mean_hat), cor(tb_ll, pr_mist$b_mean_hat)))
write.csv(s2_checks, file.path(out_dir, "study2_round2_checks.csv"), row.names = FALSE)
print(s2_checks, digits = 3)

# Study 2B: active BGE wTO>=0.20 edges, relaxation counts, & MILP-NetLoad ablation
# Fit M4 LOSO info matrix on 156 items
info_M4 <- matrix(0, nrow = nrow(ai_df), ncol = length(theta_grid))
for (hm in ai_models) {
  tr <- ai_df$model != hm; te <- ai_df$model == hm
  fit <- fit_insilico_irt(X_M4[tr, , drop = FALSE], ai_df$a[tr], b_ai_156[tr, , drop = FALSE], alpha = 0, nfolds = 5L, seed = 42L)
  info_M4[te, ] <- predict_insilico_irt(fit, X_M4[te, , drop = FALSE], theta_grid = theta_grid)$info_mat_hat
}

w_pop <- dnorm(theta_grid, 0, 1); w_pop <- w_pop / sum(w_pop)
idx_m2p2 <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_low  <- which(theta_grid >= -2.5 & theta_grid <= -1.0)
idx_high <- which(theta_grid >= 1.0 & theta_grid <= 2.5)
eval_sel <- function(sel_idx, emp_info_sub, emp_wto_sub, tr) {
  sel_info <- colSums(emp_info_sub[sel_idx, , drop = FALSE])
  def_idx <- if (tr %in% c("extraversion", "neuroticism")) idx_low else idx_high
  m <- emp_wto_sub[sel_idx, sel_idx, drop = FALSE]; diag(m) <- 0
  data.frame(
    emp_info_min_m2p2 = min(sel_info[idx_m2p2]),
    emp_info_def_tail = mean(sel_info[def_idx]),
    emp_info_pop_int  = sum(sel_info * w_pop),
    emp_max_se_m2p2   = 1 / sqrt(max(min(sel_info[idx_m2p2]), 1e-6)),
    emp_se_def_tail   = 1 / sqrt(max(mean(sel_info[def_idx]), 1e-6)),
    emp_max_wto       = max(m),
    emp_n_wto_25      = sum(m[upper.tri(m)] >= 0.25)
  )
}

n_wto20_subscales <- 0L
n_relaxed_bb <- 0L
n_total_sub <- 0L
abl_rows <- list()
for (k_target in c(3L, 4L)) {
  for (m in ai_models) {
    m_mask <- ai_df$model == m
    m_bge <- t(bge_ai[m_mask, , drop = FALSE]); colnames(m_bge) <- ai_df$item_id[m_mask]
    m_uva <- EGAnet::UVA(data = m_bge, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
    m_wto_emb <- as.matrix(m_uva$wto$matrix); diag(m_wto_emb) <- 0
    surv_m <- emp_wto_list[[m]]$survey
    emp_wto_m <- emp_wto_list[[m]]$wto

    for (tr in c("agreeableness", "conscientiousness", "extraversion", "neuroticism", "openness")) {
      sub_pos <- which(ai_df$model == m & ai_df$trait == tr)
      if (length(sub_pos) <= k_target) next
      loc_m <- which(ai_df$trait[m_mask] == tr)
      wto_sub <- m_wto_emb[loc_m, loc_m, drop = FALSE]
      nl_sub <- ai_df$bge_emb_netload[sub_pos]
      stab_sub <- ai_df$bge_emb_stab[sub_pos]
      emp_info_sub <- true_info_ai[sub_pos, , drop = FALSE]
      emp_tr_idx <- which(tolower(surv_m$characteristic) == tr)
      emp_wto_sub <- emp_wto_m[emp_tr_idx, emp_tr_idx, drop = FALSE]

      if (k_target == 3L) {
        n_total_sub <- n_total_sub + 1L
        n_wto20_subscales <- n_wto20_subscales + sum(wto_sub[upper.tri(wto_sub)] >= 0.20)
      }

      # MILP maximizing pure BGE Network Loading under identical conflict graph (no GRM info)
      nl_info_dummy <- matrix(rep(nl_sub, length(theta_grid)), nrow = length(sub_pos), ncol = length(theta_grid))
      sol_nl <- irt_genie_select_subscale(nl_info_dummy, k_target, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "weighted_integral", 0.0)
      sol_bb <- irt_genie_select_subscale(info_M4[sub_pos, , drop = FALSE], k_target, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "maximin_broadband", 0.75)
      if (sol_bb$effective_wto > 0.20 + 1e-9) n_relaxed_bb <- n_relaxed_bb + 1L

      r_nl <- eval_sel(sol_nl$selected_idx, emp_info_sub, emp_wto_sub, tr)
      r_nl$k_target <- k_target; r_nl$method <- "MILP-NetLoad (No GRM)"; r_nl$model <- m; r_nl$trait <- tr
      abl_rows[[length(abl_rows) + 1L]] <- r_nl
    }
  }
}
abl_df <- do.call(rbind, abl_rows)
abl_agg <- aggregate(cbind(emp_info_min_m2p2, emp_info_def_tail, emp_info_pop_int, emp_max_se_m2p2, emp_se_def_tail, emp_max_wto, emp_n_wto_25) ~ k_target + method, data = abl_df, FUN = mean)
cat(sprintf("Active within-subscale BGE wTO>=0.20 pairs (across 25 subscales): %d | Relaxed MILP subscales (across 48 runs): %d\n", n_wto20_subscales, n_relaxed_bb))
print(abl_agg, digits = 3)
write.csv(abl_agg, file.path(out_dir, "study2_round2_assembly_ablation.csv"), row.names = FALSE)

# Also compute SE across subscales for Table 4 methods
s2_det <- read.csv(file.path(out_dir, "study2_shortform_assembly_detailed.csv"), stringsAsFactors = FALSE)
s2_se <- aggregate(cbind(emp_info_min_m2p2, emp_info_def_tail, emp_n_wto_25) ~ k_target + method, data = s2_det, FUN = function(x) sd(x) / sqrt(length(x)))
write.csv(s2_se, file.path(out_dir, "study2_round2_subscale_se.csv"), row.names = FALSE)

# =========================================================================
# 3. STUDY 3: FULL TABLE 5 SDs & REALISTIC WITHIN-TRAIT NOISE + SHRINKAGE SENSITIVITY
# =========================================================================
cat("\n=== 3. STUDY 3 ROUND 2 CHECKS ===\n")
mc_rep <- read.csv(file.path(out_dir, "study3_mc_replications.csv"), stringsAsFactors = FALSE)
mc_all_sd <- aggregate(
  cbind(min_info_m2p2, high_cut_info, b_mean_range, doublet_pairs_retained, unstable_items_retained, rmse_theta_low, rmse_theta_mid, rmse_theta_high) ~ regime + method,
  data = mc_rep, FUN = sd
)
write.csv(mc_all_sd, file.path(out_dir, "study3_round2_full_sds.csv"), row.names = FALSE)
print(mc_all_sd, digits = 3)

# Run R = 50 realistic within-trait correlation (r_a~0.25, r_b~0.38) + L2 shrinkage sensitivity on Continuum-Stratified pools
sim_grm_resp <- function(theta, a_vec, b_mat) {
  N <- length(theta); P <- length(a_vec); M <- ncol(b_mat)
  resp <- matrix(1L, N, P); u <- matrix(runif(N * P), N, P)
  for (j in seq_len(P)) {
    p_cum <- sapply(seq_len(M), function(m) 1 / (1 + exp(-a_vec[j] * (theta - b_mat[j, m]))))
    resp[, j] <- 1L + rowSums(u[, j] < p_cum)
  }
  resp
}
eap_score_grm <- function(resp_sub, a_sub, b_sub, q_grid = seq(-4, 4, by = 0.1)) {
  N <- nrow(resp_sub); P <- ncol(resp_sub); Q <- length(q_grid); M <- ncol(b_sub)
  log_lik <- matrix(rep(dnorm(q_grid, 0, 1, log = TRUE), each = N), N, Q)
  for (j in seq_len(P)) {
    ps <- cbind(1, sapply(seq_len(M), function(m) 1 / (1 + exp(-a_sub[j] * (q_grid - b_sub[j, m])))), 0)
    clp <- matrix(0, M + 1, Q)
    for (c in seq_len(M + 1)) clp[c, ] <- log(pmax(ps[, c] - ps[, c + 1], 1e-12))
    log_lik <- log_lik + clp[resp_sub[, j], , drop = FALSE]
  }
  w <- exp(log_lik - apply(log_lik, 1, max)); w <- w / rowSums(w)
  as.numeric(w %*% q_grid)
}

F_fac <- 5L; P_fac <- 20L; P_tot <- 100L; K_sel <- 6L; D_emb <- 512L; N_resp <- 1000L
trait_offsets <- c(-1.3, -1.0, 0.2, -0.1, -0.9)
idx_hi_cut <- which(theta_grid >= 1.25 & theta_grid <= 2.50)

real_rows <- list()
ext_cors <- numeric(50)
loc_clean <- numeric(50); loc_unstab <- numeric(50)

for (r_id in seq_len(50)) {
  set.seed(20261203 + 10000L + r_id)
  true_fac <- rep(1:5, each = 20)
  item_ids <- paste0("I_", sprintf("%03d", 1:100))
  role <- rep(c(rep("clean", 12), rep("doublet", 6), rep("unstable", 2)), times = 5)
  dbl_id <- rep(c(rep(0, 12), 1, 1, 2, 2, 3, 3, 0, 0), times = 5)
  for (f in 1:5) {
    idx_f <- which(true_fac == f); nz <- dbl_id[idx_f] > 0
    dbl_id[idx_f[nz]] <- dbl_id[idx_f[nz]] + (f - 1L) * 3L
  }
  a_true <- runif(100, 1.30, 2.50); a_true[role == "unstable"] <- runif(10, 0.85, 1.30)
  b_mean_true <- numeric(100)
  for (f in 1:5) {
    idx_f <- which(true_fac == f)
    tiers <- rep(c(-1.75, -0.90, 0.0, 0.90, 1.75), length.out = 20)
    b_mean_true[idx_f] <- sample(tiers) + runif(20, -0.25, 0.25)
  }
  for (d_id in 1:15) {
    di <- which(dbl_id == d_id)
    b_mean_true[di[2]] <- b_mean_true[di[1]] + rnorm(1, 0, 0.08)
    a_true[di[2]] <- a_true[di[1]] + rnorm(1, 0, 0.08)
  }
  b_mat_true <- matrix(0, 100, 4)
  for (j in 1:100) { dlt <- runif(3, 0.65, 1.05); rb <- c(0, cumsum(dlt)); b_mat_true[j, ] <- rb - mean(rb) + b_mean_true[j] }
  for (d_id in 1:15) { di <- which(dbl_id == d_id); b_mat_true[di[2], ] <- b_mat_true[di[1], ] + rnorm(4, 0, 0.06) }
  info_true <- grm_info_matrix(a_true, b_mat_true, theta_grid)

  U_fac <- qr.Q(qr(matrix(rnorm(D_emb * 5), D_emb, 5)))
  U_int <- rnorm(D_emb); U_int <- U_int - as.numeric(U_fac %*% crossprod(U_fac, U_int)); U_int <- U_int / sqrt(sum(U_int^2))
  U_dbl <- matrix(rnorm(D_emb * 15), D_emb, 15); U_dbl <- sweep(U_dbl, 2, sqrt(colSums(U_dbl^2)), "/")
  emb_mat <- matrix(0, D_emb, 100); colnames(emb_mat) <- item_ids
  for (j in 1:100) {
    f <- true_fac[j]
    ext_dist <- abs(b_mean_true[j] - trait_offsets[f])
    lam_fac <- pmin(pmax(0.45 + 0.16 * (a_true[j] - 1.3) - 0.08 * ext_dist, 0.30), 0.85)
    v <- lam_fac * U_fac[, f]
    if (role[j] == "unstable") { f2 <- (f %% 5) + 1L; v <- 0.42 * U_fac[, f] + 0.38 * U_fac[, f2] }
    if (dbl_id[j] > 0) v <- v + 0.65 * U_dbl[, dbl_id[j]]
    v <- v + 0.25 * (b_mean_true[j] / 2.0) * U_int + rnorm(D_emb, 0, 0.032)
    emb_mat[, j] <- v / sqrt(sum(v^2))
  }
  ega_res <- EGAnet::EGA(emb_mat, model = "TMFG", algorithm = "walktrap", plot.EGA = FALSE, verbose = FALSE)
  nl <- as.numeric(apply(abs(as.matrix(EGAnet::net.loads(ega_res)$std)[item_ids, , drop = FALSE]), 1, max, na.rm = TRUE))
  uva_res <- EGAnet::UVA(emb_mat, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
  wto_mat <- as.matrix(uva_res$wto$matrix)[item_ids, item_ids]; diag(wto_mat) <- 0
  ext_dists_all <- vapply(1:100, function(j) abs(b_mean_true[j] - trait_offsets[true_fac[j]]), numeric(1))
  ext_cors[r_id] <- cor(nl, ext_dists_all)
  loc_clean[r_id] <- mean(abs(b_mean_true[role == "clean"]))
  loc_unstab[r_id] <- mean(abs(b_mean_true[role == "unstable"]))

  # Empirical within-trait calibration fidelity + Study 4 Ridge shrinkage:
  # r_a_within ~ 0.25, r_b_within ~ 0.38, shrunk toward -0.83 with slope 0.35
  a_shr <- pmin(pmax(0.25 * a_true + 0.75 * mean(a_true) + rnorm(100, 0, 0.34), 0.5), 4.0)
  b_shr_raw <- -0.83 + 0.35 * (b_mean_true - mean(b_mean_true)) + rnorm(100, 0, 0.90)
  b_shr <- -0.83 + 0.35 * (b_shr_raw + 0.83) # matches compressed SD (~0.35) & r~0.38
  # Within-factor SD-restored thresholds (target_within_sd = 0.95) keeping identical noisy ordering
  b_rest <- b_shr
  for (f in 1:5) {
    fi <- which(true_fac == f)
    b_rest[fi] <- mean(b_shr[fi]) + (0.95 / sd(b_shr[fi])) * (b_shr[fi] - mean(b_shr[fi]))
  }
  build_bmat <- function(bm) {
    out <- matrix(0, 100, 4)
    for (j in 1:100) {
      d_h <- pmax(diff(b_mat_true[j, ]) + rnorm(3, 0, 0.10), 0.25)
      rb <- c(0, cumsum(d_h)); out[j, ] <- rb - mean(rb) + bm[j]
    }
    out
  }
  info_shr  <- grm_info_matrix(a_shr, build_bmat(b_shr), theta_grid)
  info_rest <- grm_info_matrix(a_shr, build_bmat(b_rest), theta_grid)

  theta_resp <- matrix(rnorm(N_resp * 5), N_resp, 5)
  resp_list <- lapply(1:5, function(f) sim_grm_resp(theta_resp[, f], a_true[true_fac == f], b_mat_true[true_fac == f, , drop = FALSE]))

  for (meth in c("Standard AI-GENIE", "IRT-GENIE Broadband (Shrunk Within)", "IRT-GENIE Broadband (SD-Restored)", "IRT-GENIE High-Cutoff (SD-Restored)")) {
    min_i <- numeric(5); hi_i <- numeric(5); rng_b <- numeric(5); r_hi <- numeric(5); r_lo <- numeric(5)
    for (f in 1:5) {
      fi <- which(true_fac == f)
      if (meth == "Standard AI-GENIE") {
        sel <- aigenie_baseline_select_subscale(emb_mat[, fi], nl[fi], K_sel, 0.20, NULL, 0.75)
      } else if (meth == "IRT-GENIE Broadband (Shrunk Within)") {
        sel <- irt_genie_select_subscale(info_shr[fi, ], K_sel, wto_mat[fi, fi], 0.20, NULL, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
      } else if (meth == "IRT-GENIE Broadband (SD-Restored)") {
        sel <- irt_genie_select_subscale(info_rest[fi, ], K_sel, wto_mat[fi, fi], 0.20, NULL, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
      } else {
        sel <- irt_genie_select_subscale(info_rest[fi, ], K_sel, wto_mat[fi, fi], 0.20, NULL, 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
      }
      sg <- fi[sel]; sit <- colSums(info_true[sg, ])
      min_i[f] <- min(sit[idx_m2p2]); hi_i[f] <- mean(sit[idx_hi_cut]); rng_b[f] <- max(b_mean_true[sg]) - min(b_mean_true[sg])
      th_h <- eap_score_grm(resp_list[[f]][, sel], a_true[sg], b_mat_true[sg, ])
      th_t <- theta_resp[, f]
      r_lo[f] <- sqrt(mean((th_h[th_t <= -1.5] - th_t[th_t <= -1.5])^2))
      r_hi[f] <- sqrt(mean((th_h[th_t >= 1.5] - th_t[th_t >= 1.5])^2))
    }
    real_rows[[length(real_rows) + 1L]] <- data.frame(
      rep = r_id, method = meth, min_info_m2p2 = mean(min_i), high_cut_info = mean(hi_i),
      b_mean_range = mean(rng_b), rmse_theta_low = mean(r_lo), rmse_theta_high = mean(r_hi), stringsAsFactors = FALSE
    )
  }
}
real_df <- do.call(rbind, real_rows)
real_agg <- aggregate(cbind(min_info_m2p2, high_cut_info, b_mean_range, rmse_theta_low, rmse_theta_high) ~ method, data = real_df, FUN = mean)
cat(sprintf("Synthetic cor(net_loading, |b - mu_f|) mean = %.3f | Clean |b|=%.3f vs Unstable |b|=%.3f\n",
            mean(ext_cors), mean(loc_clean), mean(loc_unstab)))
write.csv(real_agg, file.path(out_dir, "study3_round2_realistic_mc.csv"), row.names = FALSE)
print(real_agg, digits = 3)

# =========================================================================
# 4. STUDY 4: BLOCK-WEIGHTED M4/M5 + SD-RESTORED + MINILM SPLIT-SURROGATE & FACET GATE
# =========================================================================
cat("\n=== 4. STUDY 4 ROUND 2 SPLIT-SURROGATE & BLOCK-WEIGHTED CHECKS ===\n")
s4_df   <- read.csv(file.path(out_dir, "study4_all_items_calibrated.csv"), stringsAsFactors = FALSE)
s4_bge  <- as.matrix(read.csv(file.path(emb_dir, "study4_bge_768.csv")))
s4_mini <- as.matrix(read.csv(file.path(emb_dir, "study4_minilm_384.csv")))
s4_axes <- read.csv(file.path(emb_dir, "study4_semantic_axes.csv"), stringsAsFactors = FALSE)
s4_lex  <- extract_lexical_intensity_cues(s4_df$item_text)

# Compute MiniLM in-silico network loadings for Study 4 pools (for independent M3 evaluator)
s4_df$minilm_emb_netload <- NA_real_
for (dom in unique(s4_df$domain)) {
  for (cond in unique(s4_df$prompt_condition)) {
    idx <- which(s4_df$domain == dom & s4_df$prompt_condition == cond)
    em_mini <- t(s4_mini[idx, , drop = FALSE]); colnames(em_mini) <- s4_df$item_id[idx]
    nf_mini <- compute_embedding_network_features(em_mini, ega_model = "TMFG", boot_iter = 20L, uva_cutoff = 0.20, seed = 42L)
    s4_df$minilm_emb_netload[idx] <- nf_mini$net_loading
  }
}

# Fit Training Calibrators on Study 1 (K=156): M4 (uniform), M4-BW (cue_penalty=0.08), and independent M3 (MiniLM)
fit_M4_uni <- fit_insilico_irt(X_M4, ai_df$a, b_ai_156, alpha = 0, nfolds = 5L, seed = 42L)
fit_M4_bw  <- fit_insilico_irt(X_M4, ai_df$a, b_ai_156, alpha = 0, nfolds = 5L, seed = 42L, cue_cols = 1:9, cue_penalty = 0.08)

X_M3_tr <- cbind(
  as.matrix(lex_cues),
  minilm_intensity_axis = axes_ai$minilm_intensity_axis,
  minilm_valence_axis   = axes_ai$minilm_valence_axis,
  minilm_emb_netload    = ai_df$minilm_emb_netload,
  mini_ai
)
fit_M3_bw <- fit_insilico_irt(X_M3_tr, ai_df$a, b_ai_156, alpha = 0, nfolds = 5L, seed = 42L, cue_cols = 1:9, cue_penalty = 0.08)

X_s4_bge <- cbind(
  as.matrix(s4_lex),
  bge_intensity_axis = s4_axes$bge_intensity_axis,
  bge_valence_axis   = s4_axes$bge_valence_axis,
  bge_emb_netload    = s4_df$bge_emb_netload,
  s4_bge
)
X_s4_mini <- cbind(
  as.matrix(s4_lex),
  minilm_intensity_axis = s4_axes$minilm_intensity_axis,
  minilm_valence_axis   = s4_axes$minilm_valence_axis,
  minilm_emb_netload    = s4_df$minilm_emb_netload,
  s4_mini
)

pr_s4_m4uni <- predict_insilico_irt(fit_M4_uni, X_s4_bge, theta_grid)
pr_s4_m4bw  <- predict_insilico_irt(fit_M4_bw, X_s4_bge, theta_grid)
sub_keys <- paste(s4_df$domain, s4_df$prompt_condition, s4_df$trait, sep = "__")
pr_s4_m4bw_sd <- predict_insilico_irt(fit_M4_bw, X_s4_bge, theta_grid, subscale_vec = sub_keys, target_within_sd = 0.70)
pr_s4_m3_eval <- predict_insilico_irt(fit_M3_bw, X_s4_mini, theta_grid)

s4_df$b_m4_bw    <- pr_s4_m4bw$b_mean_hat
s4_df$b_m4_bw_sd <- pr_s4_m4bw_sd$b_mean_hat
s4_df$b_m3_eval  <- pr_s4_m3_eval$b_mean_hat
s4_df$facet_margin <- s4_axes$bge_facet_margin

cat("Study 4 Continuum-Stratified Tier Means (M4 Uniform vs. M4-BW vs. M4-BW+SD vs. Independent M3 MiniLM):\n")
tier_cmp <- aggregate(
  cbind(pred_b_mean, b_m4_bw, b_m4_bw_sd, b_m3_eval) ~ domain + target_tier,
  data = subset(s4_df, prompt_condition == "Continuum-Stratified"), FUN = mean
)
print(tier_cmp, digits = 3)
write.csv(tier_cmp, file.path(out_dir, "study4_round2_tier_comparison.csv"), row.names = FALSE)

cat("Study 4 Facet Alignment Margin > 0 pass rate (%):\n")
print(aggregate(I(facet_margin > 0) ~ domain + prompt_condition, data = s4_df, FUN = mean) , digits = 3)

# Cross-surrogate evaluation: run selectors using M4-Uni or M4-BW-SD, evaluate BOTH M4 info AND independent M3 info
split_rows <- list()
for (dom in unique(s4_df$domain)) {
  traits_dom <- unique(s4_df$trait[s4_df$domain == dom])
  for (cond in c("Standard AI-GENIE", "Continuum-Stratified")) {
    idx_pool <- which(s4_df$domain == dom & s4_df$prompt_condition == cond)
    emb_pool <- t(s4_bge[idx_pool, , drop = FALSE]); colnames(emb_pool) <- s4_df$item_id[idx_pool]
    nf_pool  <- compute_embedding_network_features(emb_pool, ega_model = "TMFG", boot_iter = 50L, uva_cutoff = 0.20, seed = 42L)

    specs <- if (cond == "Standard AI-GENIE") {
      c("Standard AI-GENIE", "IRT-GENIE Broadband (M4)", "IRT-GENIE Broadband (M4-BW+SD)")
    } else {
      c("Standard AI-GENIE", "IRT-GENIE Broadband (M4)", "IRT-GENIE Broadband (M4-BW+SD)", "IRT-GENIE High-Cutoff (M4-BW+SD)")
    }

    for (sp in specs) {
      sub_res <- list()
      for (tr in traits_dom) {
        tg <- which(s4_df$domain == dom & s4_df$prompt_condition == cond & s4_df$trait == tr)
        tl <- match(s4_df$item_id[tg], colnames(emb_pool))
        wto_sub <- nf_pool$wto_mat[tl, tl, drop = FALSE]
        nl_sub  <- s4_df$bge_emb_netload[tg]
        st_sub  <- s4_df$bge_emb_stab[tg]

        if (sp == "Standard AI-GENIE") {
          loc <- aigenie_baseline_select_subscale(emb_pool[, tl, drop = FALSE], nl_sub, 5L, 0.20, st_sub, 0.75)
        } else if (sp == "IRT-GENIE Broadband (M4)") {
          loc <- irt_genie_select_subscale(pr_s4_m4uni$info_mat_hat[tg, ], 5L, wto_sub, 0.20, st_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
        } else if (sp == "IRT-GENIE Broadband (M4-BW+SD)") {
          loc <- irt_genie_select_subscale(pr_s4_m4bw_sd$info_mat_hat[tg, ], 5L, wto_sub, 0.20, st_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
        } else {
          loc <- irt_genie_select_subscale(pr_s4_m4bw_sd$info_mat_hat[tg, ], 5L, wto_sub, 0.20, st_sub, 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
        }
        sg <- tg[loc]
        tif_m3 <- colSums(pr_s4_m3_eval$info_mat_hat[sg, , drop = FALSE])
        sub_res[[tr]] <- data.frame(
          m3_min_info_m2p2  = min(tif_m3[idx_m2p2]),
          m3_hicut_info     = mean(tif_m3[idx_hi_cut]),
          m3_b_span         = max(s4_df$b_m3_eval[sg]) - min(s4_df$b_m3_eval[sg]),
          m4_bwsd_b_span    = max(s4_df$b_m4_bw_sd[sg]) - min(s4_df$b_m4_bw_sd[sg]),
          pct_high_tier     = mean(s4_df$target_tier[sg] == "high_theta") * 100,
          pct_facet_aligned = mean(s4_df$facet_margin[sg] > 0) * 100
        )
      }
      agg_s <- as.data.frame(lapply(do.call(rbind, sub_res), mean))
      agg_s$domain <- dom; agg_s$prompt_condition <- cond; agg_s$spec <- sp
      split_rows[[length(split_rows) + 1L]] <- agg_s
    }
  }
}
split_df <- do.call(rbind, split_rows)
write.csv(split_df, file.path(out_dir, "study4_round2_split_surrogate.csv"), row.names = FALSE)
print(split_df[, c("domain", "prompt_condition", "spec", "m3_min_info_m2p2", "m3_hicut_info", "m4_bwsd_b_span", "pct_high_tier", "pct_facet_aligned")], digits = 3)
cat("DONE ALL ROUND 2 CHECKS.\n")
