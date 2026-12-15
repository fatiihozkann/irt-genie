# Reviewer Revision Verification Checks (BRM Panel M1-M4, m5)
# 1. Recompute Study 1 empirical EGA + bootEGA on repaired N = 4,979 datasets (post Strongly Disagree fix)
# 2. Compute VIF for M3 (MiniLM-384 cues) and M5 (Hybrid + Judge cues)
# 3. Compare Study 2B short-form assembly using M5 vs. M4 LOSO-CV predictions
# 4. Compute Study 4 tier-mean shrinkage and post-selection K_c = 5 EGA NMI/ARI
# 5. Execute smoke test of corrected Listing 1 against installed `irtgenie` package

suppressPackageStartupMessages({
  library(readxl)
  library(mirt)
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

# -------------------------------------------------------------------------
# 1. Study 1 Repaired N = 4,979 Empirical EGA + bootEGA (Already updated on disk)
# -------------------------------------------------------------------------
items_ext <- read.csv(file.path(out_dir, "study1_items_with_emb_netload.csv"), stringsAsFactors = FALSE)
sens_df <- read.csv(file.path(out_dir, "study1_repaired_vs_osf_ega_check.csv"), stringsAsFactors = FALSE)
corr_tbl <- read.csv(file.path(out_dir, "study1_network_vs_irt_correlations.csv"), stringsAsFactors = FALSE)
cat("=== 1. STUDY 1 REPAIRED N = 4,979 EMPIRICAL EGA SUMMARY ===\n")
print(sens_df, digits = 4)
print(corr_tbl, digits = 3)

# -------------------------------------------------------------------------
# 2. Study 2: M3 (MiniLM) VIF & M5 vs. M4 Short-Form Assembly Check
# -------------------------------------------------------------------------
cat("\n=== 2. STUDY 2: M3 VIF & M5 SHORT-FORM ASSEMBLY CHECK ===\n")
ai_idx <- which(items_ext$model != "Human-BFI")
ai_df <- items_ext[ai_idx, ]

bge_ai  <- as.matrix(read.csv(file.path(emb_dir, "bge_base_768.csv")))[ai_idx, , drop = FALSE]
mini_ai <- as.matrix(read.csv(file.path(emb_dir, "minilm_384.csv")))[ai_idx, , drop = FALSE]
axes_ai <- read.csv(file.path(emb_dir, "semantic_axes.csv"), stringsAsFactors = FALSE)[ai_idx, , drop = FALSE]
judges_df <- read.csv(file.path(emb_dir, "ollama_item_judgments.csv"), stringsAsFactors = FALSE)
b_ai <- as.matrix(read.csv(file.path(out_dir, "study2_emp_b_156.csv")))

lex_cues <- extract_lexical_intensity_cues(ai_df$item_text)
X_M3_cues <- data.frame(
  lex_cues,
  minilm_intensity_axis = axes_ai$minilm_intensity_axis,
  minilm_valence_axis   = axes_ai$minilm_valence_axis,
  minilm_emb_netload    = ai_df$minilm_emb_netload
)
vifs_M3 <- compute_vif(X_M3_cues)
cat("M3 MiniLM cues max VIF =", round(max(vifs_M3), 3), "\n")
print(round(vifs_M3, 3))

stopifnot(nrow(judges_df) == nrow(ai_df), all(judges_df$item_id == ai_df$item_id))
judge_cues <- judges_df[, c("llama_logit_loc", "mistral_logit_loc", "ens_extremity", "ens_clarity")]
X_M4_cues <- data.frame(
  lex_cues,
  bge_intensity_axis = axes_ai$bge_intensity_axis,
  bge_valence_axis   = axes_ai$bge_valence_axis,
  bge_emb_netload    = ai_df$bge_emb_netload
)
vifs_M5_cues <- compute_vif(cbind(X_M4_cues, judge_cues))
cat("M5 BGE+Judge cues max VIF =", round(max(vifs_M5_cues), 3), "\n")
print(round(vifs_M5_cues, 3))
write.csv(
  data.frame(
    model_block = c(rep("M3_cues", length(vifs_M3)), rep("M5_cues", length(vifs_M5_cues))),
    feature = c(names(vifs_M3), names(vifs_M5_cues)),
    vif = c(as.numeric(vifs_M3), as.numeric(vifs_M5_cues)),
    stringsAsFactors = FALSE
  ),
  file.path(out_dir, "study2_m3_m5_vif.csv"),
  row.names = FALSE
)

# Recompute M4 & M5 LOSO pred_info and compare in Study 2B
theta_grid <- seq(-3, 3, by = 0.1)
ai_models <- c("Gemma-2", "GPT-3.5", "GPT-4o", "Llama-3", "Mixtral")
X_M4 <- cbind(as.matrix(X_M4_cues), bge_ai)
X_M5 <- cbind(as.matrix(X_M4_cues), as.matrix(judge_cues), bge_ai)

get_loso_info <- function(X_mat) {
  pred_info <- matrix(0, nrow = nrow(ai_df), ncol = length(theta_grid))
  for (held_m in ai_models) {
    tr_mask <- ai_df$model != held_m
    te_mask <- ai_df$model == held_m
    fit <- fit_insilico_irt(X_M4[tr_mask, , drop = FALSE], ai_df$a[tr_mask], b_ai[tr_mask, , drop = FALSE], alpha = 0.0, nfolds = 5L, seed = 42L)
    if (ncol(X_mat) != ncol(X_M4)) {
      fit <- fit_insilico_irt(X_mat[tr_mask, , drop = FALSE], ai_df$a[tr_mask], b_ai[tr_mask, , drop = FALSE], alpha = 0.0, nfolds = 5L, seed = 42L)
    }
    pr <- predict_insilico_irt(fit, X_mat[te_mask, , drop = FALSE], theta_grid = theta_grid)
    pred_info[te_mask, ] <- pr$info_mat_hat
  }
  pred_info
}

info_M4 <- get_loso_info(X_M4)
info_M5 <- get_loso_info(X_M5)

# Reconstruct empirical GRM item info and empirical UVA wTO on Prolific surveys
models_cfg <- list(
  list(name = "Gemma-2", folder = "gemma-2", raw = "gemma-2_RAW.xlsx", alg = "walktrap"),
  list(name = "GPT-3.5", folder = "gpt-3.5", raw = "gpt-3.5_RAW.xlsx", alg = "louvain"),
  list(name = "GPT-4o",  folder = "gpt-4o",  raw = "gpt-4o_RAW.xlsx",  alg = "walktrap"),
  list(name = "Llama-3", folder = "llama-3", raw = "llama-3_RAW.xlsx", alg = "walktrap"),
  list(name = "Mixtral", folder = "mixtral", raw = "mixtral_RAW.xlsx", alg = "walktrap")
)
emp_wto_list <- list()
true_info_ai <- matrix(0, nrow = nrow(ai_df), ncol = length(theta_grid))
for (cfg in models_cfg) {
  df_c <- clean_prolific(file.path(emp_dir, cfg$folder, "data", cfg$raw))
  surv_c <- read.csv(file.path(emp_dir, cfg$folder, switch(cfg$name, "Gemma-2"="gemma-2_big-five.csv", "GPT-3.5"="gpt-35_big-five.csv", "GPT-4o"="gpt-4o_big-five.csv", "Llama-3"="llama-3_big-five.csv", "Mixtral"="mixtral_big-five.csv")), stringsAsFactors = FALSE)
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

idx_m2p2 <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_low  <- which(theta_grid >= -2.5 & theta_grid <= -1.0)
idx_high <- which(theta_grid >= 1.0 & theta_grid <= 2.5)
w_pop <- dnorm(theta_grid, 0, 1); w_pop <- w_pop / sum(w_pop)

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

m5_rows <- list()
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
      stab_sub <- ai_df$bge_emb_stab[sub_pos]
      emp_info_sub <- true_info_ai[sub_pos, , drop = FALSE]
      emp_tr_idx <- which(tolower(surv_m$characteristic) == tr)
      emp_wto_sub <- emp_wto_m[emp_tr_idx, emp_tr_idx, drop = FALSE]
      tail_mode <- if (tr %in% c("extraversion", "neuroticism")) "low_cutoff" else "high_cutoff"

      for (cal in c("M4", "M5")) {
        pinfo <- if (cal == "M4") info_M4[sub_pos, , drop = FALSE] else info_M5[sub_pos, , drop = FALSE]
        s_bb <- irt_genie_select_subscale(pinfo, k_target, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
        s_tl <- irt_genie_select_subscale(pinfo, k_target, wto_sub, 0.20, stab_sub, 0.75, theta_grid, tail_mode, 0.75)$selected_idx
        r_bb <- eval_sel(s_bb, emp_info_sub, emp_wto_sub, tr); r_bb$k_target <- k_target; r_bb$calibrator <- cal; r_bb$selector <- "Broadband"
        r_tl <- eval_sel(s_tl, emp_info_sub, emp_wto_sub, tr); r_tl$k_target <- k_target; r_tl$calibrator <- cal; r_tl$selector <- "Tail-Targeted"
        m5_rows[[length(m5_rows) + 1L]] <- rbind(r_bb, r_tl)
      }
    }
  }
}
m5_df <- do.call(rbind, m5_rows)
m5_agg <- aggregate(
  cbind(emp_info_min_m2p2, emp_info_def_tail, emp_info_pop_int, emp_max_se_m2p2, emp_se_def_tail, emp_max_wto, emp_n_wto_25) ~ k_target + selector + calibrator,
  data = m5_df, FUN = mean
)
write.csv(m5_agg, file.path(out_dir, "study2_m5_assembly_check.csv"), row.names = FALSE)
print(m5_agg, digits = 3)

# -------------------------------------------------------------------------
# 3. Study 4: Tier Means & Post-Selection EGA Recovery
# -------------------------------------------------------------------------
cat("\n=== 3. STUDY 4: TIER CALIBRATION MEANS & POST-SELECTION EGA ===\n")
s4_df  <- read.csv(file.path(out_dir, "study4_all_items_calibrated.csv"), stringsAsFactors = FALSE)
s4_bge <- as.matrix(read.csv(file.path(emb_dir, "study4_bge_768.csv")))

tier_means <- aggregate(
  cbind(pred_a, pred_b_mean, bge_emb_netload) ~ domain + prompt_condition + target_tier,
  data = s4_df, FUN = mean
)
write.csv(tier_means, file.path(out_dir, "study4_tier_calibration_means.csv"), row.names = FALSE)
print(subset(tier_means, prompt_condition == "Continuum-Stratified"), digits = 3)

# Reconstruct each Study 4 selected 25- or 20-item scale and run EGA(TMFG)
s4_fit <- fit_insilico_irt(X_M4, ai_df$a, b_ai, alpha = 0.0, nfolds = 5L, seed = 42L)
s4_axes <- read.csv(file.path(emb_dir, "study4_semantic_axes.csv"), stringsAsFactors = FALSE)
s4_lex <- extract_lexical_intensity_cues(s4_df$item_text)
X_s4 <- cbind(
  as.matrix(s4_lex),
  bge_intensity_axis = s4_axes$bge_intensity_axis,
  bge_valence_axis   = s4_axes$bge_valence_axis,
  bge_emb_netload    = s4_df$bge_emb_netload,
  s4_bge
)
s4_pred <- predict_insilico_irt(s4_fit, X_s4, theta_grid = theta_grid)

post_rows <- list()
for (dom in unique(s4_df$domain)) {
  traits_dom <- unique(s4_df$trait[s4_df$domain == dom])
  for (cond in c("Standard AI-GENIE", "Continuum-Stratified")) {
    idx_pool <- which(s4_df$domain == dom & s4_df$prompt_condition == cond)
    emb_pool <- t(s4_bge[idx_pool, , drop = FALSE]); colnames(emb_pool) <- s4_df$item_id[idx_pool]
    nf_pool <- compute_embedding_network_features(emb_pool, ega_model = "TMFG", boot_iter = 100L, uva_cutoff = 0.20, seed = 42L)
    strats <- if (cond == "Standard AI-GENIE") c("Standard AI-GENIE", "IRT-GENIE Broadband") else c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE High-Cutoff")

    for (strat in strats) {
      sel_global_all <- integer(0)
      for (tr in traits_dom) {
        tr_g <- which(s4_df$domain == dom & s4_df$prompt_condition == cond & s4_df$trait == tr)
        tr_l <- match(s4_df$item_id[tr_g], colnames(emb_pool))
        emb_sub <- emb_pool[, tr_l, drop = FALSE]
        wto_sub <- nf_pool$wto_mat[tr_l, tr_l, drop = FALSE]
        nl_sub  <- s4_df$bge_emb_netload[tr_g]
        st_sub  <- s4_df$bge_emb_stab[tr_g]
        info_sub <- s4_pred$info_mat_hat[tr_g, , drop = FALSE]

        if (strat == "Standard AI-GENIE") {
          loc <- aigenie_baseline_select_subscale(emb_sub, nl_sub, 5L, 0.20, st_sub, 0.75)
        } else if (strat == "IRT-GENIE Broadband") {
          loc <- irt_genie_select_subscale(info_sub, 5L, wto_sub, 0.20, st_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
        } else {
          loc <- irt_genie_select_subscale(info_sub, 5L, wto_sub, 0.20, st_sub, 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
        }
        sel_global_all <- c(sel_global_all, tr_g[loc])
      }
      emb_sel <- t(s4_bge[sel_global_all, , drop = FALSE])
      colnames(emb_sel) <- s4_df$item_id[sel_global_all]
      ega_sel <- EGAnet::EGA(data = emb_sel, model = "TMFG", plot.EGA = FALSE, verbose = FALSE)
      true_f <- as.integer(factor(s4_df$trait[sel_global_all]))
      post_rows[[length(post_rows) + 1L]] <- data.frame(
        domain = dom,
        prompt_condition = cond,
        selector = strat,
        k_total = length(sel_global_all),
        post_n_dims = as.integer(ega_sel$n.dim),
        post_ega_nmi = igraph::compare(true_f, ega_sel$wc, method = "nmi"),
        post_ega_ari = calc_ari(true_f, ega_sel$wc),
        stringsAsFactors = FALSE
      )
    }
  }
}
post_df <- do.call(rbind, post_rows)
write.csv(post_df, file.path(out_dir, "study4_reviewer_diagnostics.csv"), row.names = FALSE)
print(post_df, digits = 3)

# -------------------------------------------------------------------------
# 4. Smoke Test of Corrected Listing 1 against `irtgenie` Package
# -------------------------------------------------------------------------
cat("\n=== 4. LISTING 1 EXECUTABILITY SMOKE TEST ===\n")
prompts <- build_continuum_stratified_prompt(
  construct_name = "AI Learning Anxiety",
  attributes = c("complexity overwhelm", "technical intimidation", "falling behind"),
  items_per_tier = 8L
)
stopifnot(length(prompts) == 3L)
idx_demo <- which(s4_df$domain == "AIAnxiety" & s4_df$prompt_condition == "Continuum-Stratified" & s4_df$trait == "learning_anxiety")
emb_matrix <- t(s4_bge[idx_demo, , drop = FALSE]); colnames(emb_matrix) <- s4_df$item_id[idx_demo]
net <- compute_embedding_network_features(emb_matrix, uva_cutoff = 0.20, boot_iter = 20L, seed = 42L)
cal_fit <- fit_insilico_irt(X_M4, a_emp = ai_df$a, b_mat_emp = b_ai)
pred <- predict_insilico_irt(cal_fit, X_s4[idx_demo, , drop = FALSE], theta_grid = seq(-3, 3, by = 0.1))
res <- irt_genie_select_subscale(
  info_mat = pred$info_mat_hat, target_k = 5L, wto_mat = net$wto_mat,
  stability_vec = net$stability, theta_grid = seq(-3, 3, by = 0.1),
  mode = "maximin_broadband", lambda_maximin = 0.75
)
stopifnot(length(res$selected_idx) == 5L, res$status == 0L)
cat("Listing 1 smoke test PASSED cleanly (selected indices:", paste(res$selected_idx, collapse = ", "), ").\n")
