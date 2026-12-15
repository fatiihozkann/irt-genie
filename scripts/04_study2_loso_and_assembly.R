# Study 2: 5-Fold Leave-One-LLM-Out (LOSO-CV) In-Silico IRT Calibration
# and Out-of-Sample Short-Form Scale Assembly Evaluated on Held-Out Human Responses

suppressPackageStartupMessages({
  library(mirt)
  library(EGAnet)
  library(glmnet)
  library(Rglpk)
  library(readxl)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
emp_dir  <- file.path(base_dir, "data", "empirical")
emb_dir  <- file.path(base_dir, "data", "embeddings")
out_dir  <- file.path(base_dir, "results")
source(file.path(base_dir, "R", "irt_genie.R"))

# Load Study 1 extended item table (181 items) & embeddings
items_df   <- read.csv(file.path(out_dir, "study1_items_with_emb_netload.csv"), stringsAsFactors = FALSE)
bge_emb    <- as.matrix(read.csv(file.path(emb_dir, "bge_base_768.csv")))
minilm_emb <- as.matrix(read.csv(file.path(emb_dir, "minilm_384.csv")))
sem_axes   <- read.csv(file.path(emb_dir, "semantic_axes.csv"), stringsAsFactors = FALSE)

# Extract empirical 4-threshold matrices for all 156 AI-GENIE items + cleaned human matrices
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

theta_grid <- seq(-3, 3, by = 0.1)
b_full_mat <- matrix(NA_real_, nrow = nrow(items_df), ncol = 4)
true_info_full <- matrix(NA_real_, nrow = nrow(items_df), ncol = length(theta_grid))
emp_wto_list <- list()
emp_resp_list <- list()

cat("Extracting exact 4-threshold GRM matrices and empirical wTO per LLM...\n")
for (cfg in models_cfg) {
  df_clean <- clean_prolific(file.path(emp_dir, cfg$folder, "data", cfg$raw))
  survey   <- read.csv(file.path(emp_dir, cfg$folder, cfg$csv), stringsAsFactors = FALSE)
  emp_resp_list[[cfg$name]] <- list(data = df_clean, survey = survey)

  uva_emp <- EGAnet::UVA(data = df_clean, cut.off = 0.25, reduce = FALSE, auto = TRUE, verbose = FALSE)
  emp_wto_list[[cfg$name]] <- as.matrix(uva_emp$wto$matrix)

  for (tr in c("agreeableness", "conscientiousness", "extraversion", "neuroticism", "openness")) {
    idx_sub <- which(tolower(survey$characteristic) == tr)
    sub_dat <- df_clean[, idx_sub, drop = FALSE]
    sub_dat <- sub_dat[rowSums(!is.na(sub_dat)) > 0, , drop = FALSE]
    mod <- mirt(sub_dat, 1, itemtype = "graded", verbose = FALSE, technical = list(NCYCLES = 2000))
    cf <- coef(mod, IRTpars = TRUE, simplify = TRUE)$items
    row_idx <- which(items_df$model == cfg$name & items_df$trait == tr)
    stopifnot(length(row_idx) == length(idx_sub))

    # Exact mirt iteminfo for every item (handles both 4-threshold and 3-threshold items cleanly)
    for (j in seq_along(idx_sub)) {
      extr_j <- mirt::extract.item(mod, j)
      true_info_full[row_idx[j], ] <- as.numeric(mirt::iteminfo(extr_j, matrix(theta_grid, ncol = 1)))
    }

    # Align thresholds to (1|2, 2|3, 3|4, 4|5); handle sparse category-1 items (NA in b4)
    b_sub <- cf[, c("b1", "b2", "b3", "b4"), drop = FALSE]
    full_rows <- which(!is.na(b_sub[, 4]))
    mean_gap12 <- mean(b_sub[full_rows, 2] - b_sub[full_rows, 1], na.rm = TRUE)
    for (j in seq_len(nrow(b_sub))) {
      if (is.na(b_sub[j, 4])) {
        obs_min <- min(na.omit(sub_dat[, j]))
        if (obs_min == 2) {
          b2 <- b_sub[j, 1]; b3 <- b_sub[j, 2]; b4 <- b_sub[j, 3]
          b_sub[j, ] <- c(b2 - mean_gap12, b2, b3, b4)
        } else {
          b1 <- b_sub[j, 1]; b2 <- b_sub[j, 2]; b3 <- b_sub[j, 3]
          mean_gap45 <- mean(b_sub[full_rows, 4] - b_sub[full_rows, 3], na.rm = TRUE)
          b_sub[j, ] <- c(b1, b2, b3, b3 + mean_gap45)
        }
      }
    }
    b_full_mat[row_idx, ] <- b_sub
  }
}

# Restrict calibration benchmark to the 156 AI-GENIE items
ai_idx <- which(items_df$model != "Human-BFI")
ai_df  <- items_df[ai_idx, ]
b_ai   <- b_full_mat[ai_idx, , drop = FALSE]
stopifnot(sum(is.na(b_ai)) == 0)
stopifnot(all(apply(b_ai, 1, function(r) all(diff(r) > 0))))
write.csv(b_ai, file.path(out_dir, "study2_emp_b_156.csv"), row.names = FALSE)
true_info_ai <- true_info_full[ai_idx, , drop = FALSE]
bge_ai <- bge_emb[ai_idx, , drop = FALSE]
mini_ai <- minilm_emb[ai_idx, , drop = FALSE]
axes_ai <- sem_axes[ai_idx, , drop = FALSE]

# Load zero-shot local Ollama psychometric judge ratings (aligned 1:1 with ai_df)
judge_df <- read.csv(file.path(emb_dir, "ollama_item_judgments.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(judge_df) == nrow(ai_df), all(judge_df$item_id == ai_df$item_id))
judge_cols <- judge_df[, c("llama_logit_loc", "mistral_logit_loc", "ens_logit_loc", "ens_extremity", "ens_clarity")]

# Lexical cues + zero-shot semantic axes (no Big Five construct labels)
lex_cues <- extract_lexical_intensity_cues(ai_df$item_text)
X_cues <- cbind(
  lex_cues,
  bge_intensity_axis = axes_ai$bge_intensity_axis,
  bge_valence_axis   = axes_ai$bge_valence_axis,
  bge_emb_netload    = ai_df$bge_emb_netload
)

# Check VIF of interpretable cue block
vifs <- compute_vif(X_cues)
vif_df <- data.frame(feature = names(vifs), vif = as.numeric(vifs), stringsAsFactors = FALSE)
write.csv(vif_df, file.path(out_dir, "study2_feature_vif.csv"), row.names = FALSE)
cat("\n=== STUDY 2: INTERPRETABLE FEATURE VIF AUDIT ===\n")
print(vif_df, digits = 3)

# Construct the 4 progressive feature matrices (purely in-silico)
# M1: EGA Embedding Network Loading only
X_M1 <- as.matrix(data.frame(
  bge_emb_netload = ai_df$bge_emb_netload,
  minilm_emb_netload = ai_df$minilm_emb_netload
))

# M2: Lexical + Zero-Shot Semantic Axes + EGA Network Loading
X_M2 <- as.matrix(X_cues)

# M2b: Zero-Shot Local LLM Psychometric Judge + EGA Network Loading
X_M2b <- as.matrix(cbind(
  llama_logit_loc = judge_cols$llama_logit_loc,
  mistral_logit_loc = judge_cols$mistral_logit_loc,
  ens_extremity = judge_cols$ens_extremity,
  ens_clarity = judge_cols$ens_clarity,
  bge_emb_netload = ai_df$bge_emb_netload
))

# M3: MiniLM-384 Embeddings + Lexical + MiniLM Network Loading
X_M3 <- cbind(
  as.matrix(lex_cues),
  minilm_intensity_axis = axes_ai$minilm_intensity_axis,
  minilm_valence_axis   = axes_ai$minilm_valence_axis,
  minilm_emb_netload    = ai_df$minilm_emb_netload,
  mini_ai
)
emb_cols_M3 <- (ncol(X_M3) - ncol(mini_ai) + 1):ncol(X_M3)

# M4: Full IRT-GENIE Calibrator (BGE-768 Embeddings + Lexical + Semantic Axes + BGE Network Loading)
X_M4 <- cbind(as.matrix(X_cues), bge_ai)
emb_cols_M4 <- (ncol(X_M4) - ncol(bge_ai) + 1):ncol(X_M4)

# M5: Hybrid IRT-GENIE (BGE-768 Embeddings + Lexical + Semantic Axes + Zero-Shot LLM Judge)
X_M5 <- cbind(as.matrix(X_cues), as.matrix(judge_cols[, c("llama_logit_loc", "mistral_logit_loc", "ens_extremity", "ens_clarity")]), bge_ai)

# Part 2A: Strict 5-Fold Leave-One-LLM-Out Cross-Validation (LOSO-CV)
ai_models <- c("Gemma-2", "GPT-3.5", "GPT-4o", "Llama-3", "Mixtral")

run_loso <- function(X_mat, model_label, pca_dims = NULL, emb_cols = NULL, alpha = 0.0, match_b_var = FALSE) {
  n_items <- nrow(ai_df)
  pred_a <- numeric(n_items)
  pred_b_mean <- numeric(n_items)
  pred_b_mat <- matrix(0, nrow = n_items, ncol = 4)
  pred_info <- matrix(0, nrow = n_items, ncol = length(theta_grid))

  # Track training-fold trait means to compute leakage-free within-trait demeaned residuals
  tr_trait_mean_a <- numeric(n_items)
  tr_trait_mean_b <- numeric(n_items)
  true_b_mean <- rowMeans(b_ai)

  for (held_m in ai_models) {
    tr_mask <- ai_df$model != held_m
    te_mask <- ai_df$model == held_m
    fit <- fit_insilico_irt(
      X_features = X_mat[tr_mask, , drop = FALSE],
      a_emp = ai_df$a[tr_mask],
      b_mat_emp = b_ai[tr_mask, , drop = FALSE],
      alpha = alpha,
      pca_dims = pca_dims,
      emb_cols = emb_cols,
      nfolds = 5,
      seed = 42
    )
    pr <- predict_insilico_irt(fit, X_mat[te_mask, , drop = FALSE], theta_grid = theta_grid, match_b_variance = match_b_var)
    pred_a[te_mask] <- pr$a_hat
    pred_b_mean[te_mask] <- pr$b_mean_hat
    pred_b_mat[te_mask, ] <- pr$b_mat_hat
    pred_info[te_mask, ] <- pr$info_mat_hat

    for (j in which(te_mask)) {
      tr_same_trait <- tr_mask & (ai_df$trait == ai_df$trait[j])
      tr_trait_mean_a[j] <- mean(ai_df$a[tr_same_trait])
      tr_trait_mean_b[j] <- mean(true_b_mean[tr_same_trait])
    }
  }

  info_corrs <- vapply(seq_len(n_items), function(j) {
    cor(true_info_ai[j, ], pred_info[j, ])
  }, numeric(1))

  res_emp_a   <- ai_df$a - tr_trait_mean_a
  res_pred_a  <- pred_a - tr_trait_mean_a
  res_emp_b   <- true_b_mean - tr_trait_mean_b
  res_pred_b  <- pred_b_mean - tr_trait_mean_b

  metrics <- data.frame(
    calibrator = model_label,
    r_a = cor(ai_df$a, pred_a),
    r_a_within = cor(res_emp_a, res_pred_a),
    rho_a = cor(ai_df$a, pred_a, method = "spearman"),
    rmse_a = sqrt(mean((ai_df$a - pred_a)^2)),
    mae_a = mean(abs(ai_df$a - pred_a)),
    r_b_mean = cor(true_b_mean, pred_b_mean),
    r_b_within = cor(res_emp_b, res_pred_b),
    rho_b_mean = cor(true_b_mean, pred_b_mean, method = "spearman"),
    rmse_b_mean = sqrt(mean((true_b_mean - pred_b_mean)^2)),
    mae_b_mean = mean(abs(true_b_mean - pred_b_mean)),
    r_b1 = cor(b_ai[, 1], pred_b_mat[, 1]),
    r_b4 = cor(b_ai[, 4], pred_b_mat[, 4]),
    mean_tif_shape_r = mean(info_corrs),
    rmse_info = sqrt(mean((true_info_ai - pred_info)^2)),
    stringsAsFactors = FALSE
  )

  list(
    metrics = metrics,
    pred_a = pred_a,
    pred_b_mean = pred_b_mean,
    pred_b_mat = pred_b_mat,
    pred_info = pred_info
  )
}

cat("\nRunning 5-Fold Leave-One-LLM-Out Cross-Validation...\n")
res_M1     <- run_loso(X_M1, "M1: EGA NetLoad Only", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M2     <- run_loso(X_M2, "M2: Lexical + Semantic Axes + NetLoad", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M2b    <- run_loso(X_M2b, "M2b: Zero-Shot LLM Judge + NetLoad", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M3     <- run_loso(X_M3, "M3: MiniLM-384 Full Ridge + Cues", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M4_svd <- run_loso(X_M4, "M4-SVD24: BGE-768 (SVD-24) + Cues", pca_dims = 24, emb_cols = emb_cols_M4, alpha = 0.0)
res_M4     <- run_loso(X_M4, "M4: BGE-768 Full Ridge + Cues", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M5     <- run_loso(X_M5, "M5: Hybrid BGE-768 + Cues + LLM Judge", pca_dims = NULL, emb_cols = NULL, alpha = 0.0)
res_M4_vm  <- run_loso(X_M4, "M4-VM: BGE-768 Full Ridge (Var-Matched b)", pca_dims = NULL, emb_cols = NULL, alpha = 0.0, match_b_var = TRUE)

loso_summary <- rbind(res_M1$metrics, res_M2$metrics, res_M2b$metrics, res_M3$metrics, res_M4_svd$metrics, res_M4$metrics, res_M5$metrics, res_M4_vm$metrics)
write.csv(loso_summary, file.path(out_dir, "study2_loso_cv_summary.csv"), row.names = FALSE)

cat("\n=== STUDY 2A: 5-FOLD LOSO-CV ACCURACY (K = 156 ITEMS) ===\n")
print(loso_summary, digits = 3)

# Save item-level LOSO predictions from M4 and M4-VM for plotting & assembly
loso_preds_df <- data.frame(
  model = ai_df$model,
  trait = ai_df$trait,
  item_id = ai_df$item_id,
  item_text = ai_df$item_text,
  emp_a = ai_df$a,
  emp_b_mean = rowMeans(b_ai),
  emp_b1 = b_ai[, 1],
  emp_b4 = b_ai[, 4],
  pred_M4_a = res_M4$pred_a,
  pred_M4_b_mean = res_M4$pred_b_mean,
  pred_M5_a = res_M5$pred_a,
  pred_M5_b_mean = res_M5$pred_b_mean,
  pred_M4VM_b_mean = res_M4_vm$pred_b_mean,
  pred_M4_b1 = res_M4$pred_b_mat[, 1],
  pred_M4_b4 = res_M4$pred_b_mat[, 4],
  bge_emb_netload = ai_df$bge_emb_netload,
  bge_emb_stab = ai_df$bge_emb_stab,
  stringsAsFactors = FALSE
)
write.csv(loso_preds_df, file.path(out_dir, "study2_loso_item_predictions.csv"), row.names = FALSE)

# Part 2B: Out-of-Sample Short-Form Assembly Evaluated on Real Held-Out Human Responses
# Compare K_c = 3 per trait (15-item BFI-XS across all 25 LLM x trait subscales)
# Use M4-VM (or M4) out-of-sample predicted info + BGE-768 in-silico UVA wTO & stability
cat("\nRunning Part 2B: Out-of-Sample Short-Form Assembly (K_c = 3 & K_c = 4)...\n")

w_pop <- dnorm(theta_grid, 0, 1); w_pop <- w_pop / sum(w_pop)
idx_m2p2 <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_low  <- which(theta_grid >= -2.5 & theta_grid <= -1.0)
idx_high <- which(theta_grid >= 1.0 & theta_grid <= 2.5)

if (!exists("low_tail_traits", inherits = FALSE)) {
  low_tail_traits <- c("extraversion", "neuroticism")
}
stopifnot(is.character(low_tail_traits))
if (!exists("study2_assembly_prefix", inherits = FALSE)) {
  study2_assembly_prefix <- "study2_shortform_assembly"
}

evaluate_selection <- function(sel_idx, emp_info_sub, emp_wto_sub, trait_name, low_traits = low_tail_traits) {
  sel_info <- colSums(emp_info_sub[sel_idx, , drop = FALSE])
  def_idx <- if (trait_name %in% low_traits) idx_low else idx_high
  max_wto <- if (length(sel_idx) >= 2) {
    m <- emp_wto_sub[sel_idx, sel_idx, drop = FALSE]
    diag(m) <- 0
    max(m)
  } else 0
  n_red_25 <- if (length(sel_idx) >= 2) {
    m <- emp_wto_sub[sel_idx, sel_idx, drop = FALSE]
    sum(m[upper.tri(m)] >= 0.25)
  } else 0L

  data.frame(
    emp_info_min_m2p2 = min(sel_info[idx_m2p2]),
    emp_info_def_tail = mean(sel_info[def_idx]),
    emp_info_pop_int  = sum(sel_info * w_pop),
    emp_max_se_m2p2   = 1 / sqrt(max(min(sel_info[idx_m2p2]), 1e-6)),
    emp_se_def_tail   = 1 / sqrt(max(mean(sel_info[def_idx]), 1e-6)),
    emp_max_wto       = max_wto,
    emp_n_wto_25      = n_red_25,
    stringsAsFactors = FALSE
  )
}

assembly_rows <- list()
for (k_target in c(3L, 4L)) {
  for (m in ai_models) {
    m_mask <- ai_df$model == m
    # Compute in-silico BGE-768 UVA wTO within this LLM
    m_bge <- t(bge_ai[m_mask, , drop = FALSE])
    colnames(m_bge) <- ai_df$item_id[m_mask]
    m_uva <- EGAnet::UVA(data = m_bge, cut.off = 0.20, reduce = FALSE, auto = TRUE, verbose = FALSE)
    m_wto_emb <- as.matrix(m_uva$wto$matrix)
    diag(m_wto_emb) <- 0

    survey_m <- emp_resp_list[[m]]$survey
    emp_wto_m <- emp_wto_list[[m]]

    for (tr in c("agreeableness", "conscientiousness", "extraversion", "neuroticism", "openness")) {
      sub_pos <- which(ai_df$model == m & ai_df$trait == tr)
      P_sub <- length(sub_pos)
      if (P_sub <= k_target) next # Need P_sub > k_target to test non-trivial selection

      local_idx_in_m <- which(ai_df$trait[m_mask] == tr)
      emb_sub <- m_bge[, local_idx_in_m, drop = FALSE]
      wto_emb_sub <- m_wto_emb[local_idx_in_m, local_idx_in_m, drop = FALSE]
      nl_sub <- ai_df$bge_emb_netload[sub_pos]
      stab_sub <- ai_df$bge_emb_stab[sub_pos]

      pred_info_sub <- res_M4$pred_info[sub_pos, , drop = FALSE]
      emp_info_sub  <- true_info_ai[sub_pos, , drop = FALSE]

      emp_tr_idx <- which(tolower(survey_m$characteristic) == tr)
      emp_wto_sub <- emp_wto_m[emp_tr_idx, emp_tr_idx, drop = FALSE]

      # 1. Random-Within-EGA (average over 50 draws)
      set.seed(123)
      rand_metrics <- lapply(1:50, function(r) {
        s <- sort(sample(seq_len(P_sub), k_target))
        evaluate_selection(s, emp_info_sub, emp_wto_sub, tr)
      })
      rand_mean <- as.data.frame(lapply(do.call(rbind, rand_metrics), mean))

      # 2. Standard AI-GENIE (Greedy UVA + bootEGA + top embedding network loading)
      sel_aigenie <- aigenie_baseline_select_subscale(
        emb_sub = emb_sub,
        net_loading_sub = nl_sub,
        target_k = k_target,
        uva_cutoff = 0.20,
        stability_sub = stab_sub,
        stability_cutoff = 0.75
      )
      m_aigenie <- evaluate_selection(sel_aigenie, emp_info_sub, emp_wto_sub, tr)

      # 3. IRT-GENIE Broadband Maximin (MILP using LOSO-predicted info + embedding UVA/stab)
      sol_bb <- irt_genie_select_subscale(
        info_mat = pred_info_sub,
        target_k = k_target,
        wto_mat = wto_emb_sub,
        wto_cutoff = 0.20,
        stability_vec = stab_sub,
        stability_cutoff = 0.75,
        theta_grid = theta_grid,
        mode = "maximin_broadband",
        lambda_maximin = 0.75
      )
      m_bb <- evaluate_selection(sol_bb$selected_idx, emp_info_sub, emp_wto_sub, tr)

      # 4. IRT-GENIE Tail-Targeted (targeting empirically deficient tail)
      tail_mode <- if (tr %in% low_tail_traits) "low_cutoff" else "high_cutoff"
      sol_tail <- irt_genie_select_subscale(
        info_mat = pred_info_sub,
        target_k = k_target,
        wto_mat = wto_emb_sub,
        wto_cutoff = 0.20,
        stability_vec = stab_sub,
        stability_cutoff = 0.75,
        theta_grid = theta_grid,
        mode = tail_mode,
        lambda_maximin = 0.75
      )
      m_tail <- evaluate_selection(sol_tail$selected_idx, emp_info_sub, emp_wto_sub, tr)

      # 5. Empirical Oracle MILP (true empirical info + empirical UVA wTO)
      sol_orc <- irt_genie_select_subscale(
        info_mat = emp_info_sub,
        target_k = k_target,
        wto_mat = emp_wto_sub,
        wto_cutoff = 0.25,
        stability_vec = NULL,
        theta_grid = theta_grid,
        mode = "maximin_broadband",
        lambda_maximin = 0.75
      )
      m_orc <- evaluate_selection(sol_orc$selected_idx, emp_info_sub, emp_wto_sub, tr)

      methods_list <- list(
        "Random-Within-EGA" = rand_mean,
        "Standard AI-GENIE" = m_aigenie,
        "IRT-GENIE Broadband" = m_bb,
        "IRT-GENIE Tail-Targeted" = m_tail,
        "Oracle MILP (Empirical)" = m_orc
      )
      for (meth_name in names(methods_list)) {
        row <- methods_list[[meth_name]]
        row$k_target <- k_target
        row$model <- m
        row$trait <- tr
        row$P_pool <- P_sub
        row$method <- meth_name
        assembly_rows[[length(assembly_rows) + 1]] <- row
      }
    }
  }
}

assembly_df <- do.call(rbind, assembly_rows)
write.csv(assembly_df, file.path(out_dir, paste0(study2_assembly_prefix, "_detailed.csv")), row.names = FALSE)

agg_k3 <- aggregate(
  cbind(emp_info_min_m2p2, emp_info_def_tail, emp_info_pop_int, emp_max_se_m2p2, emp_se_def_tail, emp_max_wto, emp_n_wto_25) ~ method,
  data = subset(assembly_df, k_target == 3L),
  FUN = mean
)
agg_k4 <- aggregate(
  cbind(emp_info_min_m2p2, emp_info_def_tail, emp_info_pop_int, emp_max_se_m2p2, emp_se_def_tail, emp_max_wto, emp_n_wto_25) ~ method,
  data = subset(assembly_df, k_target == 4L),
  FUN = mean
)
agg_k3$k_target <- 3L
agg_k4$k_target <- 4L
assembly_summary <- rbind(agg_k3, agg_k4)
write.csv(assembly_summary, file.path(out_dir, paste0(study2_assembly_prefix, "_summary.csv")), row.names = FALSE)

cat("\n=== STUDY 2B: HELD-OUT PROLIFIC SHORT-FORM ASSEMBLY (K_c = 3, ALL 25 SUBSCALES) ===\n")
print(agg_k3, digits = 3)
cat("\n=== STUDY 2B: HELD-OUT PROLIFIC SHORT-FORM ASSEMBLY (K_c = 4, 21 SUBSCALES) ===\n")
print(agg_k4, digits = 3)
