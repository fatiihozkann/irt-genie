# Study 4: End-to-End Live LLM Generation Evaluation
# Compares Standard AI-GENIE Prompting vs. Continuum-Stratified Prompting
# on Big Five (5 traits) and AI Anxiety (4 factors), evaluated via BGE-768 EGA/UVA/bootEGA
# and In-Silico IRT-GENIE Calibrator trained on the 156 empirical AI-GENIE items.

suppressPackageStartupMessages({
  library(EGAnet)
  library(igraph)
  library(glmnet)
  library(Rglpk)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
out_dir  <- file.path(base_dir, "results")
emb_dir  <- file.path(base_dir, "data", "embeddings")
setwd(base_dir)
pdf(NULL)
source(file.path(base_dir, "R", "irt_genie.R"))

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

# 1. Fit Full IRT-GENIE Calibrator (M4: BGE-768 + Lexical + Semantic Axes + Network Loading)
#    on all 156 empirical AI-GENIE items
items_emp <- read.csv(file.path(out_dir, "study1_items_with_emb_netload.csv"), stringsAsFactors = FALSE)
ai_idx <- which(items_emp$model != "Human-BFI")
ai_df  <- items_emp[ai_idx, ]

bge_emp  <- as.matrix(read.csv(file.path(emb_dir, "bge_base_768.csv")))[ai_idx, , drop = FALSE]
axes_emp <- read.csv(file.path(emb_dir, "semantic_axes.csv"), stringsAsFactors = FALSE)[ai_idx, , drop = FALSE]
b_ai_emp <- as.matrix(read.csv(file.path(out_dir, "study2_emp_b_156.csv")))
stopifnot(nrow(b_ai_emp) == nrow(ai_df))

lex_emp <- extract_lexical_intensity_cues(ai_df$item_text)
X_train <- cbind(
  as.matrix(lex_emp),
  bge_intensity_axis = axes_emp$bge_intensity_axis,
  bge_valence_axis   = axes_emp$bge_valence_axis,
  bge_emb_netload    = ai_df$bge_emb_netload,
  bge_emp
)

theta_grid <- seq(-3, 3, by = 0.1)
cal_fit <- fit_insilico_irt(
  X_features = X_train,
  a_emp = ai_df$a,
  b_mat_emp = b_ai_emp,
  alpha = 0.0,
  nfolds = 5L,
  seed = 42L
)

# 2. Load Study 4 Live-Generated Items and BGE-768 Embeddings
s4_df   <- read.csv(file.path(base_dir, "data", "study4_live_generated_items.csv"), stringsAsFactors = FALSE)
s4_bge  <- as.matrix(read.csv(file.path(emb_dir, "study4_bge_768.csv")))
s4_axes <- read.csv(file.path(emb_dir, "study4_semantic_axes.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(s4_df) == nrow(s4_bge), nrow(s4_df) == nrow(s4_axes))

s4_lex <- extract_lexical_intensity_cues(s4_df$item_text)
s4_df$bge_emb_netload <- NA_real_
s4_df$bge_emb_stab    <- NA_real_

# 3. Evaluate each Domain x Prompt Condition
net_cache <- list()
for (dom in unique(s4_df$domain)) {
  for (cond in unique(s4_df$prompt_condition)) {
    idx <- which(s4_df$domain == dom & s4_df$prompt_condition == cond)
    emb_mat <- t(s4_bge[idx, , drop = FALSE])
    colnames(emb_mat) <- s4_df$item_id[idx]

    nf <- compute_embedding_network_features(
      emb_matrix = emb_mat,
      ega_model = "TMFG",
      boot_iter = 100L,
      uva_cutoff = 0.20,
      seed = 42L
    )
    s4_df$bge_emb_netload[idx] <- nf$net_loading
    s4_df$bge_emb_stab[idx]    <- nf$stability

    true_fac <- as.integer(factor(s4_df$trait[idx]))
    nmi_val <- igraph::compare(true_fac, nf$wc, method = "nmi")
    ari_val <- calc_ari(true_fac, nf$wc)
    net_cache[[paste(dom, cond, sep = "__")]] <- list(idx = idx, emb = emb_mat, nf = nf, nmi = nmi_val, ari = ari_val)
  }
}

# Predict GRM parameters for all Study 4 live items
X_s4 <- cbind(
  as.matrix(s4_lex),
  bge_intensity_axis = s4_axes$bge_intensity_axis,
  bge_valence_axis   = s4_axes$bge_valence_axis,
  bge_emb_netload    = s4_df$bge_emb_netload,
  s4_bge
)
s4_pred <- predict_insilico_irt(cal_fit, X_s4, theta_grid = theta_grid)
s4_df$pred_a      <- s4_pred$a_hat
s4_df$pred_b_mean <- s4_pred$b_mean_hat
s4_df$pred_b1     <- s4_pred$b_mat_hat[, 1]
s4_df$pred_b4     <- s4_pred$b_mat_hat[, 4]
write.csv(s4_df, file.path(out_dir, "study4_all_items_calibrated.csv"), row.names = FALSE)

# 4. Assemble K_c = 5 items per trait/factor across Prompt x Assembly Strategies
K_sel <- 5L
idx_m2p2   <- which(theta_grid >= -2.0 & theta_grid <= 2.0)
idx_low    <- which(theta_grid >= -2.5 & theta_grid <= -1.0)
idx_high   <- which(theta_grid >= 1.0 & theta_grid <= 2.5)
idx_hicut  <- which(theta_grid >= 1.25 & theta_grid <= 2.50)

summary_rows <- list()
tif_rows     <- list()
showcase_rows <- list()

for (dom in unique(s4_df$domain)) {
  traits_dom <- unique(s4_df$trait[s4_df$domain == dom])
  for (cond in c("Standard AI-GENIE", "Continuum-Stratified")) {
    nc <- net_cache[[paste(dom, cond, sep = "__")]]
    pool_idx <- nc$idx
    wto_pool <- nc$nf$wto_mat

    strategies <- if (cond == "Standard AI-GENIE") {
      c("Standard AI-GENIE", "IRT-GENIE Broadband")
    } else {
      c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE High-Cutoff")
    }

    for (strat in strategies) {
      sub_metrics <- list()
      dom_tif_mat <- matrix(0, nrow = length(traits_dom), ncol = length(theta_grid))

      for (ti in seq_along(traits_dom)) {
        tr <- traits_dom[ti]
        tr_global_idx <- which(s4_df$domain == dom & s4_df$prompt_condition == cond & s4_df$trait == tr)
        tr_local_idx  <- match(s4_df$item_id[tr_global_idx], colnames(nc$emb))

        emb_sub  <- nc$emb[, tr_local_idx, drop = FALSE]
        wto_sub  <- wto_pool[tr_local_idx, tr_local_idx, drop = FALSE]
        nl_sub   <- s4_df$bge_emb_netload[tr_global_idx]
        stab_sub <- s4_df$bge_emb_stab[tr_global_idx]
        info_sub <- s4_pred$info_mat_hat[tr_global_idx, , drop = FALSE]

        if (strat == "Standard AI-GENIE") {
          sel_loc <- aigenie_baseline_select_subscale(emb_sub, nl_sub, K_sel, uva_cutoff = 0.20, stability_sub = stab_sub, stability_cutoff = 0.75)
        } else if (strat == "IRT-GENIE Broadband") {
          sel_loc <- irt_genie_select_subscale(info_sub, K_sel, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "maximin_broadband", 0.75)$selected_idx
        } else {
          sel_loc <- irt_genie_select_subscale(info_sub, K_sel, wto_sub, 0.20, stab_sub, 0.75, theta_grid, "high_cutoff", 0.75)$selected_idx
        }

        sel_glob <- tr_global_idx[sel_loc]
        sel_info <- colSums(s4_pred$info_mat_hat[sel_glob, , drop = FALSE])
        dom_tif_mat[ti, ] <- sel_info

        w_sub <- wto_sub[sel_loc, sel_loc, drop = FALSE]; diag(w_sub) <- 0
        sub_metrics[[ti]] <- data.frame(
          min_info_m2p2 = min(sel_info[idx_m2p2]),
          mean_info_low = mean(sel_info[idx_low]),
          mean_info_high = mean(sel_info[idx_high]),
          mean_info_hicut = mean(sel_info[idx_hicut]),
          b_mean_span = max(s4_df$pred_b_mean[sel_glob]) - min(s4_df$pred_b_mean[sel_glob]),
          b_mean_sd   = sd(s4_df$pred_b_mean[sel_glob]),
          mean_a_hat  = mean(s4_df$pred_a[sel_glob]),
          max_wto     = max(w_sub),
          n_wto_20    = sum(w_sub[upper.tri(w_sub)] >= 0.20),
          pct_low_tier  = mean(s4_df$target_tier[sel_glob] == "low_theta") * 100,
          pct_mid_tier  = mean(s4_df$target_tier[sel_glob] == "mid_theta") * 100,
          pct_high_tier = mean(s4_df$target_tier[sel_glob] == "high_theta") * 100,
          stringsAsFactors = FALSE
        )

        # Save showcase items for BigFive extraversion & AIAnxiety learning_anxiety
        if ((dom == "BigFive" && tr == "extraversion") || (dom == "AIAnxiety" && tr == "learning_anxiety")) {
          if (strat %in% c("Standard AI-GENIE", "IRT-GENIE Broadband")) {
            for (sg in sel_glob) {
              showcase_rows[[length(showcase_rows) + 1L]] <- data.frame(
                domain = dom,
                prompt_condition = cond,
                selector = strat,
                trait = tr,
                target_tier = s4_df$target_tier[sg],
                item_text = s4_df$item_text[sg],
                pred_a = s4_df$pred_a[sg],
                pred_b_mean = s4_df$pred_b_mean[sg],
                stringsAsFactors = FALSE
              )
            }
          }
        }
      }

      agg <- as.data.frame(lapply(do.call(rbind, sub_metrics), mean))
      agg$domain <- dom
      agg$prompt_condition <- cond
      agg$selector <- strat
      agg$label <- paste0(cond, " + ", strat)
      agg$pool_ega_nmi <- nc$nmi
      agg$pool_ega_ari <- nc$ari
      summary_rows[[length(summary_rows) + 1L]] <- agg

      tif_rows[[length(tif_rows) + 1L]] <- data.frame(
        domain = dom,
        prompt_condition = cond,
        selector = strat,
        label = paste0(cond, " + ", strat),
        theta = theta_grid,
        mean_subscale_info = colMeans(dom_tif_mat),
        stringsAsFactors = FALSE
      )
    }
  }
}

s4_summary <- do.call(rbind, summary_rows)
s4_tif     <- do.call(rbind, tif_rows)
s4_show    <- do.call(rbind, showcase_rows)

write.csv(s4_summary, file.path(out_dir, "study4_live_generation_summary.csv"), row.names = FALSE)
write.csv(s4_tif,     file.path(out_dir, "study4_tif_curves.csv"), row.names = FALSE)
write.csv(s4_show,    file.path(out_dir, "study4_selected_items_showcase.csv"), row.names = FALSE)

cat("=== STUDY 4 LIVE GENERATION & ASSEMBLY SUMMARY (K_c = 5 / TRAIT) ===\n")
print(s4_summary[, c("domain", "label", "pool_ega_nmi", "min_info_m2p2", "mean_info_low", "mean_info_hicut", "b_mean_span", "max_wto", "n_wto_20")], digits = 3)
