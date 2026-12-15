# Study 1 Extended Audit: Full GRM Parametric & Information Diagnostics
# across AI-GENIE's N = 4,964 Empirical Dataset vs. Human BFI (N = 2,800)
# plus Pure In-Silico Embedding EGA Network Loadings vs. Empirical GRM Parameters.

suppressPackageStartupMessages({
  library(mirt)
  library(psych)
  library(EGAnet)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
out_dir  <- file.path(base_dir, "results")
emb_dir  <- file.path(base_dir, "data", "embeddings")
source(file.path(base_dir, "R", "irt_genie.R"))

items_df  <- read.csv(file.path(out_dir, "irt_item_parameters.csv"), stringsAsFactors = FALSE)
traits_df <- read.csv(file.path(out_dir, "irt_trait_summary.csv"), stringsAsFactors = FALSE)
tif_df    <- read.csv(file.path(out_dir, "irt_tif_curves.csv"), stringsAsFactors = FALSE)

# 1. Load local open-weight embeddings (181 items)
bge_emb    <- as.matrix(read.csv(file.path(emb_dir, "bge_base_768.csv")))
minilm_emb <- as.matrix(read.csv(file.path(emb_dir, "minilm_384.csv")))
stopifnot(nrow(bge_emb) == nrow(items_df), nrow(minilm_emb) == nrow(items_df))

# 2. Compute pure in-silico embedding EGA network loadings & UVA wTO within each LLM survey
items_df$bge_emb_netload    <- NA_real_
items_df$bge_emb_stab       <- NA_real_
items_df$minilm_emb_netload <- NA_real_
items_df$minilm_emb_stab    <- NA_real_

ai_models <- setdiff(unique(items_df$model), "Human-BFI")
for (m in ai_models) {
  idx <- which(items_df$model == m)
  sub_ids <- paste0("item_", seq_along(idx))

  mat_bge <- t(bge_emb[idx, , drop = FALSE])
  colnames(mat_bge) <- sub_ids
  feat_bge <- compute_embedding_network_features(mat_bge, ega_model = "TMFG", boot_iter = 100, seed = 42)
  items_df$bge_emb_netload[idx] <- feat_bge$net_loading
  items_df$bge_emb_stab[idx]    <- feat_bge$stability

  mat_mini <- t(minilm_emb[idx, , drop = FALSE])
  colnames(mat_mini) <- sub_ids
  feat_mini <- compute_embedding_network_features(mat_mini, ega_model = "TMFG", boot_iter = 100, seed = 42)
  items_df$minilm_emb_netload[idx] <- feat_mini$net_loading
  items_df$minilm_emb_stab[idx]    <- feat_mini$stability
}

# 3. Compute conditional SE(theta) and proportion of N(0,1) population with reliability >= 0.80 (I(theta) >= 4.0)
theta_fine <- seq(-3, 3, by = 0.05)
phi_w <- dnorm(theta_fine)
phi_w <- phi_w / sum(phi_w)

se_rows <- list()
for (i in seq_len(nrow(traits_df))) {
  m <- traits_df$model[i]
  tr <- traits_df$trait[i]
  sub_tif <- subset(tif_df, model == m & trait == tr)
  sub_tif <- sub_tif[order(sub_tif$theta), ]

  info_at <- function(th) {
    approx(sub_tif$theta, sub_tif$total_info, xout = th)$y
  }
  info_p_at <- function(th) {
    approx(sub_tif$theta, sub_tif$info_per_item, xout = th)$y
  }

  info_fine <- info_at(theta_fine)
  prop_rel80 <- sum(phi_w[info_fine >= 4.0])
  prop_rel70 <- sum(phi_w[info_fine >= (1 / 0.30)])

  se_rows[[i]] <- data.frame(
    model = m,
    trait = tr,
    k_items = traits_df$k_items[i],
    se_m2 = 1 / sqrt(pmax(info_at(-2.0), 1e-6)),
    se_m1 = 1 / sqrt(pmax(info_at(-1.0), 1e-6)),
    se_0  = 1 / sqrt(pmax(info_at(0.0), 1e-6)),
    se_p1 = 1 / sqrt(pmax(info_at(1.0), 1e-6)),
    se_p2 = 1 / sqrt(pmax(info_at(2.0), 1e-6)),
    info_item_m2 = info_p_at(-2.0),
    info_item_0  = info_p_at(0.0),
    info_item_p2 = info_p_at(2.0),
    pop_cov_rel80 = prop_rel80,
    pop_cov_rel70 = prop_rel70,
    stringsAsFactors = FALSE
  )
}
se_df <- do.call(rbind, se_rows)
study1_trait_full <- merge(traits_df, se_df, by = c("model", "trait", "k_items"), sort = FALSE)
write.csv(study1_trait_full, file.path(out_dir, "study1_trait_full.csv"), row.names = FALSE)
write.csv(items_df, file.path(out_dir, "study1_items_with_emb_netload.csv"), row.names = FALSE)

# 4. Summary of correlations: Empirical EGA vs. Pure In-Silico Embedding EGA against GRM parameters
ai_only <- subset(items_df, model != "Human-BFI")
corr_tbl <- data.frame(
  predictor = c(
    "Empirical EGA Network Loading",
    "In-Silico BGE-768 EGA Loading",
    "In-Silico MiniLM-384 EGA Loading",
    "Empirical bootEGA Stability",
    "In-Silico BGE-768 bootEGA Stability"
  ),
  r_a = c(
    cor(ai_only$net_loading, ai_only$a, use = "complete.obs"),
    cor(ai_only$bge_emb_netload, ai_only$a, use = "complete.obs"),
    cor(ai_only$minilm_emb_netload, ai_only$a, use = "complete.obs"),
    cor(ai_only$boot_stability, ai_only$a, use = "complete.obs"),
    cor(ai_only$bge_emb_stab, ai_only$a, use = "complete.obs")
  ),
  r_b_mean = c(
    cor(ai_only$net_loading, ai_only$b_mean, use = "complete.obs"),
    cor(ai_only$bge_emb_netload, ai_only$b_mean, use = "complete.obs"),
    cor(ai_only$minilm_emb_netload, ai_only$b_mean, use = "complete.obs"),
    cor(ai_only$boot_stability, ai_only$b_mean, use = "complete.obs"),
    cor(ai_only$bge_emb_stab, ai_only$b_mean, use = "complete.obs")
  ),
  r_b_span = c(
    cor(ai_only$net_loading, ai_only$b_span, use = "complete.obs"),
    cor(ai_only$bge_emb_netload, ai_only$b_span, use = "complete.obs"),
    cor(ai_only$minilm_emb_netload, ai_only$b_span, use = "complete.obs"),
    cor(ai_only$boot_stability, ai_only$b_span, use = "complete.obs"),
    cor(ai_only$bge_emb_stab, ai_only$b_span, use = "complete.obs")
  ),
  stringsAsFactors = FALSE
)
write.csv(corr_tbl, file.path(out_dir, "study1_network_vs_irt_correlations.csv"), row.names = FALSE)
cat("=== STUDY 1: NETWORK LOADINGS VS GRM PARAMETERS (K = 156) ===\n")
print(corr_tbl, digits = 3)
cat("\n=== STUDY 1: CONDITIONAL SE & POPULATION COVERAGE BY MODEL ===\n")
print(aggregate(cbind(se_m2, se_0, se_p2, pop_cov_rel80, pop_cov_rel70) ~ model, data = study1_trait_full, FUN = mean), digits = 3)
