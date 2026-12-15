suppressPackageStartupMessages({
  library(readxl)
  library(mirt)
  library(psych)
  library(EGAnet)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
emp_dir  <- file.path(base_dir, "data", "empirical")
out_dir  <- file.path(base_dir, "results")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

models_cfg <- list(
  list(name = "Gemma-2", folder = "gemma-2", raw = "gemma-2_RAW.xlsx", csv = "gemma-2_big-five.csv", rdata = "boot_gemma.RData"),
  list(name = "GPT-3.5", folder = "gpt-3.5", raw = "gpt-3.5_RAW.xlsx", csv = "gpt-35_big-five.csv",  rdata = "boot_gpt35.RData"),
  list(name = "GPT-4o",  folder = "gpt-4o",  raw = "gpt-4o_RAW.xlsx",  csv = "gpt-4o_big-five.csv",  rdata = "boot_gpt4o.RData"),
  list(name = "Llama-3", folder = "llama-3", raw = "llama-3_RAW.xlsx", csv = "llama-3_big-five.csv", rdata = "boot_llama.RData"),
  list(name = "Mixtral", folder = "mixtral", raw = "mixtral_RAW.xlsx", csv = "mixtral_big-five.csv", rdata = "boot_mixtral.RData")
)

clean_prolific <- function(raw_path) {
  data <- as.data.frame(read_excel(raw_path))
  labels <- sub(".*- ", "", as.character(data[1, grepl("item", colnames(data))]))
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
  final <- as.data.frame(ordinal[keep2, ])
  attr(final, "labels") <- labels
  final
}

theta_grid <- seq(-3, 3, by = 0.1)
all_item_rows <- list()
all_trait_rows <- list()
tif_rows <- list()

fit_trait_grm <- function(mat, model_name, trait_name, item_texts,
                          net_load_vec = NULL, stab_vec = NULL,
                          net_load_osf_vec = NULL, stab_osf_vec = NULL,
                          max_cat = 5) {
  mod <- mirt(mat, 1, itemtype = "graded", verbose = FALSE, technical = list(NCYCLES = 2000))
  cf <- coef(mod, IRTpars = TRUE, simplify = TRUE)$items
  a_vec <- cf[, "a"]
  b_cols <- grep("^b", colnames(cf), value = TRUE)
  b_mat <- cf[, b_cols, drop = FALSE]

  # Information across theta_grid
  tinfo <- as.numeric(testinfo(mod, matrix(theta_grid, ncol = 1)))
  k_items <- ncol(mat)
  avg_info <- tinfo / k_items
  mrel <- marginal_rxx(mod)

  # Region averages of per-item information
  low_idx  <- theta_grid <= -1.5
  mid_idx  <- theta_grid >= -1.0 & theta_grid <= 1.0
  high_idx <- theta_grid >= 1.5

  all_trait_rows[[length(all_trait_rows) + 1]] <<- data.frame(
    model = model_name,
    trait = trait_name,
    n_resp = nrow(mat),
    k_items = k_items,
    mean_a = mean(a_vec, na.rm = TRUE),
    sd_a = sd(a_vec, na.rm = TRUE),
    mean_b_center = mean(rowMeans(b_mat, na.rm = TRUE), na.rm = TRUE),
    min_b1 = min(b_mat[, 1], na.rm = TRUE),
    max_bK = max(b_mat[, ncol(b_mat)], na.rm = TRUE),
    mean_b_max = mean(b_mat[, ncol(b_mat)], na.rm = TRUE),
    marginal_rxx = mrel,
    info_per_item_low = mean(avg_info[low_idx]),
    info_per_item_mid = mean(avg_info[mid_idx]),
    info_per_item_high = mean(avg_info[high_idx]),
    high_to_mid_info_ratio = mean(avg_info[high_idx]) / mean(avg_info[mid_idx]),
    stringsAsFactors = FALSE
  )

  tif_rows[[length(tif_rows) + 1]] <<- data.frame(
    model = model_name,
    trait = trait_name,
    theta = theta_grid,
    total_info = tinfo,
    info_per_item = avg_info,
    stringsAsFactors = FALSE
  )

  for (j in seq_len(k_items)) {
    x <- mat[, j]
    bj <- as.numeric(b_mat[j, ])
    all_item_rows[[length(all_item_rows) + 1]] <<- data.frame(
      model = model_name,
      trait = trait_name,
      item_id = colnames(mat)[j],
      item_text = item_texts[j],
      mean_score = mean(x, na.rm = TRUE),
      sd_score = sd(x, na.rm = TRUE),
      skew_score = psych::skew(x, na.rm = TRUE),
      pct_ceiling = mean(x == max_cat, na.rm = TRUE) * 100,
      pct_floor = mean(x == 1, na.rm = TRUE) * 100,
      a = a_vec[j],
      b_min = min(bj, na.rm = TRUE),
      b_mean = mean(bj, na.rm = TRUE),
      b_max = max(bj, na.rm = TRUE),
      b_span = max(bj, na.rm = TRUE) - min(bj, na.rm = TRUE),
      net_loading = if (!is.null(net_load_vec)) net_load_vec[j] else NA_real_,
      boot_stability = if (!is.null(stab_vec)) stab_vec[j] else NA_real_,
      net_loading_osf = if (!is.null(net_load_osf_vec)) net_load_osf_vec[j] else NA_real_,
      boot_stability_osf = if (!is.null(stab_osf_vec)) stab_osf_vec[j] else NA_real_,
      stringsAsFactors = FALSE
    )
  }
}

for (cfg in models_cfg) {
  cat("Processing:", cfg$name, "...\n")
  raw_path <- file.path(emp_dir, cfg$folder, "data", cfg$raw)
  csv_path <- file.path(emp_dir, cfg$folder, cfg$csv)
  rdata_path <- file.path(emp_dir, cfg$folder, cfg$rdata)

  df_clean <- clean_prolific(raw_path)
  survey <- read.csv(csv_path, stringsAsFactors = FALSE)
  cat("  Cleaned N =", nrow(df_clean), "| Items =", ncol(df_clean), "\n")

  # 1. Preserve original OSF bootEGA network loadings & item stabilities
  env <- new.env()
  load(rdata_path, envir = env)
  boot_obj_osf <- env[[ls(env)[1]]]
  nl_osf_obj <- tryCatch(net.loads(boot_obj_osf$EGA)$std, error = function(e) NULL)
  dom_nl_osf <- rep(NA_real_, ncol(df_clean))
  if (!is.null(nl_osf_obj)) {
    nl_osf_mat <- as.matrix(nl_osf_obj)
    nl_osf_mat <- nl_osf_mat[colnames(df_clean), , drop = FALSE]
    dom_nl_osf <- apply(abs(nl_osf_mat), 1, max, na.rm = TRUE)
  }
  stab_osf_vec <- tryCatch({
    st <- boot_obj_osf$stability$item.stability$item.stability$empirical.dimensions
    as.numeric(st[colnames(df_clean)])
  }, error = function(e) rep(NA_real_, ncol(df_clean)))

  # 2. Recompute empirical EGA and 500-bootstrap bootEGA on the repaired N = 4,979 sample
  alg_m <- if (cfg$name == "GPT-3.5") "louvain" else "walktrap"
  set.seed(42L)
  boot_rep <- EGAnet::bootEGA(
    data = df_clean,
    algorithm = alg_m,
    iter = 500,
    type = "resampling",
    ncores = 1,
    plot.typicalStructure = FALSE,
    verbose = FALSE,
    seed = 42
  )
  nl_rep_mat <- as.matrix(EGAnet::net.loads(boot_rep$EGA)$std)
  nl_rep_mat <- nl_rep_mat[colnames(df_clean), , drop = FALSE]
  dom_nl <- apply(abs(nl_rep_mat), 1, max, na.rm = TRUE)
  st_rep_raw <- boot_rep$stability$item.stability$item.stability$empirical.dimensions
  stab_vec <- as.numeric(st_rep_raw[colnames(df_clean)])
  stopifnot(length(stab_vec) == ncol(df_clean), all(is.finite(stab_vec)))

  for (tr in c("agreeableness", "conscientiousness", "extraversion", "neuroticism", "openness")) {
    idx <- which(tolower(survey$characteristic) == tr)
    sub_mat <- df_clean[, idx, drop = FALSE]
    fit_trait_grm(
      mat = sub_mat,
      model_name = cfg$name,
      trait_name = tr,
      item_texts = survey$item_content[idx],
      net_load_vec = dom_nl[idx],
      stab_vec = stab_vec[idx],
      net_load_osf_vec = dom_nl_osf[idx],
      stab_osf_vec = stab_osf_vec[idx],
      max_cat = 5
    )
  }
}

# Human Benchmark: psych::bfi (25 items, 5 per Big Five trait, 1-6 scale, reverse-keyed items recoded)
cat("Processing: Human BFI (psych::bfi) ...\n")
data("bfi", package = "psych")
data("bfi.dictionary", package = "psych")
bfi_items <- bfi[, 1:25]
# Recode reverse-keyed items using bfi.dictionary$Keying
for (col in colnames(bfi_items)) {
  key_dir <- bfi.dictionary[col, "Keying"]
  if (!is.na(key_dir) && key_dir == -1) {
    bfi_items[[col]] <- 7 - bfi_items[[col]]
  }
}
# Keep rows with non-all-missing
bfi_items <- bfi_items[rowSums(!is.na(bfi_items)) >= 20, ]
bfi_map <- list(
  agreeableness     = paste0("A", 1:5),
  conscientiousness = paste0("C", 1:5),
  extraversion      = paste0("E", 1:5),
  neuroticism       = paste0("N", 1:5),
  openness          = paste0("O", 1:5)
)
for (tr in names(bfi_map)) {
  cols <- bfi_map[[tr]]
  fit_trait_grm(
    mat = bfi_items[, cols, drop = FALSE],
    model_name = "Human-BFI",
    trait_name = tr,
    item_texts = as.character(bfi.dictionary[cols, "Item"]),
    net_load_vec = NULL,
    stab_vec = NULL,
    max_cat = 6
  )
}

items_df  <- do.call(rbind, all_item_rows)
traits_df <- do.call(rbind, all_trait_rows)
tif_df    <- do.call(rbind, tif_rows)

write.csv(items_df,  file.path(out_dir, "irt_item_parameters.csv"), row.names = FALSE)
write.csv(traits_df, file.path(out_dir, "irt_trait_summary.csv"),   row.names = FALSE)
write.csv(tif_df,    file.path(out_dir, "irt_tif_curves.csv"),      row.names = FALSE)

ai_only_chk <- subset(items_df, model != "Human-BFI")
osf_vs_rep <- data.frame(
  cor_netload_osf_vs_repaired = cor(ai_only_chk$net_loading_osf, ai_only_chk$net_loading, use = "complete.obs"),
  max_abs_diff_netload = max(abs(ai_only_chk$net_loading_osf - ai_only_chk$net_loading), na.rm = TRUE),
  cor_stab_osf_vs_repaired = cor(ai_only_chk$boot_stability_osf, ai_only_chk$boot_stability, use = "complete.obs"),
  max_abs_diff_stab = max(abs(ai_only_chk$boot_stability_osf - ai_only_chk$boot_stability), na.rm = TRUE),
  mean_netload_osf = mean(ai_only_chk$net_loading_osf, na.rm = TRUE),
  mean_netload_rep = mean(ai_only_chk$net_loading, na.rm = TRUE)
)
write.csv(osf_vs_rep, file.path(out_dir, "study1_repaired_vs_osf_ega_check.csv"), row.names = FALSE)

cat("\n=== GRAND SUMMARY BY MODEL (ACROSS BIG FIVE) ===\n")
agg <- aggregate(
  cbind(mean_a, mean_b_center, mean_b_max, marginal_rxx, info_per_item_low, info_per_item_mid, info_per_item_high, high_to_mid_info_ratio) ~ model,
  data = traits_df,
  FUN = mean
)
print(agg, digits = 3)

ai_only <- subset(items_df, model != "Human-BFI")
cat("\n=== AI ITEMS: CORRELATION OF EGA NETWORK LOADING WITH GRM PARAMETERS (K = 156) ===\n")
cat("Cor(net_loading, GRM a)      =", round(cor(ai_only$net_loading, ai_only$a, use = "complete.obs"), 3), "\n")
cat("Cor(net_loading, GRM b_mean) =", round(cor(ai_only$net_loading, ai_only$b_mean, use = "complete.obs"), 3), "\n")
cat("Cor(net_loading, GRM b_max)  =", round(cor(ai_only$net_loading, ai_only$b_max, use = "complete.obs"), 3), "\n")
cat("Cor(boot_stab,   GRM a)      =", round(cor(ai_only$boot_stability, ai_only$a, use = "complete.obs"), 3), "\n")
cat("Cor(boot_stab,   GRM b_mean) =", round(cor(ai_only$boot_stability, ai_only$b_mean, use = "complete.obs"), 3), "\n")
cat("Mean % Ceiling (Strongly Agree) in AI items vs Human BFI:\n")
print(aggregate(cbind(pct_ceiling, skew_score, b_mean, b_max, a) ~ (model == "Human-BFI"), data = items_df, FUN = mean), digits = 3)
