suppressPackageStartupMessages({
  library(readxl)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
emp_dir  <- file.path(base_dir, "data", "empirical")
out_dir  <- file.path(base_dir, "results")

# ==============================================================================
# 1. STUDY 1 DATA-REPAIR REPRODUCIBILITY AUDIT
# ==============================================================================
models_cfg <- list(
  list(name = "Gemma-2", folder = "gemma-2", raw = "gemma-2_RAW.xlsx"),
  list(name = "GPT-3.5", folder = "gpt-3.5", raw = "gpt-3.5_RAW.xlsx"),
  list(name = "GPT-4o",  folder = "gpt-4o",  raw = "gpt-4o_RAW.xlsx"),
  list(name = "Llama-3", folder = "llama-3", raw = "llama-3_RAW.xlsx"),
  list(name = "Mixtral", folder = "mixtral", raw = "mixtral_RAW.xlsx")
)

recode_case_sensitive <- function(x) {
  switch(
    as.character(x),
    "Strongly disagree" = 1,
    "Disagree" = 2,
    "Neither agree nor disagree" = 3,
    "Agree" = 4,
    "Strongly agree" = 5,
    NA_real_
  )
}

recode_repaired <- function(x) {
  switch(
    tolower(trimws(as.character(x))),
    "strongly disagree" = 1,
    "disagree" = 2,
    "neither agree nor disagree" = 3,
    "agree" = 4,
    "strongly agree" = 5,
    NA_real_
  )
}

screen_resp <- function(ord_mat) {
  sd_vec <- apply(ord_mat, 1, sd, na.rm = TRUE)
  zero_sd <- !is.na(sd_vec) & (sd_vec != 0)
  max_straight <- apply(ord_mat, 1, function(x) {
    max(
      sum(x == 1, na.rm = TRUE), sum(x == 2, na.rm = TRUE),
      sum(x == 3, na.rm = TRUE), sum(x == 4, na.rm = TRUE),
      sum(x == 5, na.rm = TRUE)
    ) / ncol(ord_mat)
  })
  list(keep = zero_sd & (max_straight < 0.95), zero_sd = zero_sd, max_straight = max_straight)
}

repair_rows <- list()
for (cfg in models_cfg) {
  raw_path <- file.path(emp_dir, cfg$folder, "data", cfg$raw)
  data <- as.data.frame(read_excel(raw_path))
  data <- data[-1, ]
  keep <- data$Finished == "True" &
    !is.na(data$Q11) &
    data$consent == "I consent to participate in this study"
  items <- data[keep, grepl("item", colnames(data))]

  ord_orig <- apply(items, 1:2, recode_case_sensitive)
  ord_rep  <- apply(items, 1:2, recode_repaired)

  sc_orig <- screen_resp(ord_orig)
  sc_rep  <- screen_resp(ord_rep)

  n_orig <- sum(sc_orig$keep)
  n_rep  <- sum(sc_rep$keep)
  gained_idx <- which(sc_rep$keep & !sc_orig$keep)
  lost_idx   <- which(!sc_rep$keep & sc_orig$keep)

  # Recovered category-1 responses in the final repaired analytic sample
  rec_cat1_final <- sum(is.na(ord_orig[sc_rep$keep, ]) & (ord_rep[sc_rep$keep, ] == 1), na.rm = TRUE)
  # Also count in all consented-finished respondents
  rec_cat1_all   <- sum(is.na(ord_orig) & (ord_rep == 1), na.rm = TRUE)

  # Why gained respondents failed original screen
  gained_fail_sd <- sum(!sc_orig$zero_sd[gained_idx])
  gained_fail_ms <- sum(sc_orig$zero_sd[gained_idx] & sc_orig$max_straight[gained_idx] >= 0.95)

  repair_rows[[length(repair_rows) + 1]] <- data.frame(
    model = cfg$name,
    k_items = ncol(items),
    n_consented_finished = nrow(items),
    n_orig_script = n_orig,
    n_repaired = n_rep,
    delta_n = n_rep - n_orig,
    n_gained = length(gained_idx),
    n_lost = length(lost_idx),
    gained_fail_zero_sd = gained_fail_sd,
    gained_fail_modal95 = gained_fail_ms,
    recovered_cat1_final = rec_cat1_final,
    recovered_cat1_all = rec_cat1_all,
    stringsAsFactors = FALSE
  )
}

repair_df <- do.call(rbind, repair_rows)
tot_row <- data.frame(
  model = "Total",
  k_items = sum(repair_df$k_items),
  n_consented_finished = sum(repair_df$n_consented_finished),
  n_orig_script = sum(repair_df$n_orig_script),
  n_repaired = sum(repair_df$n_repaired),
  delta_n = sum(repair_df$delta_n),
  n_gained = sum(repair_df$n_gained),
  n_lost = sum(repair_df$n_lost),
  gained_fail_zero_sd = sum(repair_df$gained_fail_zero_sd),
  gained_fail_modal95 = sum(repair_df$gained_fail_modal95),
  recovered_cat1_final = sum(repair_df$recovered_cat1_final),
  recovered_cat1_all = sum(repair_df$recovered_cat1_all),
  stringsAsFactors = FALSE
)
repair_df <- rbind(repair_df, tot_row)
write.csv(repair_df, file.path(out_dir, "study1_data_repair_audit.csv"), row.names = FALSE)
cat("=== STUDY 1 DATA REPAIR AUDIT ===\n")
print(repair_df)

# ==============================================================================
# 2. STUDY 2A WITHIN-SUBSCALE SPEARMAN RHO & PAIRWISE ORDERING ACCURACY
# ==============================================================================
pred_df <- read.csv(file.path(out_dir, "study2_loso_item_predictions.csv"), stringsAsFactors = FALSE)
pred_df$subscale <- paste(pred_df$model, pred_df$trait, sep = "::")

calc_within_subscale <- function(df, pred_col, emp_col = "emp_b_mean") {
  subs <- unique(df$subscale)
  rhos <- numeric(length(subs))
  pair_acc_sub <- numeric(length(subs))
  tot_conc <- 0
  tot_pairs <- 0
  for (i in seq_along(subs)) {
    sub <- df[df$subscale == subs[i], ]
    x <- sub[[pred_col]]
    y <- sub[[emp_col]]
    rhos[i] <- suppressWarnings(cor(x, y, method = "spearman"))
    n <- nrow(sub)
    conc <- 0
    np <- 0
    for (a in 1:(n - 1)) {
      for (b in (a + 1):n) {
        if (y[a] != y[b]) {
          np <- np + 1
          if ((x[a] - x[b]) * (y[a] - y[b]) > 0) conc <- conc + 1
          else if (x[a] == x[b]) conc <- conc + 0.5
        }
      }
    }
    pair_acc_sub[i] <- if (np > 0) conc / np else NA_real_
    tot_conc <- tot_conc + conc
    tot_pairs <- tot_pairs + np
  }
  data.frame(
    predictor = pred_col,
    target = emp_col,
    mean_subscale_rho = mean(rhos, na.rm = TRUE),
    sd_subscale_rho = sd(rhos, na.rm = TRUE),
    median_subscale_rho = median(rhos, na.rm = TRUE),
    mean_subscale_pair_acc = mean(pair_acc_sub, na.rm = TRUE),
    pooled_pair_acc = tot_conc / tot_pairs,
    total_pairs = tot_pairs,
    stringsAsFactors = FALSE
  )
}

ws_df <- rbind(
  calc_within_subscale(pred_df, "bge_emb_netload", "emp_b_mean"),
  calc_within_subscale(pred_df, "pred_M4_b_mean", "emp_b_mean"),
  calc_within_subscale(pred_df, "pred_M5_b_mean", "emp_b_mean"),
  calc_within_subscale(pred_df, "pred_M4VM_b_mean", "emp_b_mean"),
  calc_within_subscale(pred_df, "bge_emb_netload", "emp_a"),
  calc_within_subscale(pred_df, "pred_M4_a", "emp_a"),
  calc_within_subscale(pred_df, "pred_M5_a", "emp_a")
)
write.csv(ws_df, file.path(out_dir, "study2_within_subscale_metrics.csv"), row.names = FALSE)
cat("\n=== STUDY 2A WITHIN-SUBSCALE METRICS (25 SUBSCALES) ===\n")
print(ws_df)

# ==============================================================================
# 3. STUDY 2B PAIRED DIFFERENCES & 95% CIs VS STANDARD AI-GENIE
# ==============================================================================
det <- read.csv(file.path(out_dir, "study2_shortform_assembly_detailed.csv"), stringsAsFactors = FALSE)
det$subscale <- paste(det$model, det$trait, sep = "::")

paired_rows <- list()
metrics <- c("emp_info_min_m2p2", "emp_info_def_tail", "emp_info_pop_int", "emp_max_wto", "emp_n_wto_25")
methods_cmp <- setdiff(unique(det$method), "Standard AI-GENIE")

for (k_val in sort(unique(det$k_target))) {
  sub_k <- det[det$k_target == k_val, ]
  base_k <- sub_k[sub_k$method == "Standard AI-GENIE", ]
  for (m in methods_cmp) {
    m_k <- sub_k[sub_k$method == m, ]
    merged <- merge(m_k, base_k, by = "subscale", suffixes = c("_m", "_base"))
    for (met in metrics) {
      d <- merged[[paste0(met, "_m")]] - merged[[paste0(met, "_base")]]
      n <- length(d)
      md <- mean(d)
      se <- sd(d) / sqrt(n)
      tcrit <- qt(0.975, df = n - 1)
      ci_lo <- md - tcrit * se
      ci_hi <- md + tcrit * se
      pval <- if (sd(d) > 0) t.test(d)$p.value else 1.0
      paired_rows[[length(paired_rows) + 1]] <- data.frame(
        k_target = k_val,
        n_subscales = n,
        method = m,
        metric = met,
        mean_diff = md,
        se_diff = se,
        ci95_lo = ci_lo,
        ci95_hi = ci_hi,
        p_value = pval,
        n_pos = sum(d > 1e-9),
        n_tie = sum(abs(d) <= 1e-9),
        n_neg = sum(d < -1e-9),
        stringsAsFactors = FALSE
      )
    }
  }
}
paired_df <- do.call(rbind, paired_rows)
write.csv(paired_df, file.path(out_dir, "study2_paired_diffs_ci.csv"), row.names = FALSE)
cat("\n=== STUDY 2B PAIRED DIFFERENCES VS STANDARD AI-GENIE ===\n")
print(paired_df[paired_df$metric %in% c("emp_info_min_m2p2", "emp_info_def_tail", "emp_n_wto_25"), ])
