# Study 2B Sensitivity Check: Strictly Nested Outer-Fold Tail-Targeted Criterion
# (Neuroticism targeting upper tail [+1.0, +2.5], matching 5/5 outer training folds)
suppressPackageStartupMessages({
  library(mirt)
  library(EGAnet)
  library(Rglpk)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
out_dir  <- file.path(base_dir, "results")
setwd(base_dir)
source(file.path(base_dir, "R", "irt_genie.R"))

# Reuse 04_study2_loso_and_assembly.R logic cleanly on the Neuroticism subscales by running
# a minimal wrapper that loads saved objects or runs the exact same M4 predictions
pred_df <- read.csv(file.path(out_dir, "study2_loso_item_predictions.csv"), stringsAsFactors = FALSE)
det_orig <- read.csv(file.path(out_dir, "study2_shortform_assembly_detailed.csv"), stringsAsFactors = FALSE)

# Re-run 04_study2_loso_and_assembly.R in a temporary env with neuroticism set to high_cutoff
txt <- readLines(file.path(base_dir, "scripts", "04_study2_loso_and_assembly.R"))
txt_mod <- sub(
  'tail_mode <- if \\(tr %in% c\\("extraversion", "neuroticism"\\)\\) "low_cutoff" else "high_cutoff"',
  'tail_mode <- if (tr == "extraversion") "low_cutoff" else "high_cutoff"',
  txt
)
# Also update evaluate_selection deficient tail for neuroticism to upper tail when scoring nested criterion
txt_mod <- sub(
  'def_idx <- if \\(trait_name %in% c\\("extraversion", "neuroticism"\\)\\) idx_low_tail else idx_hi_tail',
  'def_idx <- if (trait_name == "extraversion") idx_low_tail else idx_hi_tail',
  txt_mod
)
# Redirect output CSVs so we don't overwrite primary Study 2 CSVs
txt_mod <- gsub('study2_shortform_assembly_detailed.csv', 'study2_nested_tail_detailed.csv', txt_mod, fixed = TRUE)
txt_mod <- gsub('study2_shortform_assembly_summary.csv', 'study2_nested_tail_summary.csv', txt_mod, fixed = TRUE)
txt_mod <- gsub('study2_loso_cv_summary.csv', 'study2_tmp_cv.csv', txt_mod, fixed = TRUE)
txt_mod <- gsub('study2_loso_item_predictions.csv', 'study2_tmp_pred.csv', txt_mod, fixed = TRUE)
txt_mod <- gsub('study2_emp_b_156.csv', 'study2_tmp_b156.csv', txt_mod, fixed = TRUE)
txt_mod <- gsub('study2_feature_vif.csv', 'study2_tmp_vif.csv', txt_mod, fixed = TRUE)

tmp_r <- tempfile(fileext = ".R")
writeLines(txt_mod, tmp_r)
env <- new.env(parent = globalenv())
source(tmp_r, local = env)

# Clean temporary duplicate CSVs
for (f in c("study2_tmp_cv.csv", "study2_tmp_pred.csv", "study2_tmp_b156.csv", "study2_tmp_vif.csv")) {
  fp <- file.path(out_dir, f)
  if (file.exists(fp)) unlink(fp)
}

nested_sum <- read.csv(file.path(out_dir, "study2_nested_tail_summary.csv"), stringsAsFactors = FALSE)
cat("\n=== STUDY 2B STRICTLY NESTED TAIL-TARGETED (NEUROTICISM = UPPER TAIL) ===\n")
print(nested_sum[nested_sum$method %in% c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE Tail-Targeted", "Oracle MILP (Empirical)"), ])
