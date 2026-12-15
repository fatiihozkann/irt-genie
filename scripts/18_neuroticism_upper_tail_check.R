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

env <- new.env(parent = globalenv())
env$low_tail_traits <- "extraversion"
env$study2_assembly_prefix <- "study2_nested_tail"
source(file.path(base_dir, "scripts", "04_study2_loso_and_assembly.R"), local = env)

# Assertions verifying that Neuroticism used upper-tail targeting and evaluation
stopifnot(identical(env$low_tail_traits, "extraversion"))
nested_det <- read.csv(file.path(out_dir, "study2_nested_tail_detailed.csv"), stringsAsFactors = FALSE)
orig_det   <- read.csv(file.path(out_dir, "study2_shortform_assembly_detailed.csv"), stringsAsFactors = FALSE)
neuro_nested <- subset(nested_det, trait == "neuroticism" & method == "IRT-GENIE Tail-Targeted")
neuro_orig   <- subset(orig_det,   trait == "neuroticism" & method == "IRT-GENIE Tail-Targeted")
stopifnot(nrow(neuro_nested) > 0L, any(abs(neuro_nested$emp_info_def_tail - neuro_orig$emp_info_def_tail) > 1e-6))

nested_sum <- read.csv(file.path(out_dir, "study2_nested_tail_summary.csv"), stringsAsFactors = FALSE)
cat("\n=== STUDY 2B STRICTLY NESTED TAIL-TARGETED (NEUROTICISM = UPPER TAIL) ===\n")
print(nested_sum[nested_sum$method %in% c("Standard AI-GENIE", "IRT-GENIE Broadband", "IRT-GENIE Tail-Targeted", "Oracle MILP (Empirical)"), ])
