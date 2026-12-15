suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

base_dir <- if (file.exists("R/irt_genie.R")) getwd() else dirname(getwd())
out_dir  <- file.path(base_dir, "results")
fig_dir  <- file.path(base_dir, "paper", "figures")
art_dir  <- Sys.getenv("IRTGENIE_ARTIFACT_DIR", "")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)
setwd(base_dir)

save_both <- function(plot_obj, name_stem, width, height) {
  pdf_p <- file.path(fig_dir, paste0(name_stem, ".pdf"))
  png_p <- file.path(fig_dir, paste0(name_stem, ".png"))
  ggsave(pdf_p, plot_obj, width = width, height = height)
  ggsave(png_p, plot_obj, width = width, height = height, dpi = 300)
  if (nzchar(art_dir) && dir.exists(art_dir)) file.copy(png_p, file.path(art_dir, paste0(name_stem, ".png")), overwrite = TRUE)
  cat("Saved:", name_stem, "\n")
}

# Okabe-Ito colorblind-safe palette
oi_models <- c(
  "IPIP-25"   = "#111111",
  "GPT-4o"    = "#D55E00",
  "Gemma-2"   = "#0072B2",
  "GPT-3.5"   = "#009E73",
  "Mixtral"   = "#CC79A7",
  "Llama-3"   = "#E69F00"
)

oi_traits <- c(
  "Agreeableness"     = "#D55E00",
  "Conscientiousness" = "#009E73",
  "Extraversion"      = "#0072B2",
  "Neuroticism"       = "#CC79A7",
  "Openness"          = "#E69F00"
)

# -------------------------------------------------------------------------
# Figure 1: Study 1 Empirical GRM Per-Item Information Across Big Five
# -------------------------------------------------------------------------
tif_df <- read.csv(file.path(out_dir, "irt_tif_curves.csv"), stringsAsFactors = FALSE)
tif_df$model[tif_df$model == "Human-BFI"] <- "IPIP-25"
tif_df$trait_label <- tools::toTitleCase(tif_df$trait)
tif_df$is_human <- ifelse(tif_df$model == "IPIP-25", "IPIP-25 Benchmark", "AI-GENIE LLM Scales")

p1 <- ggplot(tif_df, aes(x = theta, y = info_per_item, color = model, linetype = is_human, linewidth = is_human)) +
  geom_vline(xintercept = c(-1.5, 1.5), linetype = "dotted", color = "grey60") +
  geom_line() +
  facet_wrap(~ trait_label, nrow = 1) +
  scale_color_manual(values = oi_models) +
  scale_linetype_manual(values = c("IPIP-25 Benchmark" = "dashed", "AI-GENIE LLM Scales" = "solid")) +
  scale_linewidth_manual(values = c("IPIP-25 Benchmark" = 1.05, "AI-GENIE LLM Scales" = 0.80)) +
  labs(
    title = "Empirical GRM Per-Item Information Across Big Five Traits (N = 4,979 AI-GENIE vs. N = 2,794 IPIP-25)",
    subtitle = "AI-GENIE scales peak near the center on Extraversion and Neuroticism, with lower information in the tails",
    x = expression(paste("Latent Trait Continuum (", theta, ")")),
    y = expression(paste("Mean Information per Item  ", I(theta), " / K")),
    color = "Scale Source",
    linetype = "Benchmark Type",
    linewidth = "Benchmark Type"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "bottom",
    legend.box = "vertical",
    strip.background = element_rect(fill = "#f2f4f7"),
    strip.text = element_text(face = "bold", size = 10),
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 9.2, color = "grey25")
  )
save_both(p1, "fig1_tif_tail_blindness", width = 12.5, height = 4.8)

# -------------------------------------------------------------------------
# Figure 2: Structural-Parametric Paradox (Network Loading vs a, b_mean, b_span)
# -------------------------------------------------------------------------
items_df <- read.csv(file.path(out_dir, "study1_items_with_emb_netload.csv"), stringsAsFactors = FALSE)
ai_it <- subset(items_df, model != "Human-BFI")
ai_it$trait_label <- tools::toTitleCase(ai_it$trait)

r_a    <- round(cor(ai_it$net_loading, ai_it$a), 3)
r_b    <- round(cor(ai_it$net_loading, ai_it$b_mean), 3)
r_span <- round(cor(ai_it$net_loading, ai_it$b_span), 3)

p2_a <- ggplot(ai_it, aes(x = net_loading, y = a, color = trait_label)) +
  geom_point(alpha = 0.80, size = 2.0) +
  geom_smooth(method = "lm", se = TRUE, color = "#111111", linewidth = 0.85) +
  scale_color_manual(values = oi_traits) +
  labs(
    title = paste0("A. Discrimination a (r = +", sprintf("%.3f", r_a), ")"),
    x = "EGA Network Loading",
    y = "GRM Discrimination (a)",
    color = "Trait"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p2_b <- ggplot(ai_it, aes(x = net_loading, y = b_mean, color = trait_label)) +
  geom_point(alpha = 0.80, size = 2.0) +
  geom_smooth(method = "lm", se = TRUE, color = "#111111", linewidth = 0.85) +
  scale_color_manual(values = oi_traits) +
  labs(
    title = paste0("B. Mean Location b (r = +", sprintf("%.3f", r_b), ")"),
    x = "EGA Network Loading",
    y = expression(paste("Mean GRM Threshold (", bar(b), ")")),
    color = "Trait"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p2_c <- ggplot(ai_it, aes(x = net_loading, y = b_span, color = trait_label)) +
  geom_point(alpha = 0.80, size = 2.0) +
  geom_smooth(method = "lm", se = TRUE, color = "#111111", linewidth = 0.85) +
  scale_color_manual(values = oi_traits) +
  labs(
    title = paste0("C. Threshold Span (r = ", sprintf("%.3f", r_span), ")"),
    x = "EGA Network Loading",
    y = expression(paste("Threshold Span (", b[4] - b[1], ")")),
    color = "Trait"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p2 <- (p2_a + p2_b + p2_c) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Associations Between Empirical EGA Loadings and GRM Item Parameters (K = 156)",
    subtitle = "Empirical network loadings correlated strongly with discrimination (r = .816), weakly with location (r = .311), and negatively with span (r = -.589)",
    theme = theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.2, color = "grey25")
    )
  ) & guides(color = guide_legend(nrow = 1))
save_both(p2, "fig2_structural_parametric_paradox", width = 12.2, height = 4.2)

# -------------------------------------------------------------------------
# Figure 3: Study 2A 5-Fold Leave-One-LLM-Out Calibration Accuracy (Model M5)
# -------------------------------------------------------------------------
loso_df <- read.csv(file.path(out_dir, "study2_loso_item_predictions.csv"), stringsAsFactors = FALSE)
loso_df$trait_label <- tools::toTitleCase(loso_df$trait)

r_loso_a <- round(cor(loso_df$emp_a, loso_df$pred_M5_a), 3)
r_loso_b <- round(cor(loso_df$emp_b_mean, loso_df$pred_M5_b_mean), 3)
rho_loso_b <- round(cor(loso_df$emp_b_mean, loso_df$pred_M5_b_mean, method = "spearman"), 3)

p3_a <- ggplot(loso_df, aes(x = pred_M5_a, y = emp_a, color = trait_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
  geom_point(alpha = 0.85, size = 2.1) +
  geom_smooth(method = "lm", se = TRUE, color = "#111111", linewidth = 0.85) +
  scale_color_manual(values = oi_traits) +
  labs(
    title = paste0("A. Out-of-Sample Discrimination (r = ", sprintf("%.3f", r_loso_a), ")"),
    x = expression(paste("In-Silico Predicted ", hat(a)[j])),
    y = expression(paste("Empirical Human GRM ", a[j])),
    color = "Trait"
  ) +
  theme_bw(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 10.8))

p3_b <- ggplot(loso_df, aes(x = pred_M5_b_mean, y = emp_b_mean, color = trait_label)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "grey55") +
  geom_point(alpha = 0.85, size = 2.1) +
  geom_smooth(method = "lm", se = TRUE, color = "#111111", linewidth = 0.85) +
  scale_color_manual(values = oi_traits) +
  labs(
    title = bquote(paste("B. Out-of-Sample Mean Location (", italic(r) == .(sprintf("%.3f", r_loso_b)), ", ", rho[bar(b)] == .(sprintf("%.3f", rho_loso_b)), ")")),
    x = expression(paste("In-Silico Predicted Location ", hat(bar(b))[j])),
    y = expression(paste("Empirical Human GRM ", bar(b)[j])),
    color = "Trait"
  ) +
  theme_bw(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold", size = 10.8))

p3 <- (p3_a + p3_b) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Study 2A: Five-Fold Leave-One-LLM-Out Cross-Validation for Model M5 (K = 156)",
    subtitle = "Out-of-LLM predictions from text embeddings, lexical cues, and local LLM judges compared with empirical GRM estimates",
    theme = theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", size = 11.2),
      plot.subtitle = element_text(size = 9.2, color = "grey25")
    )
  ) & guides(color = guide_legend(nrow = 1))
save_both(p3, "fig3_loso_calibration_accuracy", width = 11.2, height = 4.3)

# -------------------------------------------------------------------------
# Figure 4: Study 2B Held-Out Prolific Short-Form Assembly (K_c = 3 & K_c = 4)
# -------------------------------------------------------------------------
asm_df <- read.csv(file.path(out_dir, "study2_shortform_assembly_detailed.csv"), stringsAsFactors = FALSE)
asm_df$method <- factor(asm_df$method, levels = c(
  "Random-Within-EGA",
  "Standard AI-GENIE",
  "IRT-GENIE Broadband",
  "IRT-GENIE Tail-Targeted",
  "Oracle MILP (Empirical)"
))
asm_df$k_label <- ifelse(asm_df$k_target == 3, "15-Item Short Form (K = 3 / trait)", "20-Item Short Form (K = 4 / trait)")

asm_sum <- aggregate(cbind(emp_info_min_m2p2, emp_n_wto_25) ~ method + k_label, data = asm_df, FUN = mean)
asm_se  <- aggregate(cbind(emp_info_min_m2p2, emp_n_wto_25) ~ method + k_label, data = asm_df, FUN = function(x) sd(x) / sqrt(length(x)))
asm_plot_df <- merge(asm_sum, asm_se, by = c("method", "k_label"), suffixes = c("", "_se"))

meth_cols <- c(
  "Random-Within-EGA"       = "#999999",
  "Standard AI-GENIE"       = "#E69F00",
  "IRT-GENIE Broadband"     = "#0072B2",
  "IRT-GENIE Tail-Targeted" = "#009E73",
  "Oracle MILP (Empirical)" = "#111111"
)

p4_a <- ggplot(asm_plot_df, aes(x = k_label, y = emp_info_min_m2p2, fill = method)) +
  geom_col(position = position_dodge(0.82), width = 0.74) +
  geom_errorbar(
    aes(ymin = emp_info_min_m2p2 - emp_info_min_m2p2_se, ymax = emp_info_min_m2p2 + emp_info_min_m2p2_se),
    position = position_dodge(0.82), width = 0.20, linewidth = 0.5
  ) +
  scale_fill_manual(values = meth_cols) +
  labs(
    title = "A. Maximin Empirical Information on [-2, +2]",
    x = NULL,
    y = expression(paste("Mean ", min[group("|", theta, "|") <= 2], " ", I[emp](theta))),
    fill = "Assembly Method"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p4_b <- ggplot(asm_plot_df, aes(x = k_label, y = emp_n_wto_25, fill = method)) +
  geom_col(position = position_dodge(0.82), width = 0.74) +
  geom_errorbar(
    aes(ymin = pmax(0, emp_n_wto_25 - emp_n_wto_25_se), ymax = emp_n_wto_25 + emp_n_wto_25_se),
    position = position_dodge(0.82), width = 0.20, linewidth = 0.5
  ) +
  scale_fill_manual(values = meth_cols) +
  labs(
    title = "B. Retained Human Redundancy Pairs (wTO >= 0.25)",
    x = NULL,
    y = "Mean Redundant Pairs / Subscale",
    fill = "Assembly Method"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p4 <- (p4_a + p4_b) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Study 2B: Held-Out Prolific Short-Form Assembly Evaluated on Empirical Human Responses",
    subtitle = "MILP selected fewer item pairs with high overlap in held-out responses",
    theme = theme(
      legend.position = "bottom",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.2, color = "grey25")
    )
  ) & guides(fill = guide_legend(nrow = 1))
save_both(p4, "fig4_empirical_shortform_gains", width = 11.6, height = 4.3)

# -------------------------------------------------------------------------
# Figure 5: Study 3 Monte Carlo Simulation (2 Pool Regimes x 4 Methods, R=100)
# -------------------------------------------------------------------------
mc_df <- read.csv(file.path(out_dir, "study3_mc_replications.csv"), stringsAsFactors = FALSE)
mc_df$regime <- factor(mc_df$regime, levels = c("Unstratified Skewed", "Continuum-Stratified"))
mc_df$method <- factor(mc_df$method, levels = c(
  "Standard AI-GENIE",
  "IRT-GENIE Broadband",
  "IRT-GENIE High-Cutoff",
  "Oracle IRT-GENIE"
))

mc_cols <- c(
  "Standard AI-GENIE"     = "#E69F00",
  "IRT-GENIE Broadband"   = "#0072B2",
  "IRT-GENIE High-Cutoff" = "#009E73",
  "Oracle IRT-GENIE"      = "#111111"
)

p5_a <- ggplot(mc_df, aes(x = regime, y = min_info_m2p2, fill = method)) +
  geom_boxplot(outlier.size = 0.9, outlier.alpha = 0.5, position = position_dodge(0.8)) +
  scale_fill_manual(values = mc_cols) +
  labs(
    title = "A. Broadband Maximin Information on [-2, +2]",
    x = "Candidate Pool Regime",
    y = expression(paste(min[group("|", theta, "|") <= 2], " ", I(theta))),
    fill = "Selection Method"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p5_b <- ggplot(mc_df, aes(x = regime, y = high_cut_info, fill = method)) +
  geom_boxplot(outlier.size = 0.9, outlier.alpha = 0.5, position = position_dodge(0.8)) +
  scale_fill_manual(values = mc_cols) +
  labs(
    title = "B. High-Cutoff Information [1.25, 2.50]",
    x = "Candidate Pool Regime",
    y = expression(paste("Mean ", I(theta), " on [1.25, 2.50]")),
    fill = "Selection Method"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

p5_c <- ggplot(mc_df, aes(x = regime, y = rmse_theta_high, fill = method)) +
  geom_boxplot(outlier.size = 0.9, outlier.alpha = 0.5, position = position_dodge(0.8)) +
  scale_fill_manual(values = mc_cols) +
  labs(
    title = expression(paste("C. Upper-Tail Scoring Error (RMSE ", theta >= 1.5, ")")),
    x = "Candidate Pool Regime",
    y = expression(paste("EAP ", RMSE(hat(theta)))),
    fill = "Selection Method"
  ) +
  theme_bw(base_size = 10) +
  theme(plot.title = element_text(face = "bold", size = 10.5))

# Panel D: 2x2 Shrinkage x Centering Factorial at Empirical Within-Trait Accuracy (r_b,w = 0.38, R = 50) with 95% MCSE bars
f2x2_df <- read.csv(file.path(out_dir, "study3_2x2_summary.csv"), stringsAsFactors = FALSE)
f2x2_bb <- subset(f2x2_df, method == "IRT-GENIE Broadband" & cell != "Baseline")
f2x2_base <- subset(f2x2_df, method == "Standard AI-GENIE")$min_info_mean
f2x2_bb$shrink_lbl <- ifelse(grepl("^25%", f2x2_bb$cell), "25% Shrinkage", "70% Shrinkage")
f2x2_bb$center_lbl <- ifelse(grepl("Factor Mean", f2x2_bb$cell), "Factor-Specific Mean", "Negative Grand Mean (-0.83)")
f2x2_bb$mcse_y <- f2x2_bb$min_info_sd / sqrt(f2x2_bb$R)
f2x2_bb$ci95_y <- qt(0.975, df = f2x2_bb$R - 1) * f2x2_bb$mcse_y

p5_d <- ggplot(f2x2_bb, aes(x = shrink_lbl, y = min_info_mean, color = center_lbl, group = center_lbl)) +
  geom_hline(yintercept = f2x2_base, linetype = "dashed", color = "#E69F00", linewidth = 0.9) +
  annotate("text", x = Inf, y = f2x2_base + 0.04, label = sprintf("Standard AI-GENIE (%.2f)", f2x2_base), hjust = 1.05, size = 3.0, color = "#B57800", fontface = "bold") +
  geom_line(linewidth = 0.95, position = position_dodge(0.18)) +
  geom_point(size = 2.6, position = position_dodge(0.18)) +
  geom_errorbar(
    aes(ymin = min_info_mean - ci95_y, ymax = min_info_mean + ci95_y),
    width = 0.12, linewidth = 0.7, position = position_dodge(0.18)
  ) +
  scale_color_manual(values = c(
    "Factor-Specific Mean"        = "#0072B2",
    "Negative Grand Mean (-0.83)" = "#D55E00"
  )) +
  labs(
    title = expression(paste("D. 2x2 Shrinkage x Centering Factorial (", r[bar(b) * ",within"], " = 0.38; 95% MC CI)")),
    x = "Ridge Shrinkage Level",
    y = expression(paste(min[group("|", theta, "|") <= 2], " ", I(theta))),
    color = "Centering Target"
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.0),
    legend.position = "bottom"
  )

att_df <- read.csv(file.path(out_dir, "study3_attenuation_sweep.csv"), stringsAsFactors = FALSE)
att_sub <- subset(att_df, method %in% c("Standard AI-GENIE", "IRT-GENIE Broadband", "Oracle IRT-GENIE"))
att_sub$method <- factor(att_sub$method, levels = c("Standard AI-GENIE", "IRT-GENIE Broadband", "Oracle IRT-GENIE"))

p5_e <- ggplot(att_sub, aes(x = gamma_att, y = min_info, color = method)) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.2) +
  scale_color_manual(values = mc_cols[c("Standard AI-GENIE", "IRT-GENIE Broadband", "Oracle IRT-GENIE")]) +
  scale_x_continuous(breaks = c(0.00, 0.04, 0.08, 0.12)) +
  labs(
    title = "E. Extremity Attenuation Sweep (Stratified Pool, R = 50)",
    x = expression(paste("Extremity Attenuation Coefficient (", gamma[att], ")")),
    y = expression(paste(min[group("|", theta, "|") <= 2], " ", I(theta))),
    color = NULL
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.0),
    legend.position = "bottom"
  )

p5_top <- (p5_a + p5_b + p5_c) + plot_layout(guides = "collect") &
  theme(legend.position = "bottom") & guides(fill = guide_legend(nrow = 1))
p5_bot <- (p5_d + p5_e)
p5 <- (p5_top / p5_bot) +
  plot_layout(heights = c(1.05, 1.0)) +
  plot_annotation(
    title = "Study 3: Monte Carlo Evaluation Across Pool Regimes, Shrinkage x Centering, and Extremity Attenuation",
    subtitle = "Top (R = 100): Pool regimes under primary calibration. Bottom (R = 50, stratified): 2x2 shrinkage x centering factorial (95% MC CIs) and attenuation sweep.",
    theme = theme(
      plot.title = element_text(face = "bold", size = 11.5),
      plot.subtitle = element_text(size = 9.0, color = "grey25")
    )
  )
save_both(p5, "fig5_monte_carlo_performance", width = 13.0, height = 7.8)

# -------------------------------------------------------------------------
# Figure 6: Study 4 Live Ollama Generation & Assembly (Big Five & AI Anxiety)
# -------------------------------------------------------------------------
s4_tif <- read.csv(file.path(out_dir, "study4_tif_curves.csv"), stringsAsFactors = FALSE)
s4_tif$domain_label <- ifelse(s4_tif$domain == "BigFive", "Big Five (5 Traits, K = 5/trait)", "AI Anxiety (4 Factors, K = 5/factor)")
s4_map <- c(
  "Standard AI-GENIE + Standard AI-GENIE"         = "Unstratified -> AI-GENIE",
  "Standard AI-GENIE + IRT-GENIE Broadband"       = "Unstratified -> IRT-GENIE Broadband",
  "Continuum-Stratified + Standard AI-GENIE"      = "Stratified -> AI-GENIE",
  "Continuum-Stratified + IRT-GENIE Broadband"    = "Stratified -> IRT-GENIE Broadband",
  "Continuum-Stratified + IRT-GENIE High-Cutoff"  = "Stratified -> IRT-GENIE High-Cutoff"
)
s4_tif$label_short <- factor(unname(s4_map[s4_tif$label]), levels = unname(s4_map))

s4_cols <- c(
  "Unstratified -> AI-GENIE"              = "#E69F00",
  "Unstratified -> IRT-GENIE Broadband"   = "#56B4E9",
  "Stratified -> AI-GENIE"                = "#CC79A7",
  "Stratified -> IRT-GENIE Broadband"     = "#0072B2",
  "Stratified -> IRT-GENIE High-Cutoff"   = "#009E73"
)

p6 <- ggplot(s4_tif, aes(x = theta, y = mean_subscale_info, color = label_short, linewidth = label_short)) +
  geom_vline(xintercept = c(-2.0, 2.0), linetype = "dotted", color = "grey60") +
  geom_line() +
  facet_wrap(~ domain_label, nrow = 1) +
  scale_color_manual(values = s4_cols) +
  scale_linewidth_manual(values = c(
    "Unstratified -> AI-GENIE"            = 0.85,
    "Unstratified -> IRT-GENIE Broadband" = 0.85,
    "Stratified -> AI-GENIE"              = 0.85,
    "Stratified -> IRT-GENIE Broadband"   = 1.25,
    "Stratified -> IRT-GENIE High-Cutoff" = 1.05
  )) +
  labs(
    title = "Study 4: Predicted Test Information for Llama 3.1 Candidate Pools (K = 5 / Subscale)",
    subtitle = "Model M4 predicted test information functions without new human responses (maximin: 2.05 to 3.43 Big Five; 2.07 to 3.05 AI Anxiety)",
    x = expression(paste("Latent Trait Continuum (", theta, ")")),
    y = expression(paste("Predicted Mean Subscale Info  ", hat(I)(theta))),
    color = "Prompt -> Assembly Pipeline",
    linewidth = "Prompt -> Assembly Pipeline"
  ) +
  theme_bw(base_size = 10.5) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    strip.background = element_rect(fill = "#f2f4f7"),
    strip.text = element_text(face = "bold", size = 10),
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 9.0, color = "grey25")
  ) +
  guides(color = guide_legend(nrow = 2), linewidth = guide_legend(nrow = 2))
save_both(p6, "fig6_study4_live_generation", width = 11.8, height = 4.9)
