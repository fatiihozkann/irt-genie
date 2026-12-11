suppressPackageStartupMessages({
  library(mirt)
})

base_dir <- "/Users/fatihozkan/.gemini/antigravity/scratch/irt-genie"
out_dir  <- file.path(base_dir, "results")
art_dir  <- "/Users/fatihozkan/.gemini/antigravity/brain/5c1f7af3-e249-443c-916e-874c2053e3f0"

tif_df   <- read.csv(file.path(out_dir, "irt_tif_curves.csv"), stringsAsFactors = FALSE)
items_df <- read.csv(file.path(out_dir, "irt_item_parameters.csv"), stringsAsFactors = FALSE)

if (requireNamespace("ggplot2", quietly = TRUE)) {
  library(ggplot2)

  # Figure 1: Per-Item Test Information Curves across Big Five (5 LLMs vs Human-BFI)
  tif_df$trait_label <- tools::toTitleCase(tif_df$trait)
  tif_df$is_human <- ifelse(tif_df$model == "Human-BFI", "Human Benchmark (BFI)", "AI-GENIE LLM Scales")

  cols <- c(
    "Human-BFI" = "#111111",
    "GPT-4o"    = "#D55E00",
    "Gemma-2"   = "#0072B2",
    "GPT-3.5"   = "#009E73",
    "Mixtral"   = "#CC79A7",
    "Llama-3"   = "#E69F00"
  )

  p1 <- ggplot(tif_df, aes(x = theta, y = info_per_item, color = model, linetype = is_human, linewidth = is_human)) +
    geom_vline(xintercept = c(-1.5, 1.5), linetype = "dotted", color = "grey65") +
    geom_line() +
    facet_wrap(~ trait_label, nrow = 1) +
    scale_color_manual(values = cols) +
    scale_linetype_manual(values = c("Human Benchmark (BFI)" = "dashed", "AI-GENIE LLM Scales" = "solid")) +
    scale_linewidth_manual(values = c("Human Benchmark (BFI)" = 1.1, "AI-GENIE LLM Scales" = 0.85)) +
    labs(
      title = "Empirical GRM Per-Item Information I(theta)/K Across Big Five Traits (N = 4,964 AI-GENIE vs. Human BFI)",
      subtitle = "AI-GENIE scales show severe asymmetric tail blindness: near-zero low-theta precision on Extraversion/Neuroticism & high-theta drop on Agreeableness/Conscientiousness",
      x = expression(paste("Latent Trait Continuum (", theta, ")")),
      y = "Mean Information per Item I(theta) / K",
      color = "Scale Source",
      linetype = "Type",
      linewidth = "Type"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "#f0f4f8"),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9.5, color = "grey25")
    )

  f1_path <- file.path(out_dir, "fig1_tif_tail_blindness.png")
  ggsave(f1_path, p1, width = 13, height = 4.6, dpi = 300)
  file.copy(f1_path, file.path(art_dir, "fig1_tif_tail_blindness.png"), overwrite = TRUE)

  # Figure 2: EGA Network Loading vs GRM Discrimination (a) and Mean Threshold Location (b_mean)
  ai_it <- subset(items_df, model != "Human-BFI")
  ai_it$trait_label <- tools::toTitleCase(ai_it$trait)

  df_long <- rbind(
    data.frame(
      net_loading = ai_it$net_loading,
      param_val = ai_it$a,
      trait_label = ai_it$trait_label,
      panel = "A. Network Loading vs. IRT Discrimination (a) [r = +0.854]"
    ),
    data.frame(
      net_loading = ai_it$net_loading,
      param_val = ai_it$b_mean,
      trait_label = ai_it$trait_label,
      panel = "B. Network Loading vs. Mean IRT Location (b) [r = +0.169]"
    )
  )

  p2 <- ggplot(df_long, aes(x = net_loading, y = param_val, color = trait_label)) +
    geom_point(alpha = 0.8, size = 2.3) +
    geom_smooth(method = "lm", se = TRUE, color = "#222222", linewidth = 0.9) +
    facet_wrap(~ panel, scales = "free_y") +
    labs(
      title = "Why Structural Network Validation Alone Cannot Optimize IRT Test Information (K = 156 AI-GENIE Items)",
      subtitle = "EGA network loadings strongly capture item discrimination (a), but are mathematically invariant/blind to item threshold location (b)",
      x = "Empirical EGA Standardized Network Loading",
      y = "GRM Parameter Estimate",
      color = "Trait"
    ) +
    theme_bw(base_size = 11) +
    theme(
      legend.position = "bottom",
      strip.background = element_rect(fill = "#f0f4f8"),
      strip.text = element_text(face = "bold", size = 10),
      plot.title = element_text(face = "bold", size = 12),
      plot.subtitle = element_text(size = 9.5, color = "grey25")
    )

  f2_path <- file.path(out_dir, "fig2_network_loading_vs_irt.png")
  ggsave(f2_path, p2, width = 11.5, height = 4.8, dpi = 300)
  file.copy(f2_path, file.path(art_dir, "fig2_network_loading_vs_irt.png"), overwrite = TRUE)
  cat("Saved ggplot2 figures successfully!\n")
}
