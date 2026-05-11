#!/usr/bin/env Rscript

source("manuscript-figures/figures/figure4/figure4D.R")

set.seed(123)

synthetic_df <- data.frame(
  condition = rep(c("as4d", "as6d", "af4d", "af6d"), each = 80),
  infection_microglia = rep(c("Low-High", "High-High", "Low-Low", "High-Low"), times = 80),
  overall_infection_density = runif(320, min = 10, max = 140),
  norm_Inflammatory = runif(320, min = 0, max = 220),
  norm_DAM = runif(320, min = 0, max = 220),
  stringsAsFactors = FALSE
)

prepared <- prepare_figure4d_data(synthetic_df)
stopifnot(is.data.frame(prepared))
stopifnot(all(colnames(prepared) == c("infection_density", "microglia_density", "subtype")))
stopifnot(setequal(as.character(unique(prepared$subtype)), c("DAM", "Inflammatory")))
stopifnot(all(is.finite(prepared$infection_density)))
stopifnot(all(is.finite(prepared$microglia_density)))

stats <- compute_figure4d_model_stats(prepared)
stopifnot(is.data.frame(stats))
stopifnot(all(c("subtype", "coef", "se", "p_value") %in% colnames(stats)))
stopifnot(nrow(stats) == 2)
stopifnot(all(stats$subtype %in% c("Inflammatory", "DAM")))
stopifnot(all(is.finite(stats$coef)))
stopifnot(all(is.finite(stats$se)))
stopifnot(all(stats$p_value >= 0 & stats$p_value <= 1))

plot_obj <- build_figure4d_plot(prepared, stats)
stopifnot(inherits(plot_obj, "ggplot"))

cat("PASS: Figure 4D helpers returned expected structure and values.\n")
