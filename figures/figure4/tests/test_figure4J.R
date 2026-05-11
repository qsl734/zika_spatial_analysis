#!/usr/bin/env Rscript

source('manuscript-figures/figures/figure4/figure4J.R')

set.seed(123)

synthetic_df <- data.frame(
  condition = rep(c('as4d', 'as6d', 'af4d', 'af6d'), each = 320),
  structure_id_v1 = rep(c('4532', '6232', '10092', '5002', '5001', '10091', '6231', '4531'), times = 160),
  norm_Inflammatory = runif(1280, min = 0, max = 5),
  norm_Inflammatory_1 = runif(1280, min = 0, max = 3),
  norm_Stressed = runif(1280, min = 0, max = 2),
  norm_Homeostatic = runif(1280, min = 0, max = 4),
  norm_DAM = runif(1280, min = 0, max = 6),
  stringsAsFactors = FALSE
)

res <- compute_figure4j_stats(
  data_frame = synthetic_df,
  n_boot = 50,
  sample_size = 60,
  min_rows = 80,
  seed = 42
)

stopifnot(is.data.frame(res$data_log2fc))
stopifnot(is.data.frame(res$data_pval))
stopifnot(all(dim(res$data_log2fc) == c(5, 4)))
stopifnot(all(dim(res$data_pval) == c(5, 4)))
stopifnot(all(rownames(res$data_log2fc) == c('Inflammatory', 'Inflammatory_1', 'Stressed', 'Homeostatic', 'DAM')))
stopifnot(all(colnames(res$data_log2fc) == c('as4d', 'as6d', 'af4d', 'af6d')))
stopifnot(all(is.finite(as.matrix(res$data_log2fc))))
stopifnot(identical(p_to_stars(0.0005), "***"))
stopifnot(identical(p_to_stars(0.005), "**"))
stopifnot(identical(p_to_stars(0.03), "*"))
stopifnot(identical(p_to_stars(0.2), "ns"))

plot_obj <- build_figure4j_plot(res$data_log2fc, res$data_pval)
plot_captions <- vapply(plot_obj$plots, function(p) p$labels$caption, character(1))
stopifnot(all(grepl("\\*\\*\\* < 0\\.001", plot_captions)))

cat('PASS: Figure 4J compute helper returned expected structure and finite values.\n')
