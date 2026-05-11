#!/usr/bin/env Rscript

source("manuscript-figures/figures/figure5/figure5C.R")

mock_functions <- data.frame(
  cluster = c("Inflammatory(C0)", "DAM(C1)", "Stressed(C2)"),
  Description = c("term_bp_keep", "term_mf_drop", "term_bp_low_deg_drop"),
  ONTOLOGY = c("BP", "MF", "BP"),
  n_degs = c(3, 5, 1),
  setSize = c(10, 10, 5),
  enrichmentScore = c(0.2, -0.3, 0.4),
  stringsAsFactors = FALSE
)

filtered <- prepare_figure5c_plot_data(
  all_functions = mock_functions,
  n_degs_norm_min = 10,
  n_degs_min = 2,
  ontology_keep = "BP"
)

stopifnot(is.data.frame(filtered))
stopifnot(nrow(filtered) == 1)
stopifnot(as.character(filtered$Description[1]) == "term_bp_keep")
stopifnot(as.character(filtered$subtype[1]) == "Inflammatory(C0)")
stopifnot(abs(filtered$n_degs_norm[1] - 30) < 1e-9)

cat("PASS: figure5C plot-prep filtering returned expected row.\n")
