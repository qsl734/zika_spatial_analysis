#!/usr/bin/env Rscript

source("manuscript-figures/R/helpers/microglia_subtype_deg_helpers.R")

run_microglia_subtype_deg_analysis <- function(
  data_path = "manuscript-figures/data/processed/manuscript_figure_imputed_data.rds",
  output_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_degs.csv"
) {
  run_deg_stage(
    data_path = data_path,
    output_csv = output_csv
  )
}

if (sys.nframe() == 0) {
  run_microglia_subtype_deg_analysis()1
}
