#!/usr/bin/env Rscript

source("manuscript-figures/R/helpers/microglia_subtype_enrichment_helpers.R")

run_microglia_subtype_functional_enrichment <- function(
  deg_input_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_degs.csv",
  output_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_enrichment.csv"
) {
  run_enrichment_stage(
    all_deg_genes = NULL,
    deg_input_path = deg_input_csv,
    output_csv = output_csv
  )
}

if (sys.nframe() == 0) {
  run_microglia_subtype_functional_enrichment()
}
