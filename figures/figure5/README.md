# Figure 5 Guide

## Scripts
- `figure5A.R`: combined 4-panel volcano-style DE scatterplots (`as4d/as6d/af4d/af6d`) from infected-celltype vs MOCK whole-brain DE file; condition titles use `DPI`
- `figure5B.R`: GSEA-style dot plot for selected functions across six infected comparison setups, with color mapped to `NES` and x-label words colored by condition terms
- `run_microglia_subtype_deg_analysis.R`: stage 1 script, computes subtype DEGs vs `Homeostatic(C4)` and saves DEG tables
- `run_microglia_subtype_functional_enrichment.R`: stage 2 script, runs GO GSEA enrichment from saved DEGs and saves enrichment tables
- `figure5C.R`: stage 3 script, reads saved enrichment results and generates Figure 5C plot

## Current Outputs
- `output/fig5A_infected_microglia_DEGs_scatterplot_all_conditions.png`
- `output/fig5B_infected_microglia_gsea_dot_plot.png`
- `output/fig5C_microglia_subtype_enriched_functions.png`

## Global Helpers
- `manuscript-figures/R/helpers/microglia_subtype_deg_helpers.R`
- `manuscript-figures/R/helpers/microglia_subtype_enrichment_helpers.R`

## Run Commands
```bash
Rscript manuscript-figures/figures/figure5/figure5A.R
Rscript manuscript-figures/figures/figure5/figure5B.R
Rscript manuscript-figures/figures/figure5/run_microglia_subtype_deg_analysis.R
Rscript manuscript-figures/figures/figure5/run_microglia_subtype_functional_enrichment.R
Rscript manuscript-figures/figures/figure5/figure5C.R
```
