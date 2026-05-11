# Figure 2 Guide

## Purpose
Reference for generating and reviewing Figure 2 panels.

## Inputs
- Main data object: `manuscript-figures/data/processed/manuscript_figure_data.rds`
- Brain reference boundary: `data/entire_brain_ref_without_grid.rds`

## Scripts
- `figure2A.R`: all-sample spatial infection density + colorbar
- `figure2B.R`: four-condition combined spatial infection density + colorbar
- `figure2C.R`: placeholder (currently empty)
- `figure2E.R`: infected cell density per structure (single barplot panel)
- `figure2F_bottom.R`: normalized infection density by cell type per structure (4x10 panel grid, all structures combined)
- `figure2S2.R`: barplot grid by cell type x structure, with one global condition legend sub-panel

## Current Outputs
- `output/fig2A_all_samples_spatial.png`
- `output/fig2A_infection_density_colorbar.png`
- `output/fig2B_all_conditions_spatial.png`
- `output/fig2B_infection_density_colorbar.png`
- `output/fig2E_barplot_infected_cell_density_per_structure.png`
- `output/fig2F_bottom_barplot_normalized_infection_density_all_structures.png`
- `output/fig2F_top_normalized_infection_density_trend_all_structures.png`
- `output/fig2S2_barplot_infected_celltype_densities_per_structure.png`

## Run Commands
From repository root:

```bash
Rscript manuscript-figures/figures/figure2/figure2A.R
Rscript manuscript-figures/figures/figure2/figure2B.R
Rscript manuscript-figures/figures/figure2/figure2E.R
Rscript manuscript-figures/figures/figure2/figure2F_bottom.R
Rscript manuscript-figures/figures/figure2/figure2F_top.R
Rscript manuscript-figures/figures/figure2/figure2S2.R
```

## Notes
- Condition labels use `DPI` naming.
- `figure2E.R` and `figure2S2.R` are separate panels with different layouts.
- `figure2C.R` is reserved for future implementation.
