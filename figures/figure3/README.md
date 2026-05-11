# Figure 3 Guide

## Purpose
Reference for generating and reviewing Figure 3 panels.

## Inputs
- Main data object: `manuscript-figures/data/processed/manuscript_figure_data.rds`
- Brain reference boundary: `data/entire_brain_ref_without_grid.rds`

## Scripts
- `figure3A.R`: placeholder (currently empty)
- `figure3A_bottom.R`: combined 4-condition spatial infection density figure (structures filtered to `453`, `623`, `1009`, `500`, `31`) + separate colorbar
- `figure3B.R`: combined all-structure barplot for infected and microglia density
- `figure3C.R`: combined all-structure trend panels for MG density (`norm_micro_cellnumber`) vs brain infection percentage (Asian vs African linear fits)
- `figure3D.R`: combined all-structure trend panels for MG/infection ratio (`norm_micro_cellnumber / (overall_infection_density + 1)`) vs brain infection percentage (Asian vs African linear fits)
- `figure3E.R`: combined all-structure trend panels for infection density (`overall_infection_density`) vs MG density (`norm_micro_cellnumber`) with condition-wise linear fits (`as4d`, `as6d`, `af4d`, `af6d`)
- `figure3F.R`: combined 10-sample spatial niche maps (Figure 2A-style) colored by infection-microglia niche class (`infection_microglia`)

## Current Outputs
- `output/fig3A_bottom_all_conditions_spatial.png`
- `output/fig3A_bottom_infection_density_colorbar.png`
- `output/fig3B_barplot_microglia_and_infected_cell_density_all_structures.png`
- `output/fig3C_trend_microglia_density_all_structures.png`
- `output/fig3D_trend_microglia_to_infection_ratio_all_structures.png`
- `output/fig3E_trend_infection_vs_microglia_density_all_structures.png`
- `output/fig3F_all_samples_spatial.png`
- `output/fig3F_infection_microglia_niche_legend.png`

## Run Commands
From repository root:

```bash
Rscript manuscript-figures/figures/figure3/figure3A_bottom.R
Rscript manuscript-figures/figures/figure3/figure3B.R
Rscript manuscript-figures/figures/figure3/figure3C.R
Rscript manuscript-figures/figures/figure3/figure3D.R
Rscript manuscript-figures/figures/figure3/figure3E.R
Rscript manuscript-figures/figures/figure3/figure3F.R
```

## Notes
- Condition labels use `DPI` naming.
- Structure labels follow the same standard used in Figure 1/2 guides.
- `figure3C.R` uses shared y-axis limits across all 10 structure panels for direct visual comparison.
- `figure3D.R` also uses shared y-axis limits across all 10 structure panels, with x-axis labels shown as percentage values (no `%` suffix) and 45° rotation to reduce overlap.
- `figure3E.R` uses shared x/y limits across all 10 panels and annotates condition-specific model statistics per structure.
- `figure3F.R` follows Figure 2A spatial conventions and exports both the stacked panel figure and a separate discrete legend image.
