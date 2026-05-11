# Figure 4 Guide

## Purpose
Reference for generating and reviewing Figure 4 panels.

## Inputs
- Microglia subtype object: `data/microglia_subtypes.rds`
- (Optional preferred path if available): `manuscript-figures/data/processed/microglia_subtypes.rds`
- Main manuscript object (used by 4C/4G): `manuscript-figures/data/processed/manuscript_figure_data.rds`

## Scripts
- `figure4A.R`: microglia UMAP colored by subtype + separate subtype legend
- `figure4B.R`: placeholder (currently empty)
- `figure4C.R`: grouped barplot of mean subtype density (`norm_*`) across conditions with SD error bars
- `figure4D.R`: linear trend comparison of infection density vs subtype normalized density (`Inflammatory` vs `DAM`) in clearing niches (`Low-High`/`High-High`) across `as4d/as6d/af4d/af6d`
- `figure4E.R`: grouped barplot of niche percentages across microglia subtypes (`as6d/af6d`), with subtype on x-axis and niche legend
- `figure4F.R`: microglia UMAP colored by niche (`Low-High`, `High-High`, `High-Low`, `Low-Low`) + separate niche legend figure
- `figure4G.R`: structure-level percentage barplot for `Low.Inf-High.Micro` with hemisphere labels on bars and base-structure legend
- `figure4H.R`: combined 10-structure trend figure (2x5) of all microglia subtype normalized densities (`Inflammatory`, `Inflammatory_1`, `Stressed`, `DAM`) vs brain infection, with per-structure Asian/African slope annotations
- `figure4I.R`: Figure 2B-style spatial map across `as4d/as6d/af4d/af6d` combined into one 4-panel figure, filtered to `Inflammatory(C0)` and `DAM(C1)` with condition titles in `DPI` format

## Current Outputs
- `output/fig4A_microglia_umap_colored_by_subtypes.png`
- `output/fig4A_microglia_umap_subtypes_legend.png`
- `output/fig4C_density_of_microglia_subtypes_by_condition.png`
- `output/fig4D_inflam_vs_dam_infection_clearing_trend.png`
- `output/fig4E_percentages_of_microglia_subtypes_in_clearing_regions.png`
- `output/fig4F_microglia_umap_colored_by_niche.png`
- `output/fig4F_microglia_umap_niche_legend.png`
- `output/fig4G_percentages_of_infection_micro_niche_in_structures.png`
- `output/fig4H_trend_all_microglia_subtypes_all_structures.png`
- `output/fig4I_microglia_subtypes_spatial_all_conditions.png`

## Run Commands
From repository root:

```bash
Rscript manuscript-figures/figures/figure4/figure4A.R
Rscript manuscript-figures/figures/figure4/figure4C.R
Rscript manuscript-figures/figures/figure4/figure4D.R
Rscript manuscript-figures/figures/figure4/figure4E.R
Rscript manuscript-figures/figures/figure4/figure4F.R
Rscript manuscript-figures/figures/figure4/figure4G.R
Rscript manuscript-figures/figures/figure4/figure4H.R
Rscript manuscript-figures/figures/figure4/figure4I.R
```

## Notes
- `figure4A.R` maps cluster IDs to subtype labels using the draft-provided cluster dictionary.
- `figure4F.R` exports UMAP and legend as separate files.
- `figure4C.R`/`figure4D.R`/`figure4G.R` read from `manuscript_figure_data.rds`; run `script/add_microglia_subtype_density_metadata.R` first if `norm_*` subtype density columns are missing.
