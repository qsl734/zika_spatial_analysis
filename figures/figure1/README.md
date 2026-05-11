# Figure 1 Guide

## Purpose
Reference for generating and reviewing Figure 1 panels.

## Inputs
- Main data object: `manuscript-figures/data/processed/manuscript_figure_data.rds`

## Scripts
- `figure1A.R`: placeholder (currently empty)
- `figure1B.R`: UMAP by subtype + separate legend
- `figure1C.R`: marker dotplot
- `figure1D.R`: infection UMAP + separate legend
- `figure1E.R`: infection density per condition
- `figure1F.R`: cell density per cell type
- `figure1G_H.R`: spatial density panels by cell type (multiple output files)
- `figure1I.R`: infected cell density per cell type
- `figure1J.R`: spatial infection-by-celltype + separate legend

## Current Outputs
- `output/fig1B_celltype_umap.png`
- `output/fig1B_celltype_umap_legend.png`
- `output/fig1C_celltype_markers_dotplot.png`
- `output/fig1D_infection_umap.png`
- `output/fig1D_infection_umap_legend.png`
- `output/fig1E_infection_density_per_condition.png`
- `output/fig1F_cell_density_per_celltype.png`
- `output/fig1G_H_ex_ne_normalized.png`
- `output/fig1G_H_in_ne_normalized.png`
- `output/fig1G_H_micro_normalized.png`
- `output/fig1G_H_oligo_normalized.png`
- `output/fig1G_H_astro_normalized.png`
- `output/fig1G_H_va_en_normalized.png`
- `output/fig1G_H_va_le_normalized.png`
- `output/fig1G_H_mural_normalized.png`
- `output/fig1G_H_t_cells_normalized.png`
- `output/fig1I_infection_density_per_celltype.png`
- `output/fig1J_infection_colored_by_celltype_spatial.png`
- `output/fig1J_celltype_legend.png`

## Run Commands
From repository root:

```bash
Rscript manuscript-figures/figures/figure1/figure1B.R
Rscript manuscript-figures/figures/figure1/figure1C.R
Rscript manuscript-figures/figures/figure1/figure1D.R
Rscript manuscript-figures/figures/figure1/figure1E.R
Rscript manuscript-figures/figures/figure1/figure1F.R
Rscript manuscript-figures/figures/figure1/figure1G_H.R
Rscript manuscript-figures/figures/figure1/figure1I.R
Rscript manuscript-figures/figures/figure1/figure1J.R
```

## Notes
- Several scripts use absolute paths; keep execution from repo root to avoid path issues.
- `figure1A.R` is reserved for future implementation.
