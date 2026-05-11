# Manuscript Figures Index

## Purpose
Top-level index for figure-generation scripts and reviewer-facing guides.

## Data Inputs
- Processed object: `manuscript-figures/data/processed/manuscript_figure_data.rds`
- Shared raw/support files: `data/`

## Figure Guides
- Figure 1: `manuscript-figures/figures/figure1/README.md`
- Figure 2: `manuscript-figures/figures/figure2/README.md`
- Figure 3: `manuscript-figures/figures/figure3/README.md`
- Figure 4: `manuscript-figures/figures/figure4/README.md`
- Figure 5: `manuscript-figures/figures/figure5/README.md`
- Figure 6: `manuscript-figures/figures/figure6/` (scripts currently placeholders)

## Common Execution Pattern
From repository root:

```bash
Rscript manuscript-figures/figures/figureX/<script>.R
```

## Notes
- Output files are written under each figure folder’s `output/` directory.
- Condition labels are standardized to `DPI` naming where updated.
- Structure naming follows the shared standard used across Figure 1/2/3 guides.
