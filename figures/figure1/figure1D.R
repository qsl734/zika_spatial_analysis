# Load necessary libraries
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)

# Load the processed data object
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
object_1 <- readRDS(processed_data_path)

# ── Create infection status from log_zika_intensities ────────────────────────
# Cells with log_zika_intensities > 0 are considered Infected
object_1@meta.data$infection <- ifelse(
  object_1@meta.data$log_zika_intensities > 0, 'Infected', 'Uninfected'
)

# Quick check of infection status distribution
cat("Infection status distribution:
")
print(table(object_1@meta.data$infection))

# ── Colors ────────────────────────────────────────────────────────────────────
infection_colors <- c('Infected' = 'red', 'Uninfected' = 'blue')

# ── Output directory ──────────────────────────────────────────────────────────
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

# ── Set identity ──────────────────────────────────────────────────────────────
Idents(object_1) <- 'infection' # Set active identity to match grouping

# ── Shared theme for clean UMAP axes ─────────────────────────────────────────
clean_umap_theme <- theme(
  axis.text.x  = element_blank(),
  axis.text.y  = element_blank(),
  axis.line    = element_blank(),
  axis.ticks.x = element_blank(),
  axis.ticks.y = element_blank(),
  axis.title.x = element_blank(),
  axis.title.y = element_blank()
)

# ── Shared DimPlot base arguments ─────────────────────────────────────────────
dimplot_args <- list(
  object     = object_1,
  group.by   = "infection", # Group by the 'infection' metadata column
  cols       = infection_colors, # Use defined colors for 'Infected' and 'Uninfected'
  raster     = TRUE,
  raster.dpi = c(600, 600)
)

# ── 1. UMAP plot (no legend) for Figure 1D ──────────────────────────────────
p_umap <- do.call(DimPlot, dimplot_args) +
  ggtitle(NULL) +
  clean_umap_theme +
  guides(color = "none")

ggsave(
  filename = paste0(output_dir_fig1, 'fig1D_infection_umap.png'), # Changed to fig1D
  plot     = p_umap,
  width    = 8, height = 8,
  units    = "in", dpi = 600, device = "png" # Save as PNG
)
cat("✓ UMAP saved
")

# ── 2. Legend — extracted from a separate DimPlot WITH legend ────────────────
p_for_legend <- do.call(DimPlot, dimplot_args) +
  ggtitle(NULL) +
  clean_umap_theme +
  guides(color = guide_legend(
    ncol         = 1, # Legend in one column
    override.aes = list(size = 5) # Adjust legend point size
  )) +
  theme(
    legend.text  = element_text(size = 14), # Adjust legend text size
    legend.title = element_blank()          # Remove legend title
  )

legend   <- get_legend(p_for_legend)
p_legend <- plot_grid(legend, ncol = 1)

ggsave(
  filename = paste0(output_dir_fig1, 'fig1D_infection_umap_legend.png'), # Changed to fig1D
  plot     = p_legend,
  width    = 3, height = 2,        # Adjusted size for a legend with only 2 categories
  units    = "in", dpi = 600, device = "png" # Save as PNG
)
cat("✓ Legend saved
")