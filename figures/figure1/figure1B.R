# Load necessary libraries
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr) # Added for potential use, though not directly in the provided snippet

# Load the processed data object
# This path points to the data file we placed in the processed directory
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
object_1 <- readRDS(processed_data_path)

# ── Colors ────────────────────────────────────────────────────────────────────
# Define colors for cell subtypes
subtype_colors <- c(
  'Astrocytes'                = '#780560',
  'Oligodendrocytes'          = '#e66948',
  'Microglia'                 = '#e33e0c',
  'Vascular endothelial'      = '#107932',
  'Vascular leptomeningeal'   = '#107964',
  'T cells(Cd3)'              = '#ee14c8',
  'T cells(Cd4)'              = '#ee8cc8',
  'Mural'                     = '#5bac06',
  'Sst Chodl'                 = '#e8a20a',
  'Meis2'                     = '#e8b74d',
  'Lamp5'                     = '#e7c783',
  "L4/5 IT CTX"               = '#400575',
  "L6b/CT ENT"                = '#3a0575',
  "CR"                        = '#340575',
  "L6 IT CTX"                 = '#2e0575',
  "L5 PT CTX"                 = '#280575',
  "NP SUB"                    = '#220575',
  "L2 IT ENTl"                = '#1c0575',
  "L5/6 IT TPE-ENT"           = '#160575',
  "CT SUB"                    = '#100575',
  "L6 CT CTX"                 = '#0a0575',
  "L2/3 IT ENTl"              = '#040575'
)

# Derive subtype names from color vector (single source of truth)
subtype_names <- names(subtype_colors)

# ── Output directory for Figure 1B ──────────────────────────────────────────
# This path points to the output directory for Figure 1
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

# ── Set identity to match grouping variable ──────────────────────────────────
# The DimPlot uses 'subtype' for grouping, so we set the identity accordingly.
# This ensures consistency if other Seurat functions rely on active identity.
Idents(object_1) <- 'subtype'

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

# ── 1. UMAP plot (no legend) for Figure 1B ──────────────────────────────────
p_umap <- DimPlot(
  object     = object_1,
  group.by   = "subtype", # Groups cells by their subtype for visualization
  cols       = subtype_colors, # Uses the defined colors for subtypes
  raster     = TRUE,          # Renders the plot as a raster image for better performance with large datasets
  raster.dpi = c(600, 600)    # Resolution for the raster image
) +
  ggtitle(NULL) +             # Removes the default title from the plot
  clean_umap_theme +          # Applies the custom theme for clean axes
  guides(color = "none")      # Hides the color legend from this plot

ggsave(
  filename = paste0(output_dir_fig1, 'fig1B_celltype_umap.png'), # Changed extension to .png
  plot     = p_umap,
  width    = 8, height = 8,
  units    = "in", dpi = 600, device = "png" # Changed device to "png"
)

# ── 2. Legend — extracted from a separate DimPlot WITH legend ────────────────
# This plot is specifically for generating the legend
p_for_legend <- DimPlot(
  object     = object_1,
  group.by   = "subtype",
  cols       = subtype_colors,
  raster     = TRUE,
  raster.dpi = c(600, 600)
) +
  ggtitle(NULL) +
  clean_umap_theme +
  guides(color = guide_legend(
    ncol     = 1, # Arrange legend items in a single column
    override.aes = list(size = 5)   # Control point size in the legend for better visibility
  )) +
  theme(
    legend.text  = element_text(size = 14), # Adjust legend text size
    legend.title = element_blank()          # Remove legend title
  )

legend <- get_legend(p_for_legend) # Extracts the legend from the plot
p_legend <- plot_grid(legend, ncol = 1) # Arranges the legend in a column

# Save the legend
ggsave(
  filename = paste0(output_dir_fig1, 'fig1B_celltype_umap_legend.png'), # Changed extension to .png
  plot     = p_legend,
  width    = 6, height = 10,
  units    = "in", dpi = 600, device = "png" # Changed device to "png"
)