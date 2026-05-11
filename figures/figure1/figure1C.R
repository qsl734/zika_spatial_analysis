# Load necessary libraries
library(Seurat)
library(ggplot2)
library(cowplot)
library(dplyr)

# ── Load data ─────────────────────────────────────────────────────────────────
# Path to the processed data file
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
object_1 <- readRDS(processed_data_path)

# ── Cell types and their marker genes ────────────────────────────────────────
# Defined as a named list — single source of truth, easy to modify
celltype_markers <- list(
  'Excitatory'             = c('Slc17a7', 'Slc17a6'),
  'Inhibitory'             = c('Gad1', 'Sst'),
  'Microglia'              = c('C1qa', 'Ctss'),
  'Oligodendrocytes'       = c('Mbp', 'Plp1'),
  'Astrocytes'             = c('Gja1', 'Slc1a3'),
  'Vascular endothelial'   = c('Cldn5', 'Cd34'),
  'Vascular leptomeningeal'= c('Dcn', 'Col1a1'),
  'Mural'                  = c('Acta2', 'Myh11'),
  'T cells'                = c('Cd3e', 'Cd4', 'Cd8a')
)

cell_type <- names(celltype_markers)

# ── Build ordered markers dataframe (modified for direct use of celltype_markers) ──────────────────
# The original script assumed 'ground_truth_markers' was available.
# Since it's not defined, we directly extract unique marker genes from 'celltype_markers' for the DotPlot features.
# This ensures the DotPlot shows expression for these specified genes.
unique_marker_genes <- unique(unlist(celltype_markers))

# ── Prepare object ────────────────────────────────────────────────────────────
# Ensure the 'celltype' metadata column exists and set its factor levels.
# This assumes 'object_1@meta.data$celltype' contains the cell type labels corresponding to 'cell_type'.
# If this column does not exist or labels mismatch, this part will error.
if (!"celltype" %in% colnames(object_1@meta.data)) {
  stop("Metadata column 'celltype' not found in the Seurat object. Please ensure it exists or adjust the script.")
}
object_1@meta.data$celltype <- factor(object_1@meta.data$celltype, levels = cell_type)
Idents(object_1) <- 'celltype' # Set active identity for plotting

# ── DotPlot ───────────────────────────────────────────────────────────────────
p1 <- DotPlot(object_1, features = unique_marker_genes) +
  RotatedAxis() + # Rotates x-axis labels for better readability
  scale_color_gradient(low = "yellow", high = "red") + # Color scale for dot intensity
  labs(x = NULL, y = NULL) + # Remove axis labels
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 26), # Adjust x-axis text angle and size
    axis.text.y = element_text(size = 26), # Adjust y-axis text size
    text        = element_text(size = 26) # Adjust general text size
  )

# ── Save ──────────────────────────────────────────────────────────────────────
# Updated output directory to match the repository structure for Figure 1
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

# Save Figure 1C as a PNG file
ggsave(
  filename = paste0(output_dir_fig1, 'fig1C_celltype_markers_dotplot.png'), # Changed filename and extension to .png
  plot     = p1,
  width = 18, height = 6,
  units = "in", dpi = 600, device = "png" # Changed device to "png"
)
cat("✓ Figure 1C saved as PNG\n")