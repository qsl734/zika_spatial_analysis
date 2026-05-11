library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr)
library(ggpubr)
library(cowplot)

# ── Load data ─────────────────────────────────────────────────────────────────
# Preferred project path is manuscript-figures/data/processed, with fallback to data/
data_candidates <- c(
  "manuscript-figures/data/processed/microglia_subtypes.rds",
  "data/microglia_subtypes.rds"
)
data_path <- data_candidates[file.exists(data_candidates)][1]
if (is.na(data_path)) {
  stop("Could not find microglia_subtypes.rds in manuscript-figures/data/processed/ or data/.")
}
query_sample <- readRDS(data_path)

# ── Validate required object fields ───────────────────────────────────────────
if (!"umap" %in% names(query_sample@reductions)) {
  stop("UMAP reduction `umap` is missing in microglia_subtypes object.")
}

required_meta_cols <- c("cluster", "condition", "infection_microglia")
missing_meta_cols <- setdiff(required_meta_cols, colnames(query_sample@meta.data))
if (length(missing_meta_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", ")))
}

# ── Prepare plotting data ─────────────────────────────────────────────────────
umap_coord <- data.frame(query_sample@reductions$umap@cell.embeddings)
if (!all(c("umap_1", "umap_2") %in% colnames(umap_coord))) {
  # Keep compatibility if embedding columns are named UMAP_1/UMAP_2
  alt_cols <- colnames(umap_coord)
  if (all(c("UMAP_1", "UMAP_2") %in% alt_cols)) {
    umap_coord$umap_1 <- umap_coord$UMAP_1
    umap_coord$umap_2 <- umap_coord$UMAP_2
  } else {
    stop("UMAP embedding columns not found. Expected umap_1/umap_2 or UMAP_1/UMAP_2.")
  }
}

umap_coord$cluster <- as.character(query_sample@meta.data$cluster)
umap_coord$condition <- query_sample@meta.data$condition
umap_coord$niche <- as.character(query_sample@meta.data$infection_microglia)
umap_coord$niche[is.na(umap_coord$niche)] <- "m4d"

cluster_dict <- c(
  "0" = "Inflammatory(C0)",
  "1" = "DAM(C1)",
  "3" = "Inflammatory_1(C3)",
  "4" = "Homeostatic(C4)",
  "2" = "Stressed(C2)"
)
cluster_levels <- c("Inflammatory(C0)", "DAM(C1)", "Inflammatory_1(C3)", "Homeostatic(C4)", "Stressed(C2)")
cluster_color <- c(
  "Inflammatory(C0)" = "#08A4A0",
  "DAM(C1)" = "#DF5A0C",
  "Inflammatory_1(C3)" = "#5A4793",
  "Homeostatic(C4)" = "#9CAD04",
  "Stressed(C2)" = "#ff00ff"
)

umap_coord$subtype <- cluster_dict[umap_coord$cluster]
umap_coord$subtype <- factor(umap_coord$subtype, levels = cluster_levels)
umap_coord <- umap_coord[!is.na(umap_coord$subtype), ]

if (nrow(umap_coord) == 0) {
  stop("No UMAP rows available after subtype mapping.")
}

# ── Output dir ────────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── UMAP plot (no legend) ─────────────────────────────────────────────────────
p_umap <- ggplot(umap_coord, aes(x = umap_1, y = umap_2, color = subtype)) +
  ggrastr::rasterise(geom_point(size = 0.1), dpi = 600) +
  scale_color_manual(values = cluster_color, drop = FALSE) +
  theme(
    panel.background = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "none"
  )

ggsave(
  filename = paste0(fig_dir, "fig4A_microglia_umap_colored_by_subtypes.png"),
  plot = p_umap,
  width = 8,
  height = 8,
  dpi = 600,
  units = "in",
  device = "png"
)

# ── Legend figure ─────────────────────────────────────────────────────────────
legend_df <- data.frame(
  cell_type = factor(cluster_levels, levels = cluster_levels),
  x = 1,
  y = seq_along(cluster_levels)
)

p_legend_source <- ggplot(legend_df, aes(y = cell_type, x = x, color = cell_type)) +
  geom_point(size = 7) +
  scale_color_manual(values = cluster_color, drop = FALSE) +
  labs(color = "Subtypes") +
  theme(
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 20),
    panel.background = element_blank(),
    panel.grid = element_blank(),
    legend.title = element_text(size = 20),
    axis.title.y = element_blank(),
    axis.title.x = element_blank(),
    legend.text = element_text(size = 18)
  ) +
  guides(color = guide_legend(ncol = 1))

legend_obj <- cowplot::get_legend(p_legend_source)
p_legend <- cowplot::plot_grid(legend_obj, ncol = 1)

ggsave(
  filename = paste0(fig_dir, "fig4A_microglia_umap_subtypes_legend.png"),
  plot = p_legend,
  width = 6,
  height = 6,
  units = "in",
  dpi = 600,
  device = "png"
)

cat("✓ Figure 4A UMAP saved\n")
cat("✓ Figure 4A legend saved\n")
