library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr)

# ── Load data ─────────────────────────────────────────────────────────────────
data_candidates <- c(
  "manuscript-figures/data/processed/microglia_subtypes.rds",
  "data/microglia_subtypes.rds"
)
data_path <- data_candidates[file.exists(data_candidates)][1]
if (is.na(data_path)) {
  stop("Could not find microglia_subtypes.rds in manuscript-figures/data/processed/ or data/.")
}
query_sample <- readRDS(data_path)

if (!"umap" %in% names(query_sample@reductions)) {
  stop("UMAP reduction `umap` is missing in microglia_subtypes object.")
}
if (!"infection_microglia" %in% colnames(query_sample@meta.data)) {
  stop("Metadata column `infection_microglia` is missing in microglia_subtypes object.")
}

# ── Prepare plotting data ─────────────────────────────────────────────────────
umap_coord <- data.frame(query_sample@reductions$umap@cell.embeddings)
if (!all(c("umap_1", "umap_2") %in% colnames(umap_coord))) {
  if (all(c("UMAP_1", "UMAP_2") %in% colnames(umap_coord))) {
    umap_coord$umap_1 <- umap_coord$UMAP_1
    umap_coord$umap_2 <- umap_coord$UMAP_2
  } else {
    stop("UMAP embedding columns not found. Expected umap_1/umap_2 or UMAP_1/UMAP_2.")
  }
}

condition_colors <- c(
  "Low-High" = "orange",
  "High-High" = "red",
  "High-Low" = "purple",
  "Low-Low" = "blue"
)
condition_labels <- c(
  "Low-High" = "Low infection - High microglia",
  "High-High" = "High infection - High microglia",
  "High-Low" = "High infection - Low microglia",
  "Low-Low" = "Low infection - Low microglia"
)

umap_coord$niche <- as.character(query_sample@meta.data$infection_microglia)
umap_coord <- umap_coord[!is.na(umap_coord$niche) & umap_coord$niche %in% names(condition_colors), ]
umap_coord$niche <- factor(umap_coord$niche, levels = names(condition_colors))

if (nrow(umap_coord) == 0) {
  stop("No UMAP rows available for mapped niche classes.")
}

# ── Output dir ────────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── UMAP with in-image legend ─────────────────────────────────────────────────
p1 <- ggplot(umap_coord, aes(x = umap_1, y = umap_2, color = niche)) +
  ggrastr::rasterise(geom_point(size = 0.1), dpi = 600) +
  scale_color_manual(values = condition_colors, labels = condition_labels, drop = FALSE, name = "Niche") +
  theme(
    panel.background = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks.x = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "none",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12)
  )

ggsave(
  filename = paste0(fig_dir, "fig4F_microglia_umap_colored_by_niche.png"),
  plot = p1,
  width = 8,
  height = 8,
  dpi = 600,
  units = "in",
  device = "png"
)

# Separate legend plot
legend_df <- data.frame(
  niche = factor(names(condition_colors), levels = names(condition_colors)),
  x = 1,
  y = 1
)
legend_plot <- ggplot(legend_df, aes(x = x, y = y, color = niche)) +
  geom_point(size = 5) +
  scale_color_manual(values = condition_colors, labels = condition_labels, drop = FALSE, name = "Niche") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 16, face = "bold"),
    legend.text = element_text(size = 14)
  )
legend_obj <- ggpubr::get_legend(legend_plot)

ggsave(
  filename = paste0(fig_dir, "fig4F_microglia_umap_niche_legend.png"),
  plot = legend_obj,
  width = 6,
  height = 4.5,
  dpi = 600,
  units = "in",
  device = "png"
)

cat("✓ Figure 4F UMAP saved\n")
cat("✓ Figure 4F legend saved\n")
