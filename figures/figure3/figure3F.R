library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr)
library(ggpubr)
library(sf)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)
all_projected_cells_v1 <- query_obj_v1@meta.data

# ── Definitions from draft ────────────────────────────────────────────────────
sample_group <- c("as4d3cd", "as4d1ab", "as4d3ab", "as6d2ab", "as6d4ab", "as6d3ab", "af4d1ab", "af4d3ab", "af6d4ab", "af6d3ab")
time_dict <- as.character(seq_along(sample_group))
brain_dict <- setNames(time_dict, sample_group)
condition_name_map <- c("as4d" = "AS4DPI", "as6d" = "AS6DPI", "af4d" = "AF4DPI", "af6d" = "AF6DPI")

cell_dict <- c(
  "Low-Low" = "blue",
  "Low-High" = "orange",
  "High-Low" = "purple",
  "High-High" = "red",
  "Not significant" = "gray",
  "Undefined" = "gray",
  "Isolated" = "gray"
)

required_cols <- c("brain_name", "projected_X.y", "projected_Y.y", "infection_microglia")
missing_cols <- setdiff(required_cols, colnames(all_projected_cells_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# ── Prepare plotting columns ──────────────────────────────────────────────────
all_projected_cells_v1 <- all_projected_cells_v1 %>%
  filter(
    !is.na(brain_name),
    !is.na(projected_X.y),
    !is.na(projected_Y.y)
  )

all_projected_cells_v1$brain_name <- factor(as.character(all_projected_cells_v1$brain_name), levels = sample_group)
all_projected_cells_v1$time <- as.integer(brain_dict[as.character(all_projected_cells_v1$brain_name)])

all_projected_cells_v1$infection_density <- as.character(all_projected_cells_v1$infection_microglia)
all_projected_cells_v1$infection_density[is.na(all_projected_cells_v1$infection_density)] <- "Undefined"
all_projected_cells_v1$infection_density[!(all_projected_cells_v1$infection_density %in% names(cell_dict))] <- "Undefined"
all_projected_cells_v1$infection_density <- factor(all_projected_cells_v1$infection_density, levels = names(cell_dict))

# ── Load reference boundary ───────────────────────────────────────────────────
entire_brain_ref_without_grid_path <- "data/entire_brain_ref_without_grid.rds"
entire_brain_ref_without_grid <- readRDS(entire_brain_ref_without_grid_path)

# ── Output dir ────────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure3/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Build one spatial panel per sample ───────────────────────────────────────
all_plots <- list()
i <- 1
for (smpl in sample_group) {
  cat("Building sample:", smpl, "\n")
  all_projected_cells <- subset(all_projected_cells_v1, as.character(brain_name) %in% smpl)
  cond_short <- substr(smpl, 1, nchar(smpl) - 3)
  panel_title <- condition_name_map[[cond_short]]
  if (is.null(panel_title) || is.na(panel_title)) {
    panel_title <- toupper(cond_short)
  }

  p <- ggplot() +
    geom_sf(data = entire_brain_ref_without_grid[, "geometry"], fill = "white", color = "darkgreen") +
    rasterise(
      geom_point(data = all_projected_cells, aes(projected_X.y, projected_Y.y, color = infection_density), size = 0.1),
      dpi = 600
    ) +
    scale_color_manual(values = cell_dict, drop = FALSE, name = "Niche") +
    theme(
      plot.title = element_text(size = 18, face = "bold"),
      axis.text.y = element_blank(),
      axis.text.x = element_blank(),
      panel.grid.major = element_blank(),
      legend.text = element_blank(),
      legend.title = element_blank(),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank(),
      panel.background = element_blank()
    ) +
    labs(title = panel_title)

  all_plots[[i]] <- p
  i <- i + 1
}

if (length(all_plots) == 0) {
  stop("No sample panels generated for Figure 3F.")
}

# Combined 10x1 figure
p_final <- ggarrange(plotlist = all_plots, nrow = 10, ncol = 1, common.legend = FALSE)

ggsave(
  filename = paste0(fig_dir, "fig3F_all_samples_spatial.png"),
  plot = p_final,
  width = 10,
  height = 60,
  units = "in",
  dpi = 600,
  device = "png",
  limitsize = FALSE
)

# Standalone discrete legend
legend_df <- data.frame(
  infection_density = factor(names(cell_dict), levels = names(cell_dict)),
  x = 1,
  y = 1
)
legend_source <- ggplot(legend_df, aes(x = x, y = y, color = infection_density)) +
  geom_point(size = 5) +
  scale_color_manual(values = cell_dict, drop = FALSE, name = "Infection-Microglia Niche") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18)
  )
legend_plot <- ggpubr::get_legend(legend_source)

ggsave(
  filename = paste0(fig_dir, "fig3F_infection_microglia_niche_legend.png"),
  plot = legend_plot,
  width = 6,
  height = 5,
  units = "in",
  dpi = 600,
  device = "png"
)

cat("✓ Figure 3F combined spatial plot saved\n")
cat("✓ Figure 3F legend saved\n")
