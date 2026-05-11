library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr)
library(ggpubr)
library(sf)

# ── Load main data ────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# Metadata as plotting table
all_projected_cells_v1 <- query_obj_v1@meta.data

# ── Summarize condition ───────────────────────────────────────────────────────
conditions <- c("as4d", "as6d", "af4d", "af6d")
condition_name <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI"
)

# Use infection density from metadata and keep rows with projected coords
all_projected_cells_v1$infection_density <- all_projected_cells_v1$overall_infection_density
all_projected_cells_v1 <- all_projected_cells_v1 %>%
  filter(
    !is.na(projected_X.y),
    !is.na(projected_Y.y),
    !is.na(infection_density),
    !is.na(projected_niche_id)
  )

max_value <- max(all_projected_cells_v1$infection_density, na.rm = TRUE)
mid_value <- max_value / 2

# ── Load reference boundary ───────────────────────────────────────────────────
entire_brain_ref_without_grid_path <- "data/entire_brain_ref_without_grid.rds"
entire_brain_ref_without_grid <- readRDS(entire_brain_ref_without_grid_path)

# Output directory
fig_dir <- "manuscript-figures/figures/figure2/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Color bar ─────────────────────────────────────────────────────────────────
df <- data.frame(x = seq(0, max_value, length.out = 100), y = 1)
color_bar <- ggplot(df, aes(x = x, y = y, fill = x)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "white",
    mid = "#EA4C46",
    high = "#DC1C13",
    midpoint = round(mid_value, 0),
    limits = c(0, round(max_value, 0)),
    name = "Infected Cell Density",
    breaks = c(round(0, 0), round(max_value, 0))
  ) +
  theme(
    plot.title = element_blank(),
    axis.text.y = element_blank(),
    axis.text.x = element_text(size = 60),
    panel.grid.major = element_blank(),
    legend.text = element_blank(),
    legend.title = element_blank(),
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.title.x = element_blank(),
    axis.title.y = element_blank(),
    axis.ticks = element_blank(),
    panel.background = element_blank()
  )

ggsave(
  paste0(fig_dir, "fig2B_infection_density_colorbar.png"),
  plot = color_bar,
  width = 10,
  height = 2,
  dpi = 600,
  device = "png"
)
cat("✓ Figure 2B color bar saved\n")

# Keep this mapping available (from provided snippet)
infection_dict <- setNames(query_obj_v1@meta.data$overall_infection_density, query_obj_v1@meta.data$cellname)

# ── Per-condition spatial plots ───────────────────────────────────────────────
all_condition_plots <- list()
plot_idx <- 1

for (cond in conditions) {
  a_condition <- all_projected_cells_v1[grepl(paste0("^", cond), all_projected_cells_v1$brain_name), ]

  p <- ggplot() +
    geom_sf(
      data = entire_brain_ref_without_grid[, "geometry"],
      fill = "white",
      color = "blue"
    ) +
    rasterise(
      geom_point(
        data = a_condition,
        aes(projected_X.y, projected_Y.y, color = infection_density),
        size = 0.01
      ),
      dpi = 600
    ) +
    scale_color_gradient2(
      low = "white",
      mid = "#EA4C46",
      high = "#DC1C13",
      midpoint = round(mid_value, 0),
      limits = c(0, round(max_value, 0)),
      name = "Infected Cell Density",
      breaks = c(round(0, 0), round(max_value, 0))
    ) +
    theme(
      plot.title = element_text(size = 24),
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
    labs(title = condition_name[cond])

  all_condition_plots[[plot_idx]] <- p
  plot_idx <- plot_idx + 1
  cat("✓ Figure 2B condition plot collected for ", cond, "\n", sep = "")
}

# ── Combine and save as one figure (like Fig 2A) ─────────────────────────────
p_final <- ggarrange(
  plotlist = all_condition_plots,
  nrow = 4,
  ncol = 1,
  common.legend = FALSE
)

ggsave(
  filename = paste0(fig_dir, "fig2B_all_conditions_spatial.png"),
  plot = p_final,
  width = 10,
  height = 24,
  units = "in",
  dpi = 600,
  device = "png",
  limitsize = FALSE
)
cat("✓ Figure 2B combined spatial plot saved\n")
