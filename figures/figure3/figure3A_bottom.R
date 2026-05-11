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
conditions <- c("as4d", "as6d", "af4d", "af6d")
structures <- c("453", "623", "1009", "500", "31")
condition_name <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI"
)

# Validate required columns
required_cols <- c("overall_infection_density", "brain_name", "projected_X.y", "projected_Y.y", "projected_niche_id")
missing_cols <- setdiff(required_cols, colnames(all_projected_cells_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# Derive plotting density and filter rows
all_projected_cells_v1$infection_density <- all_projected_cells_v1$overall_infection_density
all_projected_cells_v1$projected_niche_id_chr <- as.character(all_projected_cells_v1$projected_niche_id)

all_projected_cells_v1 <- all_projected_cells_v1 %>%
  filter(
    !is.na(projected_X.y),
    !is.na(projected_Y.y),
    !is.na(infection_density),
    !is.na(projected_niche_id_chr),
    projected_niche_id_chr %in% structures
  )

if (nrow(all_projected_cells_v1) == 0) {
  stop("No plotting rows remain after filtering for selected structures.")
}

max_value <- max(all_projected_cells_v1$infection_density, na.rm = TRUE)
mid_value <- max_value / 2

# ── Load universal reference ──────────────────────────────────────────────────
entire_brain_ref_without_grid_path <- "data/entire_brain_ref_without_grid.rds"
entire_brain_ref_without_grid <- readRDS(entire_brain_ref_without_grid_path)

# Output directory
fig_dir <- "manuscript-figures/figures/figure3/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Color bar (vertical) ──────────────────────────────────────────────────────
df <- data.frame(x = seq(0, max_value, length.out = 100), y = 1)
color_bar <- ggplot(df, aes(y = x, x = y, fill = x)) +
  geom_tile() +
  scale_fill_gradient2(
    low = "white",
    mid = "#9E81F6",
    high = "#9B59F6",
    midpoint = round(mid_value, 0),
    limits = c(0, round(max_value, 0)),
    name = "Infected Cell Density",
    breaks = c(round(0, 0), round(max_value, 0))
  ) +
  theme(
    plot.title = element_blank(),
    axis.text.x = element_blank(),
    axis.text.y = element_text(size = 60),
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
  filename = paste0(fig_dir, "fig3A_bottom_infection_density_colorbar.png"),
  plot = color_bar,
  width = 2,
  height = 10,
  dpi = 600,
  device = "png"
)
cat("✓ Figure 3A bottom colorbar saved\n")

# ── Condition panels (combined in one big figure) ────────────────────────────
all_plots <- list()
i <- 1
for (cond in conditions) {
  a_condition <- all_projected_cells_v1[
    grepl(paste0("^", cond), all_projected_cells_v1$brain_name),
  ]

  p <- ggplot() +
    geom_sf(data = entire_brain_ref_without_grid[, "geometry"], fill = "white", color = "red") +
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
      mid = "#9E81F6",
      high = "#9B59F6",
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

  all_plots[[i]] <- p
  i <- i + 1
}

p_final <- ggarrange(plotlist = all_plots, nrow = 4, ncol = 1, common.legend = FALSE)

ggsave(
  filename = paste0(fig_dir, "fig3A_bottom_all_conditions_spatial.png"),
  plot = p_final,
  width = 8,
  height = 24,
  dpi = 600,
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 3A bottom combined spatial figure saved\n")
