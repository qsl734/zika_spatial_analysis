library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr) # For rasterize function
library(ggpubr) # For ggarrange function
library(sf) # For geom_sf (if entire_brain_ref_without_grid is an sf object)

# ── Load main data ────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# Extract metadata for easier access
temp_meta_v1 <- query_obj_v1@meta.data

# ── Define mappings and groups ────────────────────────────────────────────────
sample_group <- c("as4d3cd","as4d1ab","as4d3ab", "as6d2ab","as6d4ab", "as6d3ab", "af4d1ab", "af4d3ab", "af6d4ab", "af6d3ab")
niche_ids <- c('453','623','1009','500','31') # From the provided snippet

condition_name_map <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI",
  "m4d"  = "Mock 4 DPI" # Assuming 'm4d' is also relevant here if it appears in sample_group
)

# ── Derive columns for plotting ───────────────────────────────────────────────
# These need to be present in temp_meta_v1
temp_meta_v1$infection_density <- temp_meta_v1$overall_infection_density
temp_meta_v1$microglia_density <- temp_meta_v1$norm_micro_cellnumber

# Filter out rows where essential plotting columns are NA to prevent errors
temp_meta_v1 <- temp_meta_v1 %>%
  filter(!is.na(projected_X.y) & !is.na(projected_Y.y) & !is.na(infection_density) & !is.na(projected_niche_id))

# Calculate max/mid values for color scale
max_value <- max(temp_meta_v1$infection_density, na.rm = TRUE)
mid_value <- max_value / 2

# ── Load entire brain reference ───────────────────────────────────────────────
entire_brain_ref_without_grid_path <- "data/entire_brain_ref_without_grid.rds"
entire_brain_ref_without_grid <- readRDS(entire_brain_ref_without_grid_path)

# Output directory for figures
output_dir_fig2 <- "manuscript-figures/figures/figure2/output/"

# Ensure output directory exists
if (!dir.exists(output_dir_fig2)) {
  dir.create(output_dir_fig2, recursive = TRUE)
}

# ── Color Bar Generation ──────────────────────────────────────────────────────
df <- data.frame(x = seq(0, max_value, length.out = 100),y = 1)
color_bar <- ggplot(df, aes(x = x, y = y, fill = x)) + geom_tile() + scale_fill_gradient2(low = "white", mid = "#EA4C46", high = "#DC1C13", midpoint = round(mid_value,0), 
                                                                                          limits = c(0, round(max_value,0)), name = 'Infected Cell Density', breaks = c(round(0,0),round(max_value,0))) +
  theme(plot.title = element_blank(), axis.text.y=element_blank(), axis.text.x=element_text(size = 60), panel.grid.major = element_blank(),
        legend.text = element_blank(), legend.title = element_blank(),legend.position = "none",
        panel.grid.minor = element_blank(),axis.title.x = element_blank(), axis.title.y = element_blank(), axis.ticks = element_blank(), panel.background = element_blank())

ggsave(paste0(output_dir_fig2, 'fig2A_infection_density_colorbar.png'), plot = color_bar, width = 10, height = 2, dpi = 600, device = "png")
cat("✓ Figure 2A color bar saved as PNG\n")

# ── Spatial Plotting Loop (collecting plots) ──────────────────────────────────
all_spatial_plots <- list()
plot_counter <- 1 # For sequential numbering in filenames

for (smpl in sample_group) {
  print(paste("Collecting spatial plot for sample:", smpl))
  
  # Derive condition name for title
  current_condition_name_short <- substr(smpl, 1, nchar(smpl) - 3)
  current_condition_name_long <- condition_name_map[current_condition_name_short]
  
  # Filter data for current sample and niche_ids
  # Use projected_niche_id and projected_X/Y
  current_plot_data <- temp_meta_v1 %>%
    filter(brain_name == smpl & projected_niche_id %in% niche_ids)
  
  # Create the plot
  p <- ggplot() +
    geom_sf(
      data = entire_brain_ref_without_grid[, 'geometry'],
      fill = "white",
      color = "blue"
    ) +
    rasterise(
      geom_point(
        data = current_plot_data,
        aes(projected_X.y, projected_Y.y, color = infection_density), # Use projected coordinates
        size = 0.5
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
    ggtitle(current_condition_name_long) + # Add title to each plot
    theme(
      plot.title = element_text(size = 24),
      axis.text.y = element_blank(),
      axis.text.x = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank(),
      panel.background = element_blank(),
      legend.position = "none", # Hide legends for individual plots
      legend.text = element_blank(),
      legend.title = element_blank()
    )
  
  all_spatial_plots[[plot_counter]] <- p
  plot_counter <- plot_counter + 1
}

# ── Combine and Save Final Figure ─────────────────────────────────────────────
p_final <- ggarrange(plotlist = all_spatial_plots, nrow = 10, ncol = 1, common.legend = FALSE)

ggsave(
  filename = paste0(output_dir_fig2, 'fig2A_all_samples_spatial.png'),
  plot = p_final,
  width = 10, # Adjust width as needed for 1 column
  height = 60, # Adjust height for 10 rows (e.g., 6 * 10 = 60)
  units = "in",
  dpi = 600,
  device = "png",
  limitsize = FALSE # Allow larger plot dimensions
)
cat("✓ Figure 2A combined spatial plot saved as PNG\n")