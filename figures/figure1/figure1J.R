library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr) # For rasterize function
library(ggpubr) # For ggarrange function

# Function to generate a single spatial plot
generate_spatial_plot <- function(plot_data, color_variable, plot_title = NULL) {
  p <- ggplot() + 
    rasterize(geom_point(data = plot_data, size = 0.01, aes_string(x = "x_scaled_v1", y = "y_scaled_v1", color = color_variable)), dpi = 300) + 
    scale_color_manual(values = subtype_colors, limits = names(subtype_colors), breaks = names(subtype_colors)) + 
    theme(plot.title = element_text(size = 24),aspect.ratio = 1, axis.text.y=element_blank(), axis.text.x=element_blank(), panel.grid.major = element_blank(),
          legend.text = element_text(size = 24), legend.title = element_text(size = 24),panel.grid.minor = element_blank(),axis.title.x = element_blank(), 
          axis.title.y = element_blank(),axis.ticks = element_blank(),panel.background = element_blank(),legend.position = "none")
  
  if (!is.null(plot_title)) {
    p <- p + ggtitle(plot_title)
  }
  return(p)
}

# ── Definitions (reusing from previous figures as needed) ──────────────────────
subtype_colors <- c('Astrocytes' = '#780560', 'Oligodendrocytes'= '#e66948', 'Microglia'='#e33e0c','Vascular endothelial'='#107932', 'Vascular leptomeningeal'= '#107964',
                    'T cells'='#ee14c8','Mural'='#5bac06','Inhibitory'='#e8a20a',"Excitatory"='#040575','Uninfected'= 'black')

condition_name_map <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI"
)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# ── Data preparation ──────────────────────────────────────────────────────────
temp_meta_v1 <- query_obj_v1@meta.data
temp_meta_v1$infection <- temp_meta_v1$log_zika_intensities

# Map celltype to the keys used in subtype_colors
temp_meta_v1$infection <- ifelse(temp_meta_v1$infection > 0, temp_meta_v1$celltype, 'Uninfected')

query_obj_v1@meta.data <- temp_meta_v1
query_obj_v1$condition <- query_obj_v1$brain_name
query_obj_v1$condition <- substr(query_obj_v1$condition, 1, nchar(query_obj_v1$condition) - 3)

# ── Plotting loop ─────────────────────────────────────────────────────────────
sample_group <- c("as4d3cd","as4d1ab","as4d3ab", "as6d2ab","as6d4ab", "as6d3ab", "af4d1ab", "af4d3ab", "af6d4ab", "af6d3ab")

all_plots_infection <- list() # For infection-colored plots
plot_index <- 1

for (brn in sample_group) {
  a <- subset(temp_meta_v1, brain_name %in% brn)
  
  # Derive condition name
  current_condition_name_short <- substr(brn, 1, nchar(brn) - 3)
  current_condition_name_long <- condition_name_map[current_condition_name_short]
  
  # Left hemisphere samples
  left_sample <- subset(a, hemisphere %in% 'left')
  # Right hemisphere samples
  right_sample <- subset(a, hemisphere %in% 'right')
  
  # Generate infection-colored plots
  all_plots_infection[[plot_index]] <- generate_spatial_plot(left_sample, "infection", plot_title = current_condition_name_long) + theme(legend.position = "none")
  all_plots_infection[[plot_index + 1]] <- generate_spatial_plot(right_sample, "infection") + theme(legend.position = "none")
  
  plot_index <- plot_index + 2
}

p_infection <- ggarrange(plotlist = all_plots_infection, nrow = 10,ncol = 2, common.legend = FALSE) # infection-colored plots

# ── Save ──────────────────────────────────────────────────────────────────────
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"
ggsave(
  filename = paste0(output_dir_fig1, 'fig1J_infection_colored_by_celltype_spatial.png'), 
  plot     = p_infection, 
  width = 6, height = 32, 
  units = "in", dpi = 600, device = "png"
)
cat("✓ Figure 1J infection-colored saved as PNG\n")

# ── Extract and Save Legend ───────────────────────────────────────────────────
# Create a dummy plot to extract the legend
dummy_plot <- ggplot(data.frame(x = 1, y = 1, celltype = names(subtype_colors)), aes(x, y, color = celltype)) +
  geom_point() +
  scale_color_manual(values = subtype_colors, limits = names(subtype_colors), breaks = names(subtype_colors)) +
  theme(legend.text = element_text(size = 24), legend.title = element_text(size = 24))

legend_celltype <- cowplot::get_legend(dummy_plot)

ggsave(
  filename = paste0(output_dir_fig1, 'fig1J_celltype_legend.png'),
  plot     = legend_celltype,
  width = 6, height = 6, # Adjust dimensions as needed for a readable legend
  units = "in", dpi = 600, device = "png"
)
cat("✓ Figure 1J celltype legend saved as PNG\n")