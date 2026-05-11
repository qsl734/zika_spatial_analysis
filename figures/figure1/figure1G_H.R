library(Seurat)
library(ggplot2)
library(dplyr)
library(ggrastr) # For rasterize function
library(ggpubr) # For ggarrange function

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# ── Definitions ───────────────────────────────────────────────────────────────
sample_group <- c("m4d1ab","m4d2ab","as4d3cd","as4d1ab","as4d3ab", "as6d2ab","as6d4ab", "as6d3ab", "af4d1ab", "af4d3ab", "af6d4ab", "af6d3ab")
cell_type_short_v1 <- c('ex_ne','in_ne','oligo','micro', 'astro', 'va_en', 'va_le', 't_cells', 'mural')
celltype_dict <- c('ex_ne' = 'EN','in_ne' = 'IN','oligo' = 'OL','micro' = 'MG', 'astro' = 'AC', 'va_en' = 'VECs', 'va_le' = 'VLMC', 't_cells' = 'T', 'mural' = 'Mural')

condition_name_map <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI",
  "m4d"  = "Mock 4 DPI"
)

query_obj_v1$condition <- query_obj_v1$brain_name
query_obj_v1$condition <- substr(query_obj_v1$condition, 1, nchar(query_obj_v1$condition) - 3)

# ── Main plotting loop ────────────────────────────────────────────────────────
for (ctype in cell_type_short_v1) {
  print(paste("Processing cell type:", ctype))
  
  a <- query_obj_v1@meta.data
  a$density <- a[, c(paste0('norm_', ctype, '_cellnumber'))]
  
  max_value <- max(a$density, na.rm = TRUE)
  mid_value <- max_value/3
  
  all_plots <- list()
  ii <- 1
  for (brn in sample_group) {
    print(paste("Processing brain:", brn))
    temp_meta_v1 <- query_obj_v1@meta.data
    temp_meta_v1$density <- temp_meta_v1[, paste0('norm_',ctype,'_cellnumber')]
    temp_meta_v1$density[is.nan(temp_meta_v1$density)] <- 0
    
    a_sub <- subset(temp_meta_v1, brain_name %in% brn)
    
    current_condition_name_short <- substr(brn, 1, nchar(brn) - 3) # Derive short condition name
    current_condition_name_long <- condition_name_map[current_condition_name_short] # Map to long name
    
    # Left hemisphere
    left_sample <- subset(a_sub, hemisphere %in% 'left')
    left <- ggplot() + rasterize(geom_point(data = left_sample, size = 0.001, aes(x = x_scaled_v1, y = y_scaled_v1, color = density)), dpi = 300) + 
      ggtitle(current_condition_name_long) +
      scale_color_viridis_c(option = "plasma",limits = c(0, round(max_value, 0)),name = paste0(celltype_dict[ctype], ' Cell Density '),breaks = c(0, round(max_value, 0))) +
      theme(plot.title = element_text(size = 8),aspect.ratio = 1, axis.text.y=element_blank(), axis.text.x=element_blank(), panel.grid.major = element_blank(),
            legend.text = element_text(size = 24), legend.title = element_text(size = 28),
            panel.grid.minor = element_blank(),axis.title.x = element_blank(), axis.title.y = element_blank(), axis.ticks = element_blank(), panel.background = element_blank())
    all_plots[[ii]] <- left
    ii <- ii + 1
    
    # Right hemisphere
    right_sample <- subset(a_sub, hemisphere %in% 'right')
    right <- ggplot() + rasterize(geom_point(data = right_sample, size = 0.001, aes(x = x_scaled_v1, y = y_scaled_v1, color = density)), dpi = 300) + 
      scale_color_viridis_c(option = "plasma",limits = c(0, round(max_value, 0)),name = paste0(celltype_dict[ctype], ' Cell Density '),breaks = c(0, round(max_value, 0))) +
      theme(plot.title = element_text(size = 8),aspect.ratio = 1, axis.text.y=element_blank(), axis.text.x=element_blank(), panel.grid.major = element_blank(),
            legend.text = element_text(size = 24), legend.title = element_text(size = 28),
            panel.grid.minor = element_blank(),axis.title.x = element_blank(), axis.title.y = element_blank(),axis.ticks = element_blank(),panel.background = element_blank()) 
    all_plots[[ii]] <- right
    ii <- ii + 1
  }
  
  p1 <- ggarrange(plotlist = all_plots, nrow = 12,ncol = 2, common.legend = TRUE)
  
  output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"
  ggsave(
    filename = paste0(output_dir_fig1, 'fig1G_H_', ctype,'_normalized.png'), 
    plot = p1, 
    width = 6, height = 38.4, 
    dpi = 600, device = "png"
  )
  cat(paste("✓ Figure 1G_H for", ctype, "saved as PNG\n"))
}
