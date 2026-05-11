library(Seurat)
library(ggplot2)
library(dplyr)
library(cowplot) # Though not directly used for get_legend in this template, often included with ggplot and Seurat plots.

# ── Definitions (reusing from previous figures as needed) ──────────────────────
celltype_dict <- c("in_ne" = 'Inhibitory',"ex_ne"="Excitatory","oligo"="Oligodendrocytes","astro"="Astrocytes",
                   "micro"="Microglia","va_en"="Vascular endothelial","t_cells"="T cells","mural"="Mural","va_le"="Vascular leptomeningeal")

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# ── Filtering for brain_sample_selected == TRUE ────────────────────────────────
# Ensure 'brain_sample_selected' column exists
if (!"brain_sample_selected" %in% colnames(query_obj_v1@meta.data)) {
  stop("Metadata column 'brain_sample_selected' not found. Please ensure it exists.")
}
query_obj_v1@meta.data <- query_obj_v1@meta.data %>%
  filter(brain_sample_selected == TRUE)

# ── Data preparation and loop ─────────────────────────────────────────────────
conditions_inf <- c('as4d','as6d','af4d','af6d')

temp_data <- data.frame()
for (ctype in names(celltype_dict)) {
  print(paste("Processing cell type:", ctype)) # Added for feedback
  
  # Filter metadata for current cell type and condition
  temp_meta_v1 <- query_obj_v1@meta.data %>%
    filter(condition %in% conditions_inf)
  
    # Check for the required 'norm_ctype_Infected_cellnum' column
    required_col <- paste0('norm_', ctype, '_Infected_cellnum')
    
    #Get cell counts for overall, infected and uninfected cells
    temp_meta_v1$infected_cell_density <- (temp_meta_v1[[required_col]])
    
    #Calculate mean and variance 
    temp_meta_v1_inf <- temp_meta_v1
    temp_meta_infected <- aggregate(infected_cell_density ~ condition, temp_meta_v1_inf, FUN = mean)
    colnames(temp_meta_infected) <- c('condition', 'infected_cell_density')
    
    #Inf
    temp_meta_var <- aggregate(infected_cell_density ~ condition, temp_meta_v1_inf, FUN = sd)
    temp_meta_infected$sd <- temp_meta_var$infected_cell_density
    
    temp_meta_infected$celltype <- ctype
    temp_meta_infected$infection <- 'infected'
    
    temp_meta_infected$celltype <- ctype
    temp_meta_infected$infection <- 'infected'
    
    temp_data <- rbind(temp_data, temp_meta_infected)
} 


temp_data$cell_type <- temp_data$celltype
# Ensure that celltype_dict keys match temp_data$cell_type values before mapping
if (!all(temp_data$cell_type %in% names(celltype_dict))) {
  warning("Some cell types in temp_data$cell_type do not have a mapping in celltype_dict. These will become NA.")
}
temp_data$cell_type <- celltype_dict[temp_data$cell_type]

# Levels for cell types, ordered as specified in the template
celltype_plot_levels <- rev(c('Excitatory', 'Microglia', 'Oligodendrocytes','Inhibitory','Astrocytes','Vascular endothelial','T cells', 'Vascular leptomeningeal','Mural'))

# Filter temp_data to only include cell types that have defined levels
temp_data <- temp_data %>% filter(cell_type %in% celltype_plot_levels)

temp_data$cell_type <- factor(temp_data$cell_type, levels = celltype_plot_levels)

# Conditions factor levels
temp_data$condition <- factor(temp_data$condition, levels = rev(conditions_inf)) # Using rev() as in template for condition factor levels

condition_colors <- c('as4d'= '#DDD5F3', 'as6d'='#B19CD7', 'af4d'='#aee7f8', 'af6d'='#87cdf6')
condition_names <- c('as4d'= 'Asian 4D', 'as6d'= 'Asian 6D', 'af4d'= 'African 4D', 'af6d'= 'African 6D')

# ── Plot ──────────────────────────────────────────────────────────────────────
# Density of infected cell types per condition
p1 <- ggplot(temp_data, aes(y = cell_type, x = infected_cell_density, fill = condition)) + geom_bar(stat = "identity", position = 'dodge', color="black") + ylab("") +xlab('Infected cell density') +
  geom_errorbar(aes(xmin = infected_cell_density - sd/6, xmax = infected_cell_density + sd/6), position='dodge')  + ggtitle(NULL) + xlim(0, 50) +
  geom_text(aes(label = round(infected_cell_density), x = infected_cell_density + sd/6 + 2), vjust = 0.5, hjust = 0, size = 12, angle = 0, color = "red", position = position_dodge(width = 0.9)) +
  theme(panel.background = element_blank(),axis.text.x = element_text(size = 24), axis.text.y = element_text(size = 30), axis.title.y = element_blank(), legend.position = "none",text = element_text(size = 24)) +
  scale_fill_manual(values =condition_colors)
# ── Save ──────────────────────────────────────────────────────────────────────
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

ggsave(
  filename = paste0(output_dir_fig1, 'fig1I_infection_density_per_celltype.png'), # Updated filename and extension to .png
  plot     = p1,
  width = 8, height = 16,
  units = "in", dpi = 600, device = "png" # Changed device to "png"
)
cat("✓ Figure 1I saved as PNG\n")