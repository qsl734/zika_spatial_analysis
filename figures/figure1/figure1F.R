# Load necessary libraries
library(Seurat)
library(ggplot2)
library(dplyr)

# ── Definitions ───────────────────────────────────────────────────────────────
# Short names for cell types used to construct metadata column names
cell_type_short <- c('ex_ne', 'in_ne', 'micro', 'oligo', 'astro', 'va_en', 'va_le', 'mural', 't_cells')

# Define the conditions to be plotted and used for filtering
conditions_to_plot <- c('m4d','as4d','as6d','af4d','af6d') # Updated to include 'm4d'

# Mapping from short cell type names to full display names for plotting
celltype_dict <- c(
  'ex_ne'   = 'Excitatory(EN)',
  'in_ne'   = 'Inhibitory(IN)',
  'micro'   = 'Microglia(MG)',
  'oligo'   = 'Oligodendrocytes(OL)',
  'astro'   = 'Astrocytes(AC)',
  'va_en'   = 'Vascular endothelial(VECs)',
  'va_le'   = 'Vascular leptomeningeal(VLMC)',
  'mural'   = 'Mural',
  't_cells' = 'T cells'
)

# Levels for cell types, ordered as specified by the user for the y-axis (bottom to top)
# Now reversed as per user request
celltype_levels <- rev(c(
  'Excitatory(EN)', 'Microglia(MG)', 'Oligodendrocytes(OL)',
  'Inhibitory(IN)', 'Astrocytes(AC)', 'Vascular endothelial(VECs)',
  'T cells', 'Vascular leptomeningeal(VLMC)', 'Mural'
))

# Levels for conditions, ordered for plotting based on the filtered set
# Now reversed as per user request
condition_levels <- rev(conditions_to_plot)

# Colors for the conditions (including 'm4d' for comprehensive mapping)
condition_colors <- c(
  'm4d'  = 'darkgreen', # Added 'm4d' for comprehensive mapping
  'as4d' = '#DDD5F3',
  'as6d' = '#B19CD7',
  'af4d' = '#aee7f8',
  'af6d' = '#87cdf6'
)

# Display names for the conditions (including 'm4d' for comprehensive mapping)
condition_names <- c(
  'm4d'  = 'Mock', # Added 'm4d' as 'Mock' for comprehensive mapping
  'as4d' = 'Asian 4D',
  'as6d' = 'Asian 6D',
  'af4d' = 'African 4D',
  'af6d' = 'African 6D'
)

# ── Load data ─────────────────────────────────────────────────────────────────
# Path to the processed data file
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
object_1 <- readRDS(processed_data_path)

# ── Prepare metadata (filter once outside loop) ───────────────────────────────
# Filter metadata for cells where 'brain_sample_selected' is TRUE AND
# for the specified conditions.
# This step assumes 'condition', 'overall_infection_density', and 'brain_sample_selected' columns exist.
if (!"condition" %in% colnames(object_1@meta.data)) {
  stop("Metadata column 'condition' not found. Please ensure it exists.")
}
if (!"overall_infection_density" %in% colnames(object_1@meta.data)) {
  stop("Metadata column 'overall_infection_density' not found. Please ensure it exists.")
}
if (!"brain_sample_selected" %in% colnames(object_1@meta.data)) {
  stop("Metadata column 'brain_sample_selected' not found. Please ensure it exists.")
}

meta_filtered <- object_1@meta.data %>%
  filter(brain_sample_selected == TRUE & condition %in% conditions_to_plot) %>%
  rename(infection_density = overall_infection_density)

# ── Summarize per cell type ───────────────────────────────────────────────────
# This section iterates through each short cell type name to calculate density metrics.
# It checks if the corresponding 'norm_<ctype>_cellnumber' column exists.
# If a column is missing, a warning will be issued, and that cell type's data will be skipped for plotting.
temp_data <- lapply(cell_type_short, function(ctype) {
  col <- paste0('norm_', ctype, '_cellnumber')
  
  # Check if the column exists in the metadata
  if (!col %in% colnames(meta_filtered)) {
    warning("Column '", col, "' not found in metadata. Skipping this cell type for plotting.")
    return(NULL) # Return NULL if the column doesn't exist
  }
  
  df <- meta_filtered %>%
    mutate(density = .data[[col]]) %>% # Use the dynamically created column name
    group_by(condition) %>%
    summarise(
      mean_density = mean(density, na.rm = TRUE),
      sd_density   = sd(density,   na.rm = TRUE),
      n            = n(), # Count of cells in group
      .groups = "drop" # Drop grouping structure after summarization
    ) %>%
    filter(n > 100) %>% # Filter out cell types with fewer than 100 cells (to avoid noisy data)
    mutate(celltype = ctype) # Add the short celltype name
  
  if (nrow(df) == 0) {
    # If no data remains after filtering, return NULL
    return(NULL)
  }
  df # Return the summarized data frame
}) %>%
  bind_rows() %>% # Combine all results from lapply into a single dataframe
  mutate(
    # Map short cell type names to display names and set factor levels for the specified order
    cell_type = factor(celltype_dict[celltype], levels = celltype_levels),
    # Factor the condition column to ensure consistent plotting order
    condition = factor(condition, levels = condition_levels)
  )

# ── Plot ──────────────────────────────────────────────────────────────────────
p1 <- ggplot(temp_data, aes(y = cell_type, x = mean_density, fill = condition)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.9), color = "black") + # Create grouped bar plot
  geom_errorbar( # Add error bars representing standard deviation
    aes(xmin = mean_density - sd_density / 6, # Adjust error bar width calculation
        xmax = mean_density + sd_density / 6),
    position = position_dodge(width = 0.9), # Align error bars with bars
    width = 0.3
  ) +
  geom_text( # Add text labels for mean density values
    aes(label = round(mean_density)),
    hjust    = -0.3, # Position text slightly to the right of the bar
    size     = 10,
    color    = "red",
    position = position_dodge(width = 0.9) # Align text with bars
  ) +
  scale_fill_manual(values = condition_colors) + # Apply custom colors for conditions
  scale_y_discrete(labels = condition_names) + # Apply custom labels for y-axis
  xlim(0, 55) + # Set x-axis limits
  labs(x = "Cell density", y = NULL) + # Set x-axis label, remove y-axis label
  theme(
    panel.background = element_blank(), # Remove plot background
    panel.grid       = element_blank(), # Remove grid lines
    axis.line.x      = element_line(color = "black"), # Add x-axis line
    axis.ticks.y     = element_blank(), # Remove y-axis ticks
    axis.text.x      = element_blank(), # Hide x-axis text labels (as labels are on bars)
    axis.text.y      = element_text(size = 24), # Adjust y-axis text size
    axis.title.x     = element_text(size = 24), # Adjust x-axis title size
    text             = element_text(size = 24), # Adjust general text size
    legend.position  = "none" # Hide legend as colors are mapped directly to bars
  )

# ── Save ──────────────────────────────────────────────────────────────────────
# Updated output directory to match the repository structure for Figure 1
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

# Save Figure 1F as a PNG file
ggsave(
  filename = paste0(output_dir_fig1, 'fig1F_cell_density_per_celltype.png'), # Updated filename and extension to .png
  plot     = p1,
  width = 8, height = 16,
  units = "in", dpi = 600, device = "png" # Changed device to "png"
)
cat("✓ Figure 1F saved as PNG\n")