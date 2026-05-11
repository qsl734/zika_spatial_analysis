# Load necessary libraries
library(Seurat)
library(ggplot2)
library(dplyr)

# ── Load data ─────────────────────────────────────────────────────────────────
# Path to the processed data file, which is now correctly placed
processed_data_path <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/data/processed/manuscript_figure_data.rds"
object_1 <- readRDS(processed_data_path)

# ── Conditions & aesthetics ───────────────────────────────────────────────────
# Define the conditions of interest and their corresponding colors and display names
conditions_inf <- c('as4d', 'as6d', 'af4d', 'af6d')

condition_colors <- c(
  'as4d' = '#DDD5F3',
  'as6d' = '#B19CD7',
  'af4d' = '#aee7f8',
  'af6d' = '#87cdf6'
)

condition_names <- c(
  'as4d' = 'Asian 4D',
  'as6d' = 'Asian 6D',
  'af4d' = 'African 4D',
  'af6d' = 'African 6D'
)

# ── Prepare metadata ──────────────────────────────────────────────────────────
# Filter metadata for relevant conditions and rename 'overall_infection_density'
# Ensure 'condition' and 'overall_infection_density' columns exist in object_1@meta.data
temp_meta <- object_1@meta.data %>%
  filter(condition %in% conditions_inf) %>%
  rename(infection_density = overall_infection_density)

# ── Summarize: mean + sd per condition ───────────────────────────────────────
# Calculate mean and standard deviation of infection density for each condition
temp_summary <- temp_meta %>%
  group_by(condition) %>%
  summarise(
    mean_density = mean(infection_density, na.rm = TRUE),
    sd_density   = sd(infection_density,   na.rm = TRUE),
    .groups = "drop" # Drop grouping structure after summarization
  ) %>%
  mutate(condition = factor(condition, levels = rev(conditions_inf))) # Ensure correct order for plotting

# ── Plot ──────────────────────────────────────────────────────────────────────
p1 <- ggplot(temp_summary, aes(y = condition, x = mean_density, fill = condition)) +
  geom_bar(stat = "identity", color = "black") + # Create bar plot
  geom_errorbar( # Add error bars representing standard deviation
    aes(xmin = mean_density - sd_density / 4,
        xmax = mean_density + sd_density / 4),
    width = 0.3
  ) +
  geom_text( # Add text labels for mean density values
    aes(label = round(mean_density)),
    hjust  = -0.5,
    size   = 12,
    color  = "red"
  ) +
  scale_fill_manual(values = condition_colors) + # Apply custom colors
  scale_y_discrete(labels = condition_names) + # Apply custom labels for y-axis
  xlim(0, 100) + # Set x-axis limits
  labs(x = "Infected cell density", y = NULL) + # Set x-axis label, remove y-axis label
  theme(
    panel.background  = element_blank(), # Remove plot background
    panel.grid        = element_blank(), # Remove grid lines
    axis.line.x       = element_line(color = "black"), # Add x-axis line
    axis.ticks.y      = element_blank(), # Remove y-axis ticks
    axis.text.x       = element_text(size = 24), # Adjust x-axis text size
    axis.text.y       = element_text(size = 30), # Adjust y-axis text size
    axis.title.x      = element_text(size = 24), # Adjust x-axis title size
    text              = element_text(size = 24), # Adjust general text size
    legend.position   = "none" # Hide legend as colors are mapped directly
  )

# ── Save ──────────────────────────────────────────────────────────────────────
# Updated output directory to match the repository structure for Figure 1
output_dir_fig1 <- "/ix3/yufeihuang/hasib_ix3/zika/manuscript_codes/manuscript-figures/figures/figure1/output/"

ggsave(
  filename = paste0(output_dir_fig1, 'fig1E_infection_density_per_condition.png'), # Updated filename and extension to .png
  plot     = p1,
  width = 10, height = 6,
  units = "in", dpi = 600, device = "png"
)

cat("✓ Figure 1E saved as PNG\n")
