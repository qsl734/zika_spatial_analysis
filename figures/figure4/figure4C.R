library(Seurat)
library(dplyr)
library(tidyr)
library(ggplot2)

# ── Load updated manuscript object ────────────────────────────────────────────
main_candidates <- c(
  "manuscript-figures/data/processed/manuscript_figure_data.rds",
  "data/manuscript_figure_data.rds"
)
main_path <- main_candidates[file.exists(main_candidates)][1]
if (is.na(main_path)) {
  stop("Could not find manuscript_figure_data.rds in manuscript-figures/data/processed/ or data/.")
}
data_obj <- readRDS(main_path)
temp_meta_v1_inf <- data_obj@meta.data

if (!"condition" %in% colnames(temp_meta_v1_inf)) {
  stop("Missing required metadata column: condition")
}

conditions <- c("m4d", "as4d", "as6d", "af4d", "af6d")
expected_cols <- c("norm_Inflammatory", "norm_Inflammatory_1", "norm_Stressed", "norm_Homeostatic", "norm_DAM")
if (!all(expected_cols %in% colnames(temp_meta_v1_inf))) {
  missing <- setdiff(expected_cols, colnames(temp_meta_v1_inf))
  stop(paste0("Missing expected density columns in manuscript metadata: ", paste(missing, collapse = ", ")))
}
last5 <- expected_cols

# Ensure all last 5 columns are numeric
for (col in last5) {
  temp_meta_v1_inf[[col]] <- as.numeric(temp_meta_v1_inf[[col]])
}

mean_df <- data.frame()
sd_df <- data.frame()

for (cond in conditions) {
  a_cond <- subset(temp_meta_v1_inf, condition %in% cond)
  if (nrow(a_cond) == 0) {
    next
  }

  a_cond_mean <- aggregate(a_cond[, last5, drop = FALSE], by = list(condition = a_cond$condition), FUN = mean, na.rm = TRUE)
  a_cond_sd <- aggregate(a_cond[, last5, drop = FALSE], by = list(condition = a_cond$condition), FUN = sd, na.rm = TRUE)

  mean_df <- bind_rows(mean_df, a_cond_mean)
  sd_df <- bind_rows(sd_df, a_cond_sd)
}

if (nrow(mean_df) == 0 || nrow(sd_df) == 0) {
  stop("No rows generated for condition-wise mean/sd summaries.")
}

condition_colors <- c("m4d" = "darkgreen", "as4d" = "#DDD5F3", "as6d" = "#B19CD7", "af4d" = "#aee7f8", "af6d" = "#87cdf6")
condition_names <- c("m4d" = "Mock", "as4d" = "Asian 4DPI", "as6d" = "Asian 6DPI", "af4d" = "African 4DPI", "af6d" = "African 6DPI")

mean_long <- mean_df %>%
  pivot_longer(cols = all_of(last5), names_to = "cell_type", values_to = "mean")

sd_long <- sd_df %>%
  pivot_longer(cols = all_of(last5), names_to = "cell_type", values_to = "sd")

plot_df <- left_join(mean_long, sd_long, by = c("condition", "cell_type")) %>%
  filter(condition %in% names(condition_colors))

plot_df$condition <- factor(plot_df$condition, levels = c("m4d", "as4d", "as6d", "af4d", "af6d"))
plot_df$cell_type <- factor(plot_df$cell_type, levels = c("norm_Inflammatory", "norm_DAM", "norm_Inflammatory_1", "norm_Stressed", "norm_Homeostatic"))

p1 <- ggplot(plot_df, aes(x = cell_type, y = mean, fill = condition)) +
  geom_bar(stat = "identity", position = position_dodge(), color = "black") +
  geom_errorbar(
    aes(ymin = mean - sd / 4, ymax = mean + sd / 4),
    position = position_dodge(0.9),
    width = 0.25
  ) +
  geom_text(
    aes(label = round(mean), y = mean + sd / 4),
    position = position_dodge(width = 0.9),
    vjust = -0.5,
    size = 5,
    color = "red"
  ) +
  scale_fill_manual(values = condition_colors, labels = condition_names) +
  scale_x_discrete(labels = function(x) gsub("^norm_", "", x)) +
  xlab("Cell Type") +
  ylab("Mean Density") +
  theme(
    panel.background = element_blank(),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    text = element_text(size = 14),
    legend.title = element_blank()
  )

fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig4C_density_of_microglia_subtypes_by_condition.png"),
  plot = p1,
  width = 8,
  height = 6,
  dpi = 600,
  units = "in",
  device = "png"
)

cat("Columns used (last5):\n")
print(last5)
cat("✓ Figure 4C saved\n")
