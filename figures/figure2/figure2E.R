library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

meta <- query_obj_v1@meta.data

# ── Definitions from draft (completed structure mapping) ─────────────────────
structures_in_order <- c("4532", "6232", "10092", "5002", "312", "311", "5001", "10091", "6231", "4531")
structure_names <- c(
  "4532" = "SSp(R)",
  "6232" = "CPu(R)",
  "10092" = "CC(R)",
  "5002" = "MO(R)",
  "312" = "ACC(R)",
  "311" = "ACC(L)",
  "5001" = "MO(L)",
  "10091" = "CC(L)",
  "6231" = "CPu(L)",
  "4531" = "SSp(L)"
)

conditions_inf <- c("as4d", "as6d", "af4d", "af6d")
condition_colors <- c("as4d" = "#DDD5F3", "as6d" = "#B19CD7", "af4d" = "#aee7f8", "af6d" = "#87cdf6")

# Validate required metadata columns
required_cols <- c("structure_id_v1", "condition", "overall_infection_density")
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# ── Aggregate mean/sd infected density by structure x condition ──────────────
temp_data <- data.frame()
for (struc in rev(structures_in_order)) {
  print(struc)
  temp_meta_v1 <- subset(meta, structure_id_v1 %in% struc & condition %in% conditions_inf)
  if (nrow(temp_meta_v1) > 100) {
    temp_meta_infected <- aggregate(overall_infection_density ~ condition, temp_meta_v1, FUN = mean)
    colnames(temp_meta_infected) <- c("condition", "infection_density")

    temp_meta_var <- aggregate(overall_infection_density ~ condition, temp_meta_v1, FUN = sd)
    temp_meta_infected$sd <- temp_meta_var$overall_infection_density

    temp_meta_infected$structure <- struc
    temp_meta_infected$infection <- "infected"
    temp_data <- rbind(temp_data, temp_meta_infected)
  }
}

if (nrow(temp_data) == 0) {
  stop("No rows generated for Figure 2E. Check filters and metadata.")
}

temp_data$structure <- factor(temp_data$structure, levels = rev(structures_in_order))
temp_data$condition <- factor(temp_data$condition, levels = conditions_inf)

# ── Plot ──────────────────────────────────────────────────────────────────────
p2 <- ggplot(temp_data, aes(x = structure, y = infection_density, fill = condition)) +
  geom_bar(stat = "identity", position = "dodge", color = "black") +
  xlab("") +
  scale_fill_manual(values = condition_colors) +
  scale_x_discrete(labels = structure_names) +
  geom_text(
    aes(label = round(infection_density)),
    hjust = 0.5,
    vjust = -1.0,
    size = 6,
    angle = 0,
    color = "red",
    position = position_dodge(width = 0.9)
  ) +
  theme(
    panel.background = element_blank(),
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.ticks.x = element_blank(),
    axis.text.y = element_text(size = 24),
    axis.title.y = element_text(size = 24),
    legend.position = "none"
  ) +
  geom_errorbar(aes(ymin = infection_density - sd / 10, ymax = infection_density + sd / 10), position = "dodge") +
  ylim(0, max(temp_data$infection_density, na.rm = TRUE) + 20) +
  ylab("Infected Cell Density")

p1 <- ggarrange(p2, nrow = 1, ncol = 1, common.legend = FALSE)

# ── Save ──────────────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure2/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig2E_barplot_infected_cell_density_per_structure.png"),
  plot = p1,
  width = 12,
  height = 4,
  dpi = 600,
  device = "png"
)

cat("✓ Figure 2E saved\n")
