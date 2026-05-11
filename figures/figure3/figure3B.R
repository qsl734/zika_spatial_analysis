library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)
meta <- query_obj_v1@meta.data

# ── Definitions ───────────────────────────────────────────────────────────────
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
condition_names <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI"
)

group_color <- c("infected" = "red", "microglia" = "#99D973")

# Validate required columns
required_cols <- c("condition", "structure_id_v1", "norm_micro_cellnumber", "overall_infection_density")
missing_cols <- setdiff(required_cols, colnames(meta))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# ── Build per-structure summaries ─────────────────────────────────────────────
all_structure_plots <- list()
plot_idx <- 1

for (struc in structures_in_order) {
  print(struc)
  temp_meta_v1 <- subset(meta, condition %in% conditions_inf & structure_id_v1 %in% struc)

  if (nrow(temp_meta_v1) == 0) {
    next
  }

  # Microglia density summary
  temp_meta_microglia <- aggregate(norm_micro_cellnumber ~ condition, temp_meta_v1, FUN = mean)
  colnames(temp_meta_microglia) <- c("condition", "density")
  temp_meta_var <- aggregate(norm_micro_cellnumber ~ condition, temp_meta_v1, FUN = sd)
  temp_meta_microglia$sd <- temp_meta_var$norm_micro_cellnumber
  temp_meta_microglia$structure <- struc
  temp_meta_microglia$group <- "microglia"

  # Infected density summary
  temp_meta_infected <- aggregate(overall_infection_density ~ condition, temp_meta_v1, FUN = mean)
  colnames(temp_meta_infected) <- c("condition", "density")
  temp_meta_var2 <- aggregate(overall_infection_density ~ condition, temp_meta_v1, FUN = sd)
  temp_meta_infected$sd <- temp_meta_var2$overall_infection_density
  temp_meta_infected$structure <- struc
  temp_meta_infected$group <- "infected"

  temp_data <- rbind(temp_meta_infected, temp_meta_microglia)
  temp_data$condition <- factor(temp_data$condition, levels = rev(conditions_inf))
  temp_data$group <- factor(temp_data$group, levels = c("infected", "microglia"))

  p2 <- ggplot(temp_data, aes(y = condition, x = density, fill = group)) +
    geom_bar(stat = "identity", position = "dodge", color = "black") +
    geom_errorbar(aes(xmin = density - sd / 4, xmax = density + sd / 4), position = "dodge") +
    geom_text(
      aes(label = round(density)),
      vjust = 0.5,
      hjust = -1.0,
      size = 6,
      angle = 0,
      color = "orange",
      position = position_dodge(width = 0.9)
    ) +
    scale_fill_manual(values = group_color, name = "Group") +
    scale_y_discrete(labels = condition_names) +
    xlim(0, 105) +
    labs(title = structure_names[struc], x = "Density", y = NULL) +
    theme(
      panel.background = element_blank(),
      axis.text.y = element_text(size = 18),
      axis.text.x = element_text(size = 16),
      axis.title.x = element_text(size = 16),
      axis.title.y = element_blank(),
      plot.title = element_text(size = 16, hjust = 0.5, face = "bold"),
      legend.position = "none",
      text = element_text(size = 16)
    )

  all_structure_plots[[plot_idx]] <- p2
  plot_idx <- plot_idx + 1
}

if (length(all_structure_plots) == 0) {
  stop("No structure panels generated for Figure 3B.")
}

# Combined large figure across all structures (2 x 5)
p_grid <- ggarrange(plotlist = all_structure_plots, nrow = 2, ncol = 5, common.legend = FALSE)

# One legend at bottom for infected vs microglia
legend_df <- data.frame(group = factor(c("infected", "microglia"), levels = c("infected", "microglia")), x = 1, y = 1)
legend_source <- ggplot(legend_df, aes(x = x, y = y, fill = group)) +
  geom_col() +
  scale_fill_manual(values = group_color, name = "Group") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12)
  )
legend_plot <- ggpubr::get_legend(legend_source)

p_final <- ggarrange(p_grid, legend_plot, ncol = 1, heights = c(20, 1))

# ── Save ──────────────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure3/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig3B_barplot_microglia_and_infected_cell_density_all_structures.png"),
  plot = p_final,
  width = 22,
  height = 13,
  dpi = 600,
  units = "in",
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 3B combined figure saved\n")
