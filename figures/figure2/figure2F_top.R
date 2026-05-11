library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)
temp_meta_v1 <- query_obj_v1@meta.data

# ── Definitions from draft ────────────────────────────────────────────────────
cell_type_short <- c("ex_ne", "in_ne", "micro", "oligo", "astro")
column_names <- paste0(cell_type_short, "_cellnumber")
structures <- c("4532", "6232", "10092", "5002", "312", "311", "5001", "10091", "6231", "4531")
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

subtype_colors <- c(
  "astro" = "#780560",
  "oligo" = "#e66948",
  "micro" = "#e33e0c",
  "in_ne" = "#A5AA37",
  "ex_ne" = "#400575"
)

# Validate required columns
required_cols <- c("brain_name", "structure_id_v1", "total_Infected_cellnum", "total_cell_cellnum")
required_cols <- c(required_cols, paste0(cell_type_short, "_Infected_cellnum"), paste0(cell_type_short, "_cellnumber"))
missing_cols <- setdiff(required_cols, colnames(temp_meta_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# ── Prepare brain-level infection ordering ────────────────────────────────────
temp_meta_v1$infection_percentage <- ifelse(
  temp_meta_v1$total_cell_cellnum > 0,
  (temp_meta_v1$total_Infected_cellnum / temp_meta_v1$total_cell_cellnum) * 100,
  NA_real_
)

average_group <- aggregate(infection_percentage ~ brain_name, data = temp_meta_v1, FUN = mean, na.rm = TRUE)
average_group <- average_group[order(average_group$infection_percentage), ]
brain_dict <- setNames(average_group$infection_percentage, average_group$brain_name)

temp_meta_v1$brain_infection <- brain_dict[temp_meta_v1$brain_name]

# ── Build one panel per structure ─────────────────────────────────────────────
all_plots <- list()
plot_idx <- 1

for (struc in structures) {
  print(struc)
  all_data <- data.frame()

  for (ctype in cell_type_short) {
    a_structure <- subset(temp_meta_v1, structure_id_v1 %in% struc & infection_percentage >= 1)
    if (nrow(a_structure) == 0) {
      next
    }

    a_structure_non_zero <- a_structure[
      apply(a_structure[, column_names, drop = FALSE], 1, function(x) all(x >= 5)),
    ]
    if (nrow(a_structure_non_zero) == 0) {
      next
    }

    ctype_infected_col <- paste0(ctype, "_Infected_cellnum")
    ctype_total_col <- paste0(ctype, "_cellnumber")

    normalized_infection <- ifelse(
      a_structure_non_zero[[ctype_total_col]] > 0,
      (a_structure_non_zero[[ctype_infected_col]] / a_structure_non_zero[[ctype_total_col]]) * 100,
      NA_real_
    )

    a_structure_ctypes <- data.frame(
      normalized_infection = normalized_infection,
      brain_infection = a_structure_non_zero$brain_infection,
      celltype = ctype
    )
    a_structure_ctypes <- a_structure_ctypes[!is.na(a_structure_ctypes$normalized_infection) & !is.na(a_structure_ctypes$brain_infection), ]
    all_data <- rbind(all_data, a_structure_ctypes)
  }

  p1 <- ggplot(all_data, aes(x = brain_infection, y = normalized_infection, color = celltype)) +
    geom_smooth(method = "gam", formula = y ~ s(x, k = 3), size = 1.2, se = FALSE) +
    scale_color_manual(values = subtype_colors, name = "Cell Type") +
    ylim(0, 100) +
    labs(
      title = structure_names[struc],
      x = "Brain Infection (%)",
      y = "Normalized Infection (%)"
    ) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
      legend.position = "none"
    )

  all_plots[[plot_idx]] <- p1
  plot_idx <- plot_idx + 1
}

if (length(all_plots) == 0) {
  stop("No panels were generated for Figure 1F top. Check filtering thresholds.")
}

# Combine 10 structure panels into one figure
p_grid <- ggarrange(plotlist = all_plots, nrow = 2, ncol = 5, common.legend = FALSE)

# One global legend at the bottom
legend_df <- data.frame(
  celltype = factor(cell_type_short, levels = cell_type_short),
  x = 1,
  y = 1
)
legend_source <- ggplot(legend_df, aes(x = x, y = y, color = celltype)) +
  geom_point(size = 4) +
  scale_color_manual(values = subtype_colors, name = "Cell Type") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 14, face = "bold"),
    legend.text = element_text(size = 12)
  )
legend_plot <- ggpubr::get_legend(legend_source)

p_final <- ggarrange(p_grid, legend_plot, ncol = 1, heights = c(18, 1))

# ── Save output ───────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure2/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig2F_top_normalized_infection_density_trend_all_structures.png"),
  plot = p_final,
  width = 20,
  height = 10,
  dpi = 600,
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 2F top saved\n")
