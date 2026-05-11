library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)
temp_meta_v1 <- query_obj_v1@meta.data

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
strain_colors <- c("Asian" = "purple", "African" = "#87cdf6")

required_cols <- c(
  "condition", "brain_name", "structure_id_v1", "total_Infected_cellnum", "total_cell_cellnum"
)
missing_cols <- setdiff(required_cols, colnames(temp_meta_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

micro_col <- if ("micro_cell_number" %in% colnames(temp_meta_v1)) {
  "micro_cell_number"
} else if ("micro_cellnumber" %in% colnames(temp_meta_v1)) {
  "micro_cellnumber"
} else {
  stop("Missing required microglia count column: expected `micro_cell_number` or `micro_cellnumber`.")
}

# ── Prepare infection ordering and strain labels ──────────────────────────────
temp_meta_v1 <- subset(temp_meta_v1, condition %in% conditions_inf)
temp_meta_v1$infection_percentage <- ifelse(
  temp_meta_v1$total_cell_cellnum > 0,
  (temp_meta_v1$total_Infected_cellnum / temp_meta_v1$total_cell_cellnum) * 100,
  NA_real_
)

average_group <- aggregate(infection_percentage ~ brain_name, data = temp_meta_v1, FUN = mean, na.rm = TRUE)
average_group <- average_group[order(average_group$infection_percentage), ]
average_group$time <- seq_len(nrow(average_group))

x_axis_labels <- setNames(average_group$time, average_group$infection_percentage)
x_axis_labels_subset <- x_axis_labels[seq(1, length(x_axis_labels), by = 2)]
x_percent_breaks <- as.numeric(names(x_axis_labels_subset))
x_percent_labels <- sprintf("%.1f", x_percent_breaks)

brain_dict <- setNames(average_group$infection_percentage, average_group$brain_name)
temp_meta_v1$brain_infection <- brain_dict[temp_meta_v1$brain_name]

temp_meta_v1$strain <- ifelse(grepl("^as", temp_meta_v1$brain_name), "Asian", ifelse(grepl("^af", temp_meta_v1$brain_name), "African", NA))

# Ratio metric requested: microglia count divided by total cell count.
temp_meta_v1$ratio <- temp_meta_v1[[micro_col]] / temp_meta_v1$total_cell_cellnum

# ── Helpers ───────────────────────────────────────────────────────────────────
fit_lm_stats <- function(df) {
  if (nrow(df) < 2 || length(unique(df$brain_infection)) < 2) {
    return(list(coef = NA_real_, se = NA_real_, p = NA_real_))
  }

  model <- lm(ratio ~ brain_infection, data = df)
  sm <- summary(model)$coefficients

  if (!"brain_infection" %in% rownames(sm)) {
    return(list(coef = NA_real_, se = NA_real_, p = NA_real_))
  }

  list(
    coef = unname(sm["brain_infection", "Estimate"]),
    se = unname(sm["brain_infection", "Std. Error"]),
    p = unname(sm["brain_infection", "Pr(>|t|)"])
  )
}

fmt_num <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.2f", x))
}

# ── Build one panel per structure ─────────────────────────────────────────────
all_structure_plots <- list()
plot_idx <- 1
global_ymin <- 0
global_ymax <- 0.75
global_yspan <- global_ymax - global_ymin

for (struc in structures_in_order) {
  print(struc)
  a_struc <- subset(
    temp_meta_v1,
    structure_id_v1 %in% struc & !is.na(brain_infection) & !is.na(ratio) & !is.na(strain) & is.finite(ratio)
  )

  if (nrow(a_struc) == 0) {
    next
  }

  asian <- subset(a_struc, strain %in% "Asian")
  african <- subset(a_struc, strain %in% "African")

  asian_stats <- fit_lm_stats(asian)
  african_stats <- fit_lm_stats(african)

  x_max <- max(a_struc$brain_infection, na.rm = TRUE)
  y_max <- global_ymax
  y_span <- global_yspan

  p1 <- ggplot(a_struc, aes(x = brain_infection, y = ratio, color = strain)) +
    geom_smooth(method = "lm", linewidth = 1.4, se = FALSE) +
    scale_color_manual(values = strain_colors, name = "Strain") +
    scale_x_continuous(
      breaks = x_percent_breaks,
      labels = x_percent_labels
    ) +
    annotate(
      "text",
      x = x_max,
      y = y_max - 0.05 * y_span,
      label = paste0("AS: coef.=", fmt_num(asian_stats$coef), ", S.E=", fmt_num(asian_stats$se), ", P=", fmt_num(asian_stats$p)),
      hjust = 1,
      vjust = 1,
      size = 4.2,
      color = "purple"
    ) +
    annotate(
      "text",
      x = x_max,
      y = y_max - 0.17 * y_span,
      label = paste0("AF: coef.=", fmt_num(african_stats$coef), ", S.E=", fmt_num(african_stats$se), ", P=", fmt_num(african_stats$p)),
      hjust = 1,
      vjust = 1,
      size = 4.2,
      color = "#87cdf6"
    ) +
    labs(
      title = structure_names[struc],
      x = "Brain infection (%)",
      y = "MG/Infection ratio"
    ) +
    coord_cartesian(ylim = c(global_ymin, global_ymax)) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
      legend.position = "none"
    )

  all_structure_plots[[plot_idx]] <- p1
  plot_idx <- plot_idx + 1
}

if (length(all_structure_plots) == 0) {
  stop("No structure panels generated for Figure 3D.")
}

# Combined large figure across all structures (2 x 5)
p_grid <- ggarrange(plotlist = all_structure_plots, nrow = 2, ncol = 5, common.legend = FALSE)

# One legend at bottom for strains
legend_df <- data.frame(strain = factor(c("Asian", "African"), levels = c("Asian", "African")), x = 1, y = 1)
legend_source <- ggplot(legend_df, aes(x = x, y = y, color = strain)) +
  geom_point(size = 4) +
  scale_color_manual(values = strain_colors, name = "Strain") +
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
  filename = paste0(fig_dir, "fig3D_trend_microglia_to_infection_ratio_all_structures.png"),
  plot = p_final,
  width = 22,
  height = 13,
  dpi = 600,
  units = "in",
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 3D combined figure saved\n")
