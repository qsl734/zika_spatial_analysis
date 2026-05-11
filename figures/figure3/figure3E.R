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
condition_colors <- c("as4d" = "#DDD5F3", "as6d" = "#B19CD7", "af4d" = "#aee7f8", "af6d" = "#87cdf6")
condition_labels <- c("as4d" = "Asian 4D", "as6d" = "Asian 6D", "af4d" = "African 4D", "af6d" = "African 6D")

required_cols <- c(
  "condition", "brain_name", "structure_id_v1", "total_Infected_cellnum", "total_cell_cellnum", "norm_micro_cellnumber", "overall_infection_density"
)
missing_cols <- setdiff(required_cols, colnames(temp_meta_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# ── Prepare metadata ──────────────────────────────────────────────────────────
temp_meta_v1 <- subset(temp_meta_v1, condition %in% conditions_inf)

temp_meta_v1$infection_percentage <- ifelse(
  temp_meta_v1$total_cell_cellnum > 0,
  (temp_meta_v1$total_Infected_cellnum / temp_meta_v1$total_cell_cellnum) * 100,
  NA_real_
)

average_group <- aggregate(infection_percentage ~ brain_name, data = temp_meta_v1, FUN = mean, na.rm = TRUE)
average_group <- average_group[order(average_group$infection_percentage), ]

brain_dict <- setNames(average_group$infection_percentage, average_group$brain_name)
temp_meta_v1$brain_infection <- brain_dict[temp_meta_v1$brain_name]

temp_meta_v1$strain <- ifelse(grepl("^as", temp_meta_v1$brain_name), "Asian", ifelse(grepl("^af", temp_meta_v1$brain_name), "African", NA))
temp_meta_v1$condition <- factor(temp_meta_v1$condition, levels = conditions_inf)

# Shared axis ranges across all 10 panels
global_xmin <- min(temp_meta_v1$norm_micro_cellnumber, na.rm = TRUE)
global_xmax <- max(temp_meta_v1$norm_micro_cellnumber, na.rm = TRUE)
global_ymin <- min(temp_meta_v1$overall_infection_density, na.rm = TRUE)
global_ymax <- max(temp_meta_v1$overall_infection_density, na.rm = TRUE)
global_yspan <- max(1, global_ymax - global_ymin)

# ── Helpers ───────────────────────────────────────────────────────────────────
fit_condition_stats <- function(df) {
  if (nrow(df) < 2 || length(unique(df$norm_micro_cellnumber)) < 2) {
    return(c(coef = NA_real_, se = NA_real_, p = NA_real_))
  }

  model <- lm(overall_infection_density ~ norm_micro_cellnumber, data = df)
  sm <- summary(model)$coefficients

  if (!"norm_micro_cellnumber" %in% rownames(sm)) {
    return(c(coef = NA_real_, se = NA_real_, p = NA_real_))
  }

  c(
    coef = unname(sm["norm_micro_cellnumber", "Estimate"]),
    se = unname(sm["norm_micro_cellnumber", "Std. Error"]),
    p = unname(sm["norm_micro_cellnumber", "Pr(>|t|)"])
  )
}

fmt_num <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.2f", x))
}

# ── Build one panel per structure ─────────────────────────────────────────────
all_structure_plots <- list()
plot_idx <- 1

for (struc in structures_in_order) {
  print(struc)
  a_struc <- subset(
    temp_meta_v1,
    structure_id_v1 %in% struc &
      !is.na(norm_micro_cellnumber) &
      !is.na(overall_infection_density) &
      is.finite(norm_micro_cellnumber) &
      is.finite(overall_infection_density)
  )

  if (nrow(a_struc) == 0) {
    next
  }

  stats_rows <- lapply(conditions_inf, function(cond) {
    fit <- fit_condition_stats(subset(a_struc, condition %in% cond))
    data.frame(condition = cond, coef = fit["coef"], se = fit["se"], p = fit["p"], stringsAsFactors = FALSE)
  })
  ctype_df <- do.call(rbind, stats_rows)
  ctype_df$condition <- factor(ctype_df$condition, levels = conditions_inf)
  ctype_df <- ctype_df[order(ctype_df$condition), ]

  x_annot <- global_xmax
  y_positions <- seq(global_ymax - 0.05 * global_yspan, global_ymax - 0.29 * global_yspan, length.out = nrow(ctype_df))

  p1 <- ggplot(a_struc, aes(x = norm_micro_cellnumber, y = overall_infection_density, color = condition)) +
    geom_smooth(method = "lm", linewidth = 1.3, se = FALSE) +
    scale_color_manual(values = condition_colors, labels = condition_labels, name = "Condition") +
    coord_cartesian(xlim = c(global_xmin, global_xmax), ylim = c(global_ymin, global_ymax)) +
    labs(
      title = structure_names[struc],
      x = "MG cell density",
      y = "Infection density"
    ) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
      legend.position = "none"
    )

  for (i in seq_len(nrow(ctype_df))) {
    cond_i <- ctype_df$condition[i]
    p1 <- p1 + annotate(
      "text",
      x = x_annot,
      y = y_positions[i],
      label = paste0(
        toupper(sub("d$", "DPI", cond_i)), ": coef.=", fmt_num(ctype_df$coef[i]),
        ", S.E=", fmt_num(ctype_df$se[i]),
        ", P=", fmt_num(ctype_df$p[i])
      ),
      hjust = 1,
      vjust = 1,
      size = 3.8,
      color = condition_colors[[cond_i]]
    )
  }

  all_structure_plots[[plot_idx]] <- p1
  plot_idx <- plot_idx + 1
}

if (length(all_structure_plots) == 0) {
  stop("No structure panels generated for Figure 3E.")
}

# Combined large figure across all structures (2 x 5)
p_grid <- ggarrange(plotlist = all_structure_plots, nrow = 2, ncol = 5, common.legend = FALSE)

# One legend at bottom for conditions
legend_df <- data.frame(condition = factor(conditions_inf, levels = conditions_inf), x = 1, y = 1)
legend_source <- ggplot(legend_df, aes(x = x, y = y, color = condition)) +
  geom_point(size = 4) +
  scale_color_manual(values = condition_colors, labels = condition_labels, name = "Condition") +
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
  filename = paste0(fig_dir, "fig3E_trend_infection_vs_microglia_density_all_structures.png"),
  plot = p_final,
  width = 22,
  height = 13,
  dpi = 600,
  units = "in",
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 3E combined figure saved\n")
