library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load data ─────────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)
temp_meta_v1 <- query_obj_v1@meta.data

# ── Definitions from updated draft ────────────────────────────────────────────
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
conditions <- c("as4d", "as6d", "af4d", "af6d")
condition_names <- c(
  "as4d" = "Asian 4 DPI",
  "as6d" = "Asian 6 DPI",
  "af4d" = "African 4 DPI",
  "af6d" = "African 6 DPI"
)

subtype_colors <- c(
  "astro" = "#780560",
  "oligo" = "#e66948",
  "micro" = "#e33e0c",
  "in_ne" = "#A5AA37",
  "ex_ne" = "#400575",
  "total" = "red"
)

# Validate required columns
required_cols <- c("condition", "structure_id_v1", "total_Infected_cellnum", "total_cell_cellnum")
required_cols <- c(
  required_cols,
  paste0(cell_type_short, "_Infected_cellnum"),
  paste0(cell_type_short, "_cellnumber")
)
missing_cols <- setdiff(required_cols, colnames(temp_meta_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

# Overall infection percentage (total)
temp_meta_v1$infection_percentage <- ifelse(
  temp_meta_v1$total_cell_cellnum > 0,
  (temp_meta_v1$total_Infected_cellnum / temp_meta_v1$total_cell_cellnum) * 100,
  NA_real_
)

# ── Aggregate normalized infection by structure x condition x celltype ───────
all_average_change <- data.frame()

for (struc in structures) {
  print(struc)
  for (cond in conditions) {
    print(cond)

    a_structure <- subset(
      temp_meta_v1,
      condition %in% cond & structure_id_v1 %in% struc & infection_percentage >= 1
    )

    if (nrow(a_structure) == 0) {
      next
    }

    a_structure_non_zero <- a_structure[
      apply(a_structure[, column_names, drop = FALSE], 1, function(x) all(x >= 5)),
    ]

    if (nrow(a_structure_non_zero) == 0) {
      next
    }

    # Total row
    all_average_change <- rbind(
      all_average_change,
      data.frame(
        structure = struc,
        condition = cond,
        celltype = "total",
        normalized_infection = mean(a_structure_non_zero$infection_percentage, na.rm = TRUE),
        sd = sd(a_structure_non_zero$infection_percentage, na.rm = TRUE)
      )
    )

    # Per-celltype rows
    for (ctype in cell_type_short) {
      infected_col <- paste0(ctype, "_Infected_cellnum")
      total_col <- paste0(ctype, "_cellnumber")

      normalized_infection <- ifelse(
        a_structure_non_zero[[total_col]] > 0,
        (a_structure_non_zero[[infected_col]] / a_structure_non_zero[[total_col]]) * 100,
        NA_real_
      )

      all_average_change <- rbind(
        all_average_change,
        data.frame(
          structure = struc,
          condition = cond,
          celltype = ctype,
          normalized_infection = mean(normalized_infection, na.rm = TRUE),
          sd = sd(normalized_infection, na.rm = TRUE)
        )
      )
    }
  }
}

if (nrow(all_average_change) == 0) {
  stop("No rows generated for Figure 2F bottom. Check filtering thresholds and metadata.")
}

all_average_change$condition <- factor(all_average_change$condition, levels = conditions)
all_average_change$structure <- factor(all_average_change$structure, levels = structures)
all_average_change$celltype <- factor(all_average_change$celltype, levels = c("total", cell_type_short))

y_max <- max(all_average_change$normalized_infection + all_average_change$sd, na.rm = TRUE)
y_max <- max(150, y_max + 10)

# ── One combined figure across all structures (4 conditions x 10 structures) ─
all_plots <- list()
ii <- 1
for (cond in conditions) {
  is_top_row <- identical(cond, conditions[1])
  for (struc in rev(structures)) {
    a_cond <- subset(all_average_change, condition %in% cond & structure %in% struc)
    is_leftmost_col <- identical(struc, rev(structures)[1])

    p3 <- ggplot(a_cond, aes(x = celltype, y = normalized_infection, fill = celltype)) +
      geom_bar(stat = "identity", position = "dodge", color = "black") +
      geom_errorbar(aes(ymin = normalized_infection - sd / 6, ymax = normalized_infection + sd / 6), position = "dodge") +
      geom_text(
        aes(label = round(normalized_infection)),
        hjust = 0.5,
        vjust = -1,
        size = 4,
        angle = 0,
        color = "red",
        position = position_dodge(width = 0.9)
      ) +
      scale_fill_manual(values = subtype_colors) +
      ylim(0, y_max) +
      ylab("Normalized Infected Cell Density") +
      xlab("") +
      theme(
        panel.background = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = "none",
        plot.title = element_text(size = 14, hjust = 0.5, face = "bold")
      )

    if (is_leftmost_col) {
      p3 <- p3 + theme(axis.text.y = element_text(size = 16))
    } else {
      p3 <- p3 + theme(axis.text.y = element_blank())
    }

    if (is_top_row) {
      p3 <- p3 + ggtitle(structure_names[struc])
    }
    if (is_leftmost_col) {
      p3 <- p3 + ylab(condition_names[cond])
    }

    all_plots[[ii]] <- p3
    ii <- ii + 1
  }
}

p_grid <- ggarrange(plotlist = all_plots, nrow = 4, ncol = 10, common.legend = FALSE)

# Single legend panel at the bottom (shown once for the whole figure).
legend_df <- data.frame(
  celltype = factor(c("total", cell_type_short), levels = c("total", cell_type_short)),
  value = 1
)
legend_source <- ggplot(legend_df, aes(x = celltype, y = value, fill = celltype)) +
  geom_col() +
  scale_fill_manual(values = subtype_colors, name = "Cell Type") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 18, face = "bold"),
    legend.text = element_text(size = 14)
  )
legend_plot <- ggpubr::get_legend(legend_source)

p_final <- ggarrange(p_grid, legend_plot, ncol = 1, heights = c(24, 1))

# ── Save output ───────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure2/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig2F_bottom_barplot_normalized_infection_density_all_structures.png"),
  plot = p_final,
  width = 24,
  height = 16,
  dpi = 600,
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 2F bottom saved\n")
