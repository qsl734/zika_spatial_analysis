library(Seurat)
library(ggplot2)
library(dplyr)
library(ggpubr)

# ── Load main data ────────────────────────────────────────────────────────────
processed_data_path <- "manuscript-figures/data/processed/manuscript_figure_data.rds"
query_obj_v1 <- readRDS(processed_data_path)

# ── Definitions from template ─────────────────────────────────────────────────
cell_type_short <- c("ex_ne", "in_ne", "micro", "oligo", "astro", "va_en", "va_le", "mural", "t_cells")
cell_type_display <- c(
  "ex_ne" = "Excitatory",
  "in_ne" = "Inhibitory",
  "micro" = "Microglia",
  "oligo" = "Oligodendrocytes",
  "astro" = "Astrocytes",
  "va_en" = "Vascular endothelial",
  "va_le" = "Vascular leptomeningeal",
  "mural" = "Mural",
  "t_cells" = "T cells"
)
structures <- c("4532", "6232", "10092", "5002", "312", "311", "5001", "10091", "6231", "4531")
structure_display <- c(
  "4532" = "SSP-R",
  "4531" = "SSp-L",
  "6232" = "CPu-R",
  "6231" = "CPu-L",
  "10092" = "CC-R",
  "10091" = "CC-L",
  "5002" = "MO-R",
  "5001" = "MO-L",
  "312" = "ACC-R",
  "311" = "ACC-L"
)
conditions_inf <- c("as4d", "as6d", "af4d", "af6d")

condition_colors <- c("as4d" = "#DDD5F3", "as6d" = "#B19CD7", "af4d" = "#aee7f8", "af6d" = "#87cdf6")
condition_names <- c("as4d" = "Asian 4 DPI", "as6d" = "Asian 6 DPI", "af4d" = "African 4 DPI", "af6d" = "African 6 DPI")

meta <- query_obj_v1@meta.data

# Validate required metadata columns
required_meta_cols <- c("condition", "structure_id_v1", "celltype")
missing_meta_cols <- setdiff(required_meta_cols, colnames(meta))
if (length(missing_meta_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", ")))
}

required_density_cols <- paste0("norm_", cell_type_short, "_Infected_cellnum")
missing_density_cols <- setdiff(required_density_cols, colnames(meta))
if (length(missing_density_cols) > 0) {
  stop(paste0("Missing required density columns: ", paste(missing_density_cols, collapse = ", ")))
}

# ── Aggregate mean/sd per structure x condition x celltype ───────────────────
temp_data <- data.frame()

for (struc in structures) {
  print(struc)
  temp_meta_v1 <- subset(meta, condition %in% conditions_inf & structure_id_v1 %in% struc)

  for (ctype in cell_type_short) {
    print(ctype)
    if (nrow(temp_meta_v1) > 100) {
      temp_meta_v1$celltype <- ifelse(temp_meta_v1$celltype %in% "T", "T_CELLS", temp_meta_v1$celltype)
      temp_meta_v1$density <- temp_meta_v1[, paste0("norm_", ctype, "_Infected_cellnum")]

      temp_meta_v2 <- temp_meta_v1
      temp_meta <- aggregate(density ~ condition, temp_meta_v2, FUN = mean)
      colnames(temp_meta) <- c("condition", "density")

      temp_meta_var <- aggregate(density ~ condition, temp_meta_v2, FUN = sd)
      temp_meta$sd <- temp_meta_var$density

      temp_meta$celltype <- ctype
      temp_meta$structure <- struc
      temp_meta$infection <- "all"

      temp_data <- rbind(temp_data, temp_meta)
    }
  }
}

if (nrow(temp_data) == 0) {
  stop("No rows were generated for plotting. Check filtering criteria and metadata columns.")
}

temp_data$structure <- factor(temp_data$structure, levels = structures)

# ── Plot grid: 9 cell types x 10 structures ───────────────────────────────────
all_plots <- list()
i <- 1

for (ctype in cell_type_short) {
  print(ctype)
  ylimit_data <- subset(temp_data, celltype %in% ctype)
  ylimit <- max(ylimit_data$density, na.rm = TRUE) + max(ylimit_data$sd, na.rm = TRUE) / 3
  row_first_structure <- structures[1]
  is_top_row <- identical(ctype, cell_type_short[1])

  for (struc in structures) {
    print(struc)
    a_temp_data <- subset(temp_data, structure %in% struc & celltype %in% ctype)
    a_temp_data$condition <- factor(a_temp_data$condition, levels = conditions_inf)

    p1 <- ggplot(a_temp_data, aes(y = density, x = condition, fill = condition)) +
      geom_bar(stat = "identity", position = "dodge", color = "black") +
      ylab("") +
      ylim(0, ylimit) +
      scale_fill_manual(values = condition_colors, labels = condition_names, name = "Condition") +
      geom_errorbar(aes(ymin = density - sd / 4, ymax = density + sd / 4), position = "dodge") +
      theme(
        legend.position = "none",
        panel.background = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.text.y = element_text(size = 24),
        axis.title.y = element_text(size = 20, angle = 90, face = "bold"),
        plot.title = element_text(size = 18, hjust = 0.5, face = "bold"),
        legend.title = element_text(size = 18),
        legend.text = element_text(size = 16)
      ) +
      geom_text(
        aes(label = round(density)),
        hjust = 0.5,
        vjust = -1.0,
        size = 8,
        angle = 0,
        color = "red",
        position = position_dodge(width = 0.9)
      )

    if (is_top_row) {
      p1 <- p1 + ggtitle(structure_display[struc])
    }

    if (struc == row_first_structure) {
      p1 <- p1 + ylab(cell_type_display[ctype])
    } else {
      p1 <- p1 + ylab("")
    }

    all_plots[[i]] <- p1
    i <- i + 1
  }
}

p_grid <- ggarrange(plotlist = all_plots, nrow = 9, ncol = 10, common.legend = FALSE)

# Explicit legend panel to guarantee condition legend visibility.
legend_source <- ggplot(
  subset(temp_data, celltype == cell_type_short[1] & structure == structures[1]),
  aes(x = condition, y = density, fill = condition)
) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = condition_colors, labels = condition_names, name = "Condition") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18)
  )

legend_plot <- ggpubr::get_legend(legend_source)
p2 <- ggarrange(p_grid, legend_plot, ncol = 1, heights = c(24, 1))

# ── Save output ───────────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure2/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig2S2_barplot_infected_celltype_densities_per_structure.png"),
  plot = p2,
  width = 28,
  height = 40,
  dpi = 600,
  device = "png",
  limitsize = FALSE
)

cat("✓ Figure 2S2 saved\n")
