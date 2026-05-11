library(Seurat)
library(ggplot2)
library(ggpubr)

# ── Load main metadata ────────────────────────────────────────────────────────
main_candidates <- c(
  "manuscript-figures/data/processed/manuscript_figure_data.rds",
  "data/manuscript_figure_data.rds"
)
main_path <- main_candidates[file.exists(main_candidates)][1]
if (is.na(main_path)) {
  stop("Could not find manuscript_figure_data.rds in manuscript-figures/data/processed/ or data/.")
}
query_obj_v1 <- readRDS(main_path)

structures <- c("4532", "6232", "10092", "5002", "312", "311", "5001", "10091", "6231", "4531")
structure_colors <- c(
  "Somatosensory(R)" = "#3CB371",
  "Cuadoputamen(R)" = "#DAA520",
  "Corpus Callosum(R)" = "#4169E1",
  "Motor Area(R)" = "#800080",
  "Motor Area(L)" = "#800080",
  "Anterior Cingulate(R)" = "#6A5ACD",
  "Anterior Cingulate(L)" = "#6A5ACD",
  "Corpus Callosum(L)" = "#4169E1",
  "Cuadoputamen(L)" = "#DAA520",
  "Somatosensory(L)" = "#3CB371"
)

structure_names <- c(
  "4532" = "Somatosensory(R)",
  "6232" = "Cuadoputamen(R)",
  "10092" = "Corpus Callosum(R)",
  "5002" = "Motor Area(R)",
  "5001" = "Motor Area(L)",
  "312" = "Anterior Cingulate(R)",
  "311" = "Anterior Cingulate(L)",
  "10091" = "Corpus Callosum(L)",
  "6231" = "Cuadoputamen(L)",
  "4531" = "Somatosensory(L)"
)
structure_names_v1 <- setNames(structure_names, structures)
structure_base_names <- c(
  "Somatosensory",
  "Cuadoputamen",
  "Corpus Callosum",
  "Motor Area",
  "Anterior Cingulate"
)
structure_base_colors <- c(
  "Somatosensory" = "#3CB371",
  "Cuadoputamen" = "#DAA520",
  "Corpus Callosum" = "#4169E1",
  "Motor Area" = "#800080",
  "Anterior Cingulate" = "#6A5ACD"
)

niche_dict <- setNames(
  c("Low.Inf-High.Micro", "High.Inf-High.Micro", "High.Inf-Low.Micro", "Low.Inf-Low.Micro"),
  c("Low-High", "High-High", "High-Low", "Low-Low")
)

temp_meta_v1 <- query_obj_v1@meta.data
temp_meta_v1$strain <- temp_meta_v1$brain_name
temp_meta_v1$strain[grep("^as", temp_meta_v1$strain)] <- "Asian"
temp_meta_v1$strain[grep("^af", temp_meta_v1$strain)] <- "African"

temp_meta_v2 <- subset(temp_meta_v1, infection_microglia %in% c("Low-High", "High-High", "High-Low", "Low-Low"))

percentage_condition_v1 <- data.frame()

for (struc in structures) {
  for (cond in c("Asian", "African")) {
    print(struc)
    print(cond)
    temp_meta_v3 <- subset(temp_meta_v2, structure_id_v1 %in% struc & strain %in% cond)
    table_counts <- table(temp_meta_v3$structure_id_v1, temp_meta_v3$infection_microglia)
    percentage_table <- prop.table(table_counts, 1) * 100
    percentage_condition <- as.data.frame(as.table(percentage_table))
    colnames(percentage_condition) <- c("structure", "niche", "percentage")
    percentage_condition$condition <- cond
    percentage_condition_v1 <- rbind(percentage_condition_v1, percentage_condition)
  }
}

percentage_condition_v1$structure <- as.character(percentage_condition_v1$structure)
percentage_condition_v1$structure <- structure_names_v1[percentage_condition_v1$structure]
percentage_condition_v1$niche <- as.character(percentage_condition_v1$niche)
percentage_condition_v1$niche <- niche_dict[percentage_condition_v1$niche]
percentage_condition_v1$hemi <- ifelse(grepl("\\(R\\)$", percentage_condition_v1$structure), "R", "L")
percentage_condition_v1$structure_base <- sub("\\(R\\)$|\\(L\\)$", "", percentage_condition_v1$structure)

all_plots <- list()
ii <- 1
for (nich in c("Low.Inf-High.Micro")) {
  a_cond <- subset(percentage_condition_v1, niche %in% nich)
  a_cond <- a_cond[order(-a_cond$percentage), ]
  a_cond$condition <- factor(a_cond$condition, levels = rev(c("Asian", "African")))
  a_cond$structure <- factor(a_cond$structure, levels = rev(unique(a_cond$structure)))
  a_cond$structure_base <- factor(a_cond$structure_base, levels = structure_base_names)
  a_cond$x_hemi <- 0.3

  p1 <- ggplot(a_cond, aes(y = condition, x = percentage, fill = structure_base, group = structure)) +
    geom_bar(position = "dodge", stat = "identity") +
    geom_text(aes(label = round(percentage, 1)), position = position_dodge(width = 0.9), hjust = -0.3, size = 8) +
    geom_text(aes(x = x_hemi, label = hemi), position = position_dodge(width = 0.9), hjust = 1, size = 6, color = "black") +
    scale_fill_manual(values = structure_base_colors, name = "Structure") +
    xlim(0, 65) +
    ggtitle(nich) +
    xlab("Percentages") +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 24),
      axis.title.x = element_text(size = 24),
      axis.title.y = element_blank(),
      text = element_text(size = 24)
    )

  all_plots[[ii]] <- p1
  ii <- ii + 1
}

p2 <- ggarrange(plotlist = all_plots, nrow = 1, ncol = 1, common.legend = FALSE)
fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}
ggsave(
  paste0(fig_dir, "fig4G_percentages_of_infection_micro_niche_in_structures.png"),
  plot = p2,
  width = 10,
  height = 8,
  dpi = 600,
  units = "in",
  device = "png"
)
