library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)

# ── Load microglia subtype object ─────────────────────────────────────────────
micro_candidates <- c(
  "manuscript-figures/data/processed/microglia_subtypes.rds",
  "data/microglia_subtypes.rds"
)
micro_path <- micro_candidates[file.exists(micro_candidates)][1]
if (is.na(micro_path)) {
  stop("Could not find microglia_subtypes.rds in manuscript-figures/data/processed/ or data/.")
}
query_sample <- readRDS(micro_path)
subsampled_cells_v1 <- query_sample@meta.data

required_cols <- c("condition", "micro_subtype", "infection_microglia")
missing_cols <- setdiff(required_cols, colnames(subsampled_cells_v1))
if (length(missing_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
}

conditions <- c("as6d", "af6d")
structures <- c("Low-High", "High-High", "High-Low", "Low-Low")
structures_colors <- c("Low-High" = "orange", "High-High" = "red", "High-Low" = "purple", "Low-Low" = "blue")
subtype_order <- c("Inflammatory(C0)", "DAM(C1)", "Stressed(C2)", "Inflammatory_1(C3)", "Homeostatic(C4)")
niche_labels <- c(
  "Low-High" = "Low infection - High microglia",
  "High-High" = "High infection - High microglia",
  "High-Low" = "High infection - Low microglia",
  "Low-Low" = "Low infection - Low microglia"
)

subsampled_cells_v1 <- subset(subsampled_cells_v1, condition %in% conditions)

all_percentages <- data.frame()
for (nich in c("Inflammatory(C0)", "DAM(C1)", "Inflammatory_1(C3)", "Stressed(C2)", "Homeostatic(C4)")) {
  cat("Processing subtype:", nich, "\n")
  a_cond <- subset(subsampled_cells_v1, micro_subtype %in% nich)

  if (nrow(a_cond) == 0) {
    next
  }

  table_counts <- data.frame(table(a_cond$infection_microglia), stringsAsFactors = FALSE)
  colnames(table_counts) <- c("Var1", "Freq")
  table_counts$Percentage <- (table_counts$Freq / sum(table_counts$Freq)) * 100
  table_counts$niche <- nich
  all_percentages <- rbind(all_percentages, table_counts)
}

if (nrow(all_percentages) == 0) {
  stop("No percentage rows generated for Figure 4E.")
}

all_percentages <- subset(all_percentages, Var1 %in% structures)

all_percentages$Var1 <- factor(all_percentages$Var1, levels = structures)
all_percentages$niche <- factor(all_percentages$niche, levels = subtype_order)

p2 <- ggplot(all_percentages, aes(x = niche, y = Percentage, fill = Var1)) +
  geom_bar(position = position_dodge(width = 0.9), stat = "identity", color = "black") +
  scale_fill_manual(values = structures_colors, labels = niche_labels, name = "Niche") +
  ylim(0, 60) +
  geom_text(
    aes(label = round(Percentage, 1)),
    position = position_dodge(width = 0.9),
    vjust = -0.5,
    size = 3
  ) +
  xlab("Microglia Subtype") +
  ylab("Percentage") +
  theme(
    panel.background = element_blank(),
    axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    legend.position = "right",
    legend.title = element_text(size = 12, face = "bold"),
    legend.text = element_text(size = 10)
  )

fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

ggsave(
  filename = paste0(fig_dir, "fig4E_percentages_of_microglia_subtypes_in_clearing_regions.png"),
  plot = p2,
  width = 10,
  height = 6,
  dpi = 600,
  units = "in",
  device = "png"
)

cat("✓ Figure 4E saved\n")
