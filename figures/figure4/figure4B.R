library(Seurat)
library(ggplot2)
library(dplyr)

# ── Load data ─────────────────────────────────────────────────────────────────
# ISS object: provides the microglia cells and gene expression for the dot plot
iss_candidates <- c(
  "manuscript-figures/data/processed/manuscript_figure_imputed_data.rds",
  "data/manuscript_figure_imputed_data.rds"
)
iss_path <- iss_candidates[file.exists(iss_candidates)][1]
if (is.na(iss_path)) {
  stop("Could not find manuscript_figure_imputed_data.rds in manuscript-figures/data/processed/ or data/.")
}
query_inmf_pure_iss <- readRDS(iss_path)

# scRNA-seq reference: provides cluster labels to transfer onto ISS microglia
ref_candidates <- c(
  "manuscript-figures/data/processed/microglia_subtypes.rds",
  "data/microglia_subtypes.rds"
)
ref_path <- ref_candidates[file.exists(ref_candidates)][1]
if (is.na(ref_path)) {
  stop("Could not find microglia_subtypes.rds in manuscript-figures/data/processed/ or data/.")
}
query_sample <- readRDS(ref_path)

# ── Validate required object fields ───────────────────────────────────────────
required_iss_cols <- c("celltype", "cell_id")
missing_iss_cols  <- setdiff(required_iss_cols, colnames(query_inmf_pure_iss@meta.data))
if (length(missing_iss_cols) > 0) {
  stop(paste0("Missing required columns in ISS object: ", paste(missing_iss_cols, collapse = ", ")))
}

required_ref_cols <- c("cluster", "cellname")
missing_ref_cols  <- setdiff(required_ref_cols, colnames(query_sample@meta.data))
if (length(missing_ref_cols) > 0) {
  stop(paste0("Missing required columns in scRNA-seq reference: ", paste(missing_ref_cols, collapse = ", ")))
}

# ── Subset ISS microglia and transfer cluster labels from scRNA-seq reference ──
# microglia_10x contains ISS gene expression; cluster labels come from query_sample
microglia_10x        <- subset(query_inmf_pure_iss, celltype %in% "MICRO")
cell_dict            <- setNames(query_sample@meta.data$cluster, query_sample@meta.data$cellname)
microglia_10x@meta.data$cluster <- cell_dict[microglia_10x@meta.data$cell_id]

if (all(is.na(microglia_10x@meta.data$cluster))) {
  stop("Cluster label transfer produced all NAs. Check that cell_id and cellname keys match.")
}

# ── Define subtype labels and ordering ────────────────────────────────────────
cluster_dict <- c(
  "0" = "Inflammatory(C0)",
  "1" = "DAM(C1)",
  "3" = "Inflammatory_1(C3)",
  "4" = "Homeostatic(C4)",
  "2" = "Stressed(C2)"
)
cluster_levels <- c(
  "Inflammatory(C0)",
  "DAM(C1)",
  "Inflammatory_1(C3)",
  "Homeostatic(C4)",
  "Stressed(C2)"
)

microglia_10x@meta.data$microglia_subtype <-
  cluster_dict[as.character(microglia_10x@meta.data$cluster)]
microglia_10x@meta.data$microglia_subtype <- factor(
  microglia_10x@meta.data$microglia_subtype,
  levels = cluster_levels
)

if (all(is.na(microglia_10x@meta.data$microglia_subtype))) {
  stop("Subtype mapping produced all NAs. Check that cluster values match cluster_dict keys.")
}

# ── Define marker genes per subtype ───────────────────────────────────────────
# Genes ordered by subtype to reflect cluster structure in the dot plot
cluster_0_markers <- c("Cd72", "Ccl12", "C1qa", "C1qb", "C1qc", "Ctss", "Tyrobp")
cluster_1_markers <- c("Spp1", "Hba.a1", "Hbb.bs", "Ifitm1")
cluster_3_markers <- c("Gzmb", "Gzma", "Nkg7")
cluster_4_markers <- c("Cx3cr1", "P2ry12", "Hexb", "Trem2", "Csf1r")
cluster_2_markers <- c("Mt1", "Vim", "Dusp1", "Saa3")

micro_features_v2 <- c(
  cluster_0_markers,
  cluster_1_markers,
  cluster_3_markers,
  cluster_4_markers,
  cluster_2_markers
)

# ── Validate marker genes against RNA assay ───────────────────────────────────
available_genes   <- rownames(microglia_10x[["RNA"]])
missing_genes     <- micro_features_v2[!micro_features_v2 %in% available_genes]
micro_features_v2 <- micro_features_v2[micro_features_v2 %in% available_genes]

if (length(missing_genes) > 0) {
  warning(paste0(
    "The following marker genes were not found in the RNA assay and will be excluded:\n  ",
    paste(missing_genes, collapse = ", "),
    "\n  Tip: check for name mismatches (e.g. 'Hba-a1' vs 'Hba.a1')."
  ))
}
if (length(micro_features_v2) == 0) {
  stop("No marker genes found in the RNA assay. Check gene name formatting.")
}

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure4/output/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Dot plot: ISS marker gene expression by microglia subtype ─────────────────
Idents(microglia_10x) <- "microglia_subtype"

p_dotplot <- DotPlot(microglia_10x, features = micro_features_v2, assay = "RNA") +
  RotatedAxis() +
  scale_color_gradient2(
    low      = "blue",
    mid      = "white",
    high     = "red",
    midpoint = 0
  ) +
  theme(
    panel.background = element_blank(),
    axis.title.x     = element_blank(),
    axis.title.y     = element_blank(),
    axis.text.x      = element_text(size = 14),
    axis.text.y      = element_text(size = 14),
    legend.text      = element_text(size = 12),
    legend.title     = element_text(size = 12)
  )

ggsave(
  filename = paste0(fig_dir, "fig4B_microglia_subtypes_marker_genes.png"),
  plot     = p_dotplot,
  width    = 15,
  height   = 5,
  dpi      = 600,
  units    = "in",
  device   = "png"
)

cat("✓ Figure 4B dot plot saved\n")