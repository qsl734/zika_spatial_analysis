library(ggplot2)
library(dplyr)
library(entropy)

# ── Load main data ────────────────────────────────────────────────────────────
ref_candidates <- c(
  "manuscript-figures/data/processed/manuscript_figure_data.rds",
  "data/manuscript_figure_data.rds"
)
ref_path <- ref_candidates[file.exists(ref_candidates)][1]
if (is.na(ref_path)) {
  stop("Could not find manuscript_figure_data.rds in manuscript-figures/data/processed/ or data/.")
}
query_obj_v1 <- readRDS(ref_path)

# ── Validate required metadata columns ───────────────────────────────────────
required_meta_cols <- c(
  "norm_ex_ne_cellnumber", "norm_in_ne_cellnumber",
  "norm_oligo_cellnumber", "norm_astro_cellnumber",
  "structure_id_v1", "structure_id", "condition"
)
missing_meta_cols <- setdiff(required_meta_cols, colnames(query_obj_v1@meta.data))
if (length(missing_meta_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", ")))
}

# ── Parameters ────────────────────────────────────────────────────────────────
structures  <- c('4532','6232','10092','5002','312','311','5001','10091','6231','4531')
conditions  <- c('m4d', 'as4d', 'as6d', 'af4d', 'af6d')

condition_colors <- c(
  "m4d"  = "darkgreen",
  "as4d" = "#DDD5F3",
  "as6d" = "#B19CD7",
  "af4d" = "#aee7f8",
  "af6d" = "#87cdf6"
)

# ── Structure ID to anatomical name dictionary ────────────────────────────────
structure_names <- c(
  "4532"  = "Somatosensory(R)",
  "6232"  = "Caudoputamen(R)",
  "10092" = "Corpus Callosum(R)",
  "5002"  = "Motor Area(R)",
  "312"   = "Anterior Cingulate(R)",
  "311"   = "Anterior Cingulate(L)",
  "5001"  = "Motor Area(L)",
  "10091" = "Corpus Callosum(L)",
  "6231"  = "Caudoputamen(L)",
  "4531"  = "Somatosensory(L)"
)

# ── Compute Shannon entropy from normalised cell type counts ──────────────────
temp_meta   <- query_obj_v1@meta.data
count_cols  <- c(
  "norm_ex_ne_cellnumber", "norm_in_ne_cellnumber",
  "norm_oligo_cellnumber", "norm_astro_cellnumber"
)
temp_meta$ShannonEntropy <- apply(temp_meta[, count_cols], 1, function(row) {
  entropy(row, unit = "log2")
})

# Subset to structures of interest
temp_meta <- subset(temp_meta, structure_id_v1 %in% structures)

if (nrow(temp_meta) == 0) {
  stop("No rows remain after filtering for structures. Check structure_id_v1 values.")
}

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure6/output/6F/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Per-structure boxplot loop ────────────────────────────────────────────────
for (struc in structures) {
  struc_label    <- structure_names[struc]
  struc_filename <- gsub("[()]", "", gsub(" ", "_", struc_label))
  
  # Infected conditions: match full structure ID
  a_struc_inf  <- subset(temp_meta,
                         structure_id_v1 %in% struc & condition %in% c("as4d", "as6d", "af4d", "af6d"))
  
  # Mock condition: structure_id drops the last digit
  struc_prefix <- substr(struc, 1, nchar(struc) - 1)
  a_struc_mock <- subset(temp_meta,
                         structure_id %in% struc_prefix & condition %in% "m4d")
  
  a_struc <- rbind(a_struc_inf, a_struc_mock)
  
  if (nrow(a_struc) == 0) {
    warning("No data for structure: ", struc_label, " — skipping.")
    next
  }
  
  a_struc$condition <- factor(a_struc$condition, levels = conditions)
  
  p <- ggplot(a_struc, aes(x = condition, y = ShannonEntropy, fill = condition)) +
    geom_boxplot(outlier.shape = NA) +
    ylim(1, 1.8) +
    scale_fill_manual(values = condition_colors) +
    labs(title = struc_label) +
    theme(
      panel.background = element_blank(),
      axis.text.y      = element_text(size = 14),
      axis.text.x      = element_blank(),
      axis.ticks.x     = element_blank(),
      axis.title.x     = element_blank(),
      axis.title.y     = element_blank(),
      plot.title       = element_text(size = 12, hjust = 0.5),
      legend.position  = "right",
      legend.text      = element_text(size = 12),
      legend.title     = element_blank()
    )
  
  ggsave(
    filename = file.path(fig_dir, paste0("fig6F_", struc_filename, "_shannon_entropy.png")),
    plot     = p,
    width    = 4,
    height   = 4,
    dpi      = 600,
    units    = "in",
    device   = "png"
  )
}

cat("✓ Figure 6F Shannon entropy boxplots saved\n")