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
  "structure_id_v1", "condition"
)
missing_meta_cols <- setdiff(required_meta_cols, colnames(query_obj_v1@meta.data))
if (length(missing_meta_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", ")))
}

# ── Parameters ────────────────────────────────────────────────────────────────
structures   <- c('4532','6232','10092','5002','312','311','5001','10091','6231','4531')
n_bootstrap  <- 10000  # number of bootstrap iterations
sample_size  <- 100    # cells sampled per iteration

# African vs matched Asian background per timepoint
comparison_map <- c("af4d" = "as4d", "af6d" = "as6d")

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
temp_meta  <- query_obj_v1@meta.data
count_cols <- c(
  "norm_ex_ne_cellnumber", "norm_in_ne_cellnumber",
  "norm_oligo_cellnumber", "norm_astro_cellnumber"
)
temp_meta$ShannonEntropy <- apply(temp_meta[, count_cols], 1, function(row) {
  entropy(row, unit = "log2")
})
temp_meta <- subset(temp_meta, structure_id_v1 %in% structures)

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure6/output/6F/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Bootstrap t-test: African vs Asian per structure × timepoint ──────────────
# Compares af4d vs as4d and af6d vs as6d using 10,000 bootstrap iterations
set.seed(42)

data_log2fc <- data.frame(
  matrix(nrow = length(structures), ncol = length(comparison_map)),
  row.names = structures
)
colnames(data_log2fc) <- names(comparison_map)

data_pval <- data.frame(
  matrix(nrow = length(structures), ncol = length(comparison_map)),
  row.names = structures
)
colnames(data_pval) <- names(comparison_map)

for (struc in structures) {
  cat("Structure:", structure_names[struc], "\n")
  
  for (cond in names(comparison_map)) {
    cond_back <- comparison_map[cond]
    
    a_cond <- subset(temp_meta, condition %in% cond     & structure_id_v1 %in% struc)
    a_back <- subset(temp_meta, condition %in% cond_back & structure_id_v1 %in% struc)
    
    if (nrow(a_cond) < sample_size | nrow(a_back) < sample_size) {
      warning(sprintf(
        "Insufficient cells for %s vs %s in %s (n=%d vs n=%d, need %d) — skipping.",
        cond, cond_back, structure_names[struc],
        nrow(a_cond), nrow(a_back), sample_size
      ))
      data_log2fc[struc, cond] <- NA
      data_pval[struc, cond]   <- NA
      next
    }
    
    # Bootstrap: sample_size cells × n_bootstrap iterations
    boot_results <- data.frame(log2FC = numeric(n_bootstrap), p_val = numeric(n_bootstrap))
    
    for (i in seq_len(n_bootstrap)) {
      samp_cond <- sample_n(a_cond, sample_size)
      samp_back <- sample_n(a_back, sample_size)
      
      t_res               <- t.test(samp_cond$ShannonEntropy, samp_back$ShannonEntropy)
      boot_results$log2FC[i] <- mean(samp_cond$ShannonEntropy) / mean(samp_back$ShannonEntropy)
      boot_results$p_val[i]  <- t_res$p.value
    }
    
    # Empirical p-value: proportion of bootstrap p-values as extreme as observed
    observed_stat <- t.test(a_cond$ShannonEntropy, a_back$ShannonEntropy)$statistic
    empirical_p   <- mean(abs(boot_results$p_val) >= abs(observed_stat))
    
    data_log2fc[struc, cond] <- mean(boot_results$log2FC, na.rm = TRUE)
    data_pval[struc, cond]   <- empirical_p
  }
}

# ── Convert p-values to significance stars ────────────────────────────────────
p_to_stars <- function(p) {
  dplyr::case_when(
    p < 0.001             ~ 3,
    p >= 0.001 & p < 0.01 ~ 2,
    p >= 0.01  & p < 0.05 ~ 1,
    TRUE                  ~ 0
  )
}

data_pval_stars <- as.data.frame(lapply(data_pval, p_to_stars))
rownames(data_pval_stars) <- structures

# Add anatomical names as a column for readability
data_log2fc$structure_name  <- structure_names[rownames(data_log2fc)]
data_pval$structure_name     <- structure_names[rownames(data_pval)]
data_pval_stars$structure_name <- structure_names[rownames(data_pval_stars)]

# ── Save results ──────────────────────────────────────────────────────────────
write.csv(data_log2fc,    file.path(fig_dir, "fig6F_shannon_entropy_log2FC.csv"),    row.names = TRUE)
write.csv(data_pval,      file.path(fig_dir, "fig6F_shannon_entropy_pval.csv"),      row.names = TRUE)
write.csv(data_pval_stars, file.path(fig_dir, "fig6F_shannon_entropy_pval_stars.csv"), row.names = TRUE)

cat("✓ Figure 6F statistical results saved\n")