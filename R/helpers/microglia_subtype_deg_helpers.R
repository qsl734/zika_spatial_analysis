library(dplyr)
library(Seurat)

figure5_microglia_clusters <- function() {
  c("Inflammatory(C0)", "DAM(C1)", "Inflammatory_1(C3)", "Stressed(C2)")
}

load_imputed_seurat <- function(
  data_path = "manuscript-figures/data/processed/manuscript_figure_imputed_data.rds"
) {
  if (!file.exists(data_path)) {
    stop(paste0("Input RDS not found: ", data_path))
  }
  readRDS(data_path)
}

prepare_microglia_for_deg <- function(
  seurat_obj,
  celltype_col = "celltype",
  subtype_col = "micro_subtype"
) {
  if (!inherits(seurat_obj, "Seurat")) {
    stop("Input object must be a Seurat object.")
  }
  if (!subtype_col %in% colnames(seurat_obj@meta.data)) {
    stop(paste0("Missing required metadata column: ", subtype_col))
  }

  keep_cells <- rownames(seurat_obj@meta.data)
  if (celltype_col %in% colnames(seurat_obj@meta.data)) {
    ct <- seurat_obj@meta.data[[celltype_col]]
    keep_cells <- rownames(seurat_obj@meta.data)[!is.na(ct) & grepl("micro", ct, ignore.case = TRUE)]
  }

  if (length(keep_cells) == 0) {
    stop("No microglia cells found after filtering.")
  }

  micro_obj <- subset(seurat_obj, cells = keep_cells)
  st <- micro_obj@meta.data[[subtype_col]]
  keep_subtype_cells <- rownames(micro_obj@meta.data)[!is.na(st) & st != ""]
  micro_obj <- subset(micro_obj, cells = keep_subtype_cells)
  Idents(micro_obj) <- micro_obj[[subtype_col, drop = TRUE]]
  micro_obj
}

run_microglia_subtype_deg <- function(
  micro_obj,
  target_clusters = figure5_microglia_clusters(),
  reference_cluster = "Homeostatic(C4)",
  logfc_threshold = 0.01
) {
  id_levels <- levels(Idents(micro_obj))
  if (!reference_cluster %in% id_levels) {
    stop(paste0("Reference cluster not found in identities: ", reference_cluster))
  }

  all_deg_genes <- list()
  for (clus in target_clusters) {
    message("Running DEG for ", clus, " vs ", reference_cluster)
    if (!clus %in% id_levels) {
      warning(paste0("Skipping missing cluster: ", clus))
      next
    }
    deg <- FindMarkers(
      object = micro_obj,
      ident.1 = clus,
      ident.2 = reference_cluster,
      logfc.threshold = logfc_threshold
    )
    if (nrow(deg) == 0) {
      next
    }
    deg <- deg[order(-deg$avg_log2FC), , drop = FALSE]
    deg$gene <- rownames(deg)
    deg$cluster <- clus
    deg$reference <- reference_cluster
    all_deg_genes[[length(all_deg_genes) + 1]] <- deg
  }

  if (length(all_deg_genes) == 0) {
    return(data.frame())
  }
  bind_rows(all_deg_genes)
}

run_deg_stage <- function(
  data_path = "manuscript-figures/data/processed/manuscript_figure_imputed_data.rds",
  output_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_degs.csv"
) {
  seurat_obj <- load_imputed_seurat(data_path = data_path)
  micro_obj <- prepare_microglia_for_deg(seurat_obj = seurat_obj)
  all_deg_genes <- run_microglia_subtype_deg(micro_obj = micro_obj)

  out_dir <- dirname(output_csv)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  write.csv(all_deg_genes, output_csv, row.names = FALSE)
  message("DEG results saved to: ", output_csv)
  all_deg_genes
}
