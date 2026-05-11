library(dplyr)
library(AnnotationDbi)
library(clusterProfiler)
library(org.Mm.eg.db)

build_ranked_entrez_gene_list <- function(cluster_deg) {
  ordered <- cluster_deg[order(-cluster_deg$avg_log2FC), , drop = FALSE]
  ordered$gene <- as.character(ordered$gene)
  ordered$entrez <- mapIds(
    org.Mm.eg.db,
    keys = ordered$gene,
    column = "ENTREZID",
    keytype = "SYMBOL",
    multiVals = "first"
  )
  ordered <- ordered[!is.na(ordered$entrez), , drop = FALSE]
  ordered <- ordered[!duplicated(ordered$entrez), , drop = FALSE]
  gene_list <- ordered$avg_log2FC
  names(gene_list) <- ordered$entrez
  gene_list[is.finite(gene_list)]
}

overlap_core_genes_with_deg <- function(core_enrichment, significant_symbols) {
  entrez_ids <- unlist(strsplit(core_enrichment, "/", fixed = TRUE))
  symbols <- mapIds(
    org.Mm.eg.db,
    keys = entrez_ids,
    column = "SYMBOL",
    keytype = "ENTREZID",
    multiVals = "first"
  )
  symbols <- as.character(stats::na.omit(symbols))
  intersect(symbols, significant_symbols)
}

run_microglia_functional_enrichment <- function(
  all_deg_genes,
  target_clusters = c("Inflammatory(C0)", "DAM(C1)", "Inflammatory_1(C3)", "Stressed(C2)")
) {
  required_cols <- c("cluster", "gene", "avg_log2FC", "p_val_adj")
  missing_cols <- setdiff(required_cols, colnames(all_deg_genes))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required DEG columns: ", paste(missing_cols, collapse = ", ")))
  }

  all_functions <- list()
  for (clus in target_clusters) {
    message("Running enrichment for ", clus)
    cluster_deg <- subset(all_deg_genes, cluster %in% clus)
    if (nrow(cluster_deg) == 0) {
      next
    }

    gene_list <- build_ranked_entrez_gene_list(cluster_deg)
    if (length(gene_list) < 10) {
      warning(paste0("Skipping ", clus, ": too few mapped genes for GSEA."))
      next
    }

    ego <- tryCatch(
      gseGO(
        geneList = gene_list,
        OrgDb = org.Mm.eg.db,
        ont = "ALL",
        minGSSize = 5,
        maxGSSize = 500,
        pvalueCutoff = 0.05,
        verbose = FALSE
      ),
      error = function(e) NULL
    )

    if (is.null(ego) || nrow(ego@result) == 0) {
      next
    }

    result <- ego@result
    result$cluster <- clus

    sig_deg <- subset(cluster_deg, p_val_adj < 0.05 & abs(avg_log2FC) >= 0.5)
    sig_symbols <- unique(as.character(sig_deg$gene))

    result$geneSymbol <- ""
    result$n_degs <- 0L

    for (i in seq_len(nrow(result))) {
      overlap <- overlap_core_genes_with_deg(result$core_enrichment[i], sig_symbols)
      result$geneSymbol[i] <- paste(overlap, collapse = "/")
      result$n_degs[i] <- length(overlap)
    }

    all_functions[[length(all_functions) + 1]] <- result
  }

  if (length(all_functions) == 0) {
    return(data.frame())
  }
  bind_rows(all_functions)
}

run_enrichment_stage <- function(
  all_deg_genes = NULL,
  deg_input_path = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_degs.csv",
  output_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_enrichment.csv"
) {
  if (is.null(all_deg_genes)) {
    if (!file.exists(deg_input_path)) {
      stop(paste0("DEG input file not found: ", deg_input_path))
    }
    all_deg_genes <- read.csv(deg_input_path, stringsAsFactors = FALSE)
  }

  all_functions <- run_microglia_functional_enrichment(all_deg_genes = all_deg_genes)
  out_dir <- dirname(output_csv)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }

  write.csv(all_functions, output_csv, row.names = FALSE)
  message("Enrichment results saved to: ", output_csv)
  all_functions
}
