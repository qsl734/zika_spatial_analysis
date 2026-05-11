library(ggplot2)
library(dplyr)

figure5c_cluster_order <- function() {
  c("Inflammatory(C0)", "DAM(C1)", "Inflammatory_1(C3)", "Stressed(C2)")
}

prepare_figure5c_plot_data <- function(
  all_functions,
  n_degs_norm_min = 10,
  n_degs_min = 2,
  ontology_keep = "BP"
) {
  required_cols <- c("cluster", "Description", "ONTOLOGY", "n_degs", "setSize", "enrichmentScore")
  missing_cols <- setdiff(required_cols, colnames(all_functions))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required enrichment columns: ", paste(missing_cols, collapse = ", ")))
  }

  all_functions$n_degs_norm <- ifelse(all_functions$setSize > 0, (all_functions$n_degs / all_functions$setSize) * 100, NA_real_)
  filtered <- subset(
    all_functions,
    n_degs_norm > n_degs_norm_min &
      n_degs >= n_degs_min &
      ONTOLOGY %in% ontology_keep
  )

  filtered$subtype <- factor(as.character(filtered$cluster), levels = figure5c_cluster_order())
  selected_functions <- unique(filtered$Description)
  filtered <- subset(filtered, Description %in% selected_functions)
  filtered$Description <- factor(filtered$Description, levels = selected_functions)
  filtered
}

build_figure5c_plot <- function(plot_data) {
  ggplot(plot_data, aes(x = subtype, y = Description, color = enrichmentScore, size = n_degs_norm)) +
    geom_point() +
    scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-1.0, 1.0)) +
    labs(x = NULL, y = NULL, color = "Enrichment score", size = "% overlap") +
    theme_minimal() +
    theme(
      axis.text.x = element_text(size = 14, angle = 30, hjust = 1),
      axis.text.y = element_text(size = 14),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 12)
    )
}

run_figure5c <- function(
  enrichment_csv = "manuscript-figures/data/raw/differential_expressions/microglia_subtype_enrichment.csv",
  output_file = "manuscript-figures/figures/figure5/output/fig5C_microglia_subtype_enriched_functions.png"
) {
  if (!file.exists(enrichment_csv)) {
    stop(paste0("Enrichment file not found: ", enrichment_csv, ". Run run_microglia_subtype_functional_enrichment.R first."))
  }
  all_functions <- read.csv(enrichment_csv, stringsAsFactors = FALSE)

  plot_data <- prepare_figure5c_plot_data(all_functions = all_functions)
  if (nrow(plot_data) == 0) {
    stop("No rows left for Figure 5C after enrichment filtering.")
  }
  p1 <- build_figure5c_plot(plot_data)

  out_dir <- dirname(output_file)
  if (!dir.exists(out_dir)) {
    dir.create(out_dir, recursive = TRUE)
  }
  ggsave(filename = output_file, plot = p1, width = 16, height = 8, dpi = 600, units = "in", device = "png")
  message("Figure 5C saved to: ", output_file)
  invisible(p1)
}

if (sys.nframe() == 0) {
  run_figure5c()
}
