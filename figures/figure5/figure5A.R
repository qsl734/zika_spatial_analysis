library(dplyr)
library(ggplot2)
library(ggrepel)
library(ggpubr)

load_figure5a_data <- function() {
  candidates <- c(
    "manuscript-figures/data/raw/differential_expressions/DEFs_infected_celltypes_vs_MOCK_on_imputed_data_whole_brain_v2.csv",
    "data/raw/differential_expressions/DEFs_infected_celltypes_vs_MOCK_on_imputed_data_whole_brain_v2.csv"
  )
  data_path <- candidates[file.exists(candidates)][1]
  if (is.na(data_path)) {
    stop("Could not find DEFs_infected_celltypes_vs_MOCK_on_imputed_data_whole_brain_v2.csv in expected project data paths.")
  }
  read.csv(data_path, stringsAsFactors = FALSE)
}

fix_pvals_and_add_log10 <- function(df) {
  if (!"p_val_adj" %in% colnames(df)) {
    stop("Missing required column: p_val_adj")
  }
  sorted <- sort(unique(df$p_val_adj[is.finite(df$p_val_adj)]))
  if (length(sorted) < 2) {
    stop("Need at least two unique finite p_val_adj values to apply low-value replacement.")
  }
  lowest <- sorted[1]
  second_lowest <- sorted[2]
  df$p_val_adj[df$p_val_adj == lowest] <- second_lowest
  df$log_10 <- -log(df$p_val_adj, 10)
  df
}

build_condition_panel <- function(df, sample, cond_label, color_dict, genes_of_interest, xmin, xmax, ymax) {
  all_de_genes_v2 <- subset(df, strain %in% sample)
  if (nrow(all_de_genes_v2) == 0) {
    return(NULL)
  }

  all_de_genes_v2$expression <- ifelse(
    all_de_genes_v2$avg_log2FC > 1, "Upregulated",
    ifelse(all_de_genes_v2$avg_log2FC < -1, "Downregulated", "Unchanged")
  )
  all_de_genes_v2$expression <- ifelse(all_de_genes_v2$p_val_adj > 0.001, "Not_significant", all_de_genes_v2$expression)

  top_genes <- all_de_genes_v2 %>% filter(genes %in% genes_of_interest)

  regulation_counts <- table(all_de_genes_v2$expression)
  down_n <- if ("Downregulated" %in% names(regulation_counts)) as.integer(regulation_counts[["Downregulated"]]) else 0L
  up_n <- if ("Upregulated" %in% names(regulation_counts)) as.integer(regulation_counts[["Upregulated"]]) else 0L

  ggplot(all_de_genes_v2, aes(avg_log2FC, -log(p_val_adj, 10))) +
    geom_point(aes(color = expression), size = 0.9) +
    scale_color_manual(values = color_dict) +
    geom_text_repel(
      data = top_genes,
      aes(label = genes),
      box.padding = 1.0,
      point.padding = 0.5,
      segment.color = "grey50",
      size = 3.8,
      max.overlaps = Inf,
      force = 4,
      force_pull = 0.5,
      min.segment.length = 0,
      seed = 42
    ) +
    coord_cartesian(xlim = c(xmin, xmax), ylim = c(0, ymax)) +
    xlab(expression("log"[2] * "FC")) +
    ylab(expression("-log"[10] * "adj_Pval")) +
    ggtitle(paste0(cond_label, " | Downregulated: ", down_n, " | Upregulated: ", up_n)) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title.y = element_text(size = 13),
      axis.title.x = element_text(size = 13),
      panel.grid.minor = element_line(color = "lightgray"),
      panel.grid.major = element_line(color = "lightgray"),
      legend.position = "none",
      plot.title = element_text(size = 13, face = "bold")
    )
}

run_figure5a <- function() {
  all_de_genes_v1 <- load_figure5a_data()
  required_cols <- c("avg_log2FC", "p_val_adj", "genes", "strain")
  missing_cols <- setdiff(required_cols, colnames(all_de_genes_v1))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required columns in DE file: ", paste(missing_cols, collapse = ", ")))
  }

  all_de_genes_v1 <- fix_pvals_and_add_log10(all_de_genes_v1)

  ymax <- max(all_de_genes_v1$log_10, na.rm = TRUE)
  xmin <- min(all_de_genes_v1$avg_log2FC, na.rm = TRUE)
  xmax <- max(all_de_genes_v1$avg_log2FC, na.rm = TRUE)

  fig_dir <- "manuscript-figures/figures/figure5/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }

  color_dict <- c(
    "Upregulated" = "red",
    "Downregulated" = "blue",
    "Unchanged" = "gray",
    "Not_significant" = "gray"
  )

  genes_of_interest <- c(
    "Oasl1", "Oas2", "Oas3", "Oas1a", "Gbp6", "Slfn4",
    "Cxcl9", "Ccl8", "Ccr6",
    "Plac8", "Chil3", "Mrc1",
    "Lcn2", "Saa2",
    "Col1a1",
    "Hes5", "Hoxd1",
    "Vipr1", "Slc7a14"
  )

  sample_order <- c("as4d", "as6d", "af4d", "af6d")
  sample_order <- sample_order[sample_order %in% unique(all_de_genes_v1$strain)]
  cond_dict <- c(
    "as4d" = "Asian 4 DPI",
    "as6d" = "Asian 6 DPI",
    "af4d" = "African 4 DPI",
    "af6d" = "African 6 DPI"
  )

  all_plots <- list()
  for (sample in sample_order) {
    p1 <- build_condition_panel(
      df = all_de_genes_v1,
      sample = sample,
      cond_label = unname(cond_dict[sample]),
      color_dict = color_dict,
      genes_of_interest = genes_of_interest,
      xmin = xmin,
      xmax = xmax,
      ymax = ymax
    )
    if (!is.null(p1)) {
      all_plots[[length(all_plots) + 1]] <- p1
    }
  }

  if (length(all_plots) == 0) {
    stop("No condition panels generated for Figure 5A.")
  }

  p_final <- ggarrange(plotlist = all_plots, nrow = 2, ncol = 2, common.legend = FALSE)

  out_file <- paste0(fig_dir, "fig5A_infected_microglia_DEGs_scatterplot_all_conditions.png")
  ggsave(
    filename = out_file,
    plot = p_final,
    width = 16,
    height = 14,
    dpi = 600,
    units = "in",
    device = "png",
    limitsize = FALSE
  )

  cat("Figure 5A saved to:", out_file, "\n")
  invisible(p_final)
}

if (sys.nframe() == 0) {
  run_figure5a()
}
