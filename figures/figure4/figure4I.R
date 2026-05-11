library(Seurat)
library(dplyr)
library(ggplot2)
library(ggrastr)
library(ggpubr)
library(sf)

load_main_metadata <- function() {
  main_candidates <- c(
    "manuscript-figures/data/processed/manuscript_figure_data.rds",
    "data/manuscript_figure_data.rds"
  )
  main_path <- main_candidates[file.exists(main_candidates)][1]
  if (is.na(main_path)) {
    stop("Could not find manuscript_figure_data.rds in manuscript-figures/data/processed/ or data/.")
  }

  data_obj <- readRDS(main_path)
  if (isS4(data_obj) && "meta.data" %in% slotNames(data_obj)) {
    return(data_obj@meta.data)
  }
  if (is.data.frame(data_obj)) {
    return(data_obj)
  }

  stop("Loaded object is neither a Seurat object with @meta.data nor a data.frame.")
}

load_microglia_metadata <- function() {
  micro_candidates <- c(
    "manuscript-figures/data/processed/microglia_subtypes.rds",
    "data/microglia_subtypes.rds"
  )
  micro_path <- micro_candidates[file.exists(micro_candidates)][1]
  if (is.na(micro_path)) {
    stop("Could not find microglia_subtypes.rds in manuscript-figures/data/processed/ or data/.")
  }

  micro_obj <- readRDS(micro_path)
  if (isS4(micro_obj) && "meta.data" %in% slotNames(micro_obj)) {
    return(micro_obj@meta.data)
  }
  if (is.data.frame(micro_obj)) {
    return(micro_obj)
  }

  stop("Loaded microglia object is neither a Seurat object with @meta.data nor a data.frame.")
}

load_brain_reference <- function() {
  ref_candidates <- c(
    "data/entire_brain_ref_without_grid.rds",
    "manuscript-figures/data/processed/entire_brain_ref_without_grid.rds"
  )
  ref_path <- ref_candidates[file.exists(ref_candidates)][1]
  if (is.na(ref_path)) {
    stop("Could not find entire_brain_ref_without_grid.rds in data/ or manuscript-figures/data/processed/.")
  }
  readRDS(ref_path)
}

prepare_figure4i_data <- function(
  main_meta,
  micro_meta,
  conditions = c("as4d", "as6d", "af4d", "af6d"),
  kept_subtypes = c("Inflammatory(C0)", "DAM(C1)")
) {
  main_required <- c("cellname", "condition", "projected_X.y", "projected_Y.y")
  micro_required <- c("cellname", "cluster")
  main_missing <- setdiff(main_required, colnames(main_meta))
  micro_missing <- setdiff(micro_required, colnames(micro_meta))
  if (length(main_missing) > 0) {
    stop(paste0("Missing required columns in manuscript metadata: ", paste(main_missing, collapse = ", ")))
  }
  if (length(micro_missing) > 0) {
    stop(paste0("Missing required columns in microglia metadata: ", paste(micro_missing, collapse = ", ")))
  }

  cluster_dict <- c(
    "0" = "Inflammatory(C0)",
    "1" = "DAM(C1)",
    "4" = "Homeostatic(C4)",
    "3" = "Inflammatory_1(C3)",
    "2" = "Stressed(C2)"
  )
  cluster_levels <- c("Inflammatory(C0)", "DAM(C1)", "Homeostatic(C4)", "Inflammatory_1(C3)", "Stressed(C2)")

  micro_sub <- micro_meta %>%
    transmute(cellname = as.character(cellname), cluster = as.character(cluster), micro_subtype = unname(cluster_dict[cluster])) %>%
    filter(!is.na(micro_subtype))

  joined <- main_meta %>%
    transmute(
      cellname = as.character(cellname),
      condition = as.character(condition),
      X = as.numeric(projected_X.y),
      Y = as.numeric(projected_Y.y)
    ) %>%
    inner_join(micro_sub, by = "cellname") %>%
    filter(condition %in% conditions, micro_subtype %in% kept_subtypes, is.finite(X), is.finite(Y))

  if (nrow(joined) == 0) {
    stop("No rows available for Figure 4I after joining and filtering.")
  }

  joined$condition <- factor(joined$condition, levels = conditions)
  joined$micro_subtype <- factor(joined$micro_subtype, levels = cluster_levels[cluster_levels %in% kept_subtypes])
  joined
}

build_figure4i_condition_plot <- function(df_condition, brain_ref, title_text, cluster_color) {
  ggplot() +
    geom_sf(data = brain_ref[, "geometry"], fill = "white", color = "blue") +
    ggrastr::rasterise(
      geom_point(data = df_condition, aes(X, Y, color = micro_subtype), size = 0.3),
      dpi = 600
    ) +
    scale_color_manual(values = cluster_color, drop = FALSE) +
    theme(
      plot.title = element_text(size = 24),
      axis.text.y = element_blank(),
      axis.text.x = element_blank(),
      panel.grid.major = element_blank(),
      legend.text = element_blank(),
      legend.title = element_blank(),
      legend.position = "none",
      panel.grid.minor = element_blank(),
      axis.title.x = element_blank(),
      axis.title.y = element_blank(),
      axis.ticks = element_blank(),
      panel.background = element_blank()
    ) +
    labs(title = title_text)
}

run_figure4i <- function() {
  cluster_color <- c(
    "Inflammatory(C0)" = "#08A4A0",
    "DAM(C1)" = "#DF5A0C"
  )
  cond_dict <- c(
    "as4d" = "Asian 4 DPI",
    "as6d" = "Asian 6 DPI",
    "af4d" = "African 4 DPI",
    "af6d" = "African 6 DPI"
  )
  conditions <- names(cond_dict)

  main_meta <- load_main_metadata()
  micro_meta <- load_microglia_metadata()
  brain_ref <- load_brain_reference()
  plot_df <- prepare_figure4i_data(main_meta, micro_meta, conditions = conditions)

  all_plots <- list()
  i <- 1
  for (cond in conditions) {
    all_projected_cells <- subset(plot_df, condition == cond)
    p <- build_figure4i_condition_plot(
      df_condition = all_projected_cells,
      brain_ref = brain_ref,
      title_text = unname(cond_dict[cond]),
      cluster_color = cluster_color
    )
    all_plots[[i]] <- p
    i <- i + 1
  }

  p_final <- ggarrange(
    plotlist = all_plots,
    nrow = 4,
    ncol = 1,
    common.legend = FALSE
  )

  fig_dir <- "manuscript-figures/figures/figure4/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }

  out_file <- paste0(fig_dir, "fig4I_microglia_subtypes_spatial_all_conditions.png")
  ggsave(
    filename = out_file,
    plot = p_final,
    width = 10,
    height = 24,
    units = "in",
    dpi = 600,
    device = "png",
    limitsize = FALSE
  )

  cat("Figure 4I saved to:", out_file, "\n")
  invisible(plot_df)
}

if (sys.nframe() == 0) {
  run_figure4i()
}
