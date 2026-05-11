library(Seurat)
library(dplyr)
library(ggplot2)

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

prepare_figure4d_data <- function(
  data_frame,
  niches = c("Low-High", "High-High"),
  conditions = c("as4d", "as6d", "af4d", "af6d")
) {
  required_cols <- c(
    "infection_microglia",
    "condition",
    "overall_infection_density",
    "norm_Inflammatory",
    "norm_DAM"
  )
  missing_cols <- setdiff(required_cols, colnames(data_frame))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
  }

  subsampled_cells_v2 <- subset(
    data_frame,
    infection_microglia %in% niches & condition %in% conditions
  )
  if (nrow(subsampled_cells_v2) == 0) {
    stop("No rows after filtering by infection_microglia and condition for Figure 4D.")
  }

  a <- data.frame(
    infection_density = as.numeric(subsampled_cells_v2$overall_infection_density),
    microglia_density = as.numeric(subsampled_cells_v2$norm_Inflammatory),
    subtype = "Inflammatory",
    stringsAsFactors = FALSE
  )
  b <- data.frame(
    infection_density = as.numeric(subsampled_cells_v2$overall_infection_density),
    microglia_density = as.numeric(subsampled_cells_v2$norm_DAM),
    subtype = "DAM",
    stringsAsFactors = FALSE
  )

  out <- bind_rows(a, b)
  out <- out[is.finite(out$infection_density) & is.finite(out$microglia_density), ]
  if (nrow(out) == 0) {
    stop("No finite rows available for Figure 4D trend modeling.")
  }

  out$subtype <- factor(out$subtype, levels = c("Inflammatory", "DAM"))
  out
}

compute_figure4d_model_stats <- function(plot_df) {
  stats_list <- lapply(levels(plot_df$subtype), function(stype) {
    d <- subset(plot_df, subtype == stype)
    model <- lm(infection_density ~ microglia_density, data = d)
    coef_v <- coef(model)[["microglia_density"]]
    se_v <- summary(model)$coefficients["microglia_density", "Std. Error"]
    p_v <- summary(model)$coefficients["microglia_density", "Pr(>|t|)"]
    data.frame(subtype = stype, coef = coef_v, se = se_v, p_value = p_v, stringsAsFactors = FALSE)
  })

  bind_rows(stats_list)
}

build_figure4d_plot <- function(plot_df, stats_df) {
  cluster_color <- c("Inflammatory" = "#08A4A0", "DAM" = "#DF5A0C")
  subtype_display <- c("Inflammatory" = "Inflam(C0)", "DAM" = "DAM(C1)")

  x_rng <- range(plot_df$microglia_density, na.rm = TRUE)
  y_rng <- range(plot_df$infection_density, na.rm = TRUE)
  x_annot <- x_rng[2] - 0.02 * diff(x_rng)
  y_start <- y_rng[2] - 0.05 * diff(y_rng)
  y_step <- 0.1 * diff(y_rng)

  stats_df <- stats_df %>%
    mutate(
      label = paste0(
        subtype_display[subtype], ": coef=", round(coef, 2),
        ", SE=", round(se, 2),
        ", P=", signif(p_value, 2)
      ),
      label_y = y_start - (row_number() - 1) * y_step,
      label_color = cluster_color[subtype]
    )

  ggplot(plot_df, aes(y = infection_density, x = microglia_density, color = subtype)) +
    geom_smooth(method = "lm", linewidth = 1.6, se = TRUE) +
    scale_color_manual(values = cluster_color) +
    geom_text(
      data = stats_df,
      aes(x = x_annot, y = label_y, label = label),
      hjust = 1,
      size = 4.2,
      inherit.aes = FALSE,
      color = unname(stats_df$label_color)
    ) +
    labs(
      x = "MG subtype density",
      y = "infection density"
    ) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title.x = element_text(size = 13),
      axis.title.y = element_text(size = 13),
      legend.position = "none"
    )
}

run_figure4d <- function() {
  temp_meta <- load_main_metadata()
  plot_df <- prepare_figure4d_data(temp_meta)
  stats_df <- compute_figure4d_model_stats(plot_df)
  p1 <- build_figure4d_plot(plot_df, stats_df)

  fig_dir <- "manuscript-figures/figures/figure4/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }

  out_file <- paste0(fig_dir, "fig4D_inflam_vs_dam_infection_clearing_trend.png")
  ggsave(
    filename = out_file,
    plot = p1,
    width = 4,
    height = 4,
    dpi = 600,
    units = "in",
    device = "png"
  )

  cat("Figure 4D saved to:", out_file, "\n")
  invisible(list(data = plot_df, stats = stats_df, plot = p1))
}

if (sys.nframe() == 0) {
  run_figure4d()
}
