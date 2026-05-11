library(Seurat)
library(dplyr)
library(ggplot2)
library(ggpubr)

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

prepare_figure4h_data <- function(
  data_frame,
  subtypes = c("Inflammatory", "Inflammatory_1", "Stressed", "DAM"),
  conditions = c("as4d", "as6d", "af4d", "af6d")
) {
  density_cols <- paste0("norm_", subtypes)
  required_cols <- c("structure_id_v1", "condition", density_cols)
  if (!"strain" %in% colnames(data_frame)) {
    required_cols <- c(required_cols, "brain_name")
  }
  if (!"brain_infection" %in% colnames(data_frame)) {
    required_cols <- c(required_cols, "brain_name", "total_Infected_cellnum", "total_cell_cellnum")
  }

  missing_cols <- setdiff(required_cols, colnames(data_frame))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
  }

  df <- subset(data_frame, condition %in% conditions)
  if (nrow(df) == 0) {
    stop("No rows available after filtering conditions for Figure 4H.")
  }

  if (!"strain" %in% colnames(df)) {
    df$strain <- ifelse(grepl("^as", df$brain_name), "Asian", ifelse(grepl("^af", df$brain_name), "African", NA))
  }

  if (!"brain_infection" %in% colnames(df)) {
    df$infection_percentage <- ifelse(
      df$total_cell_cellnum > 0,
      (df$total_Infected_cellnum / df$total_cell_cellnum) * 100,
      NA_real_
    )
    avg_by_brain <- aggregate(infection_percentage ~ brain_name, data = df, FUN = mean, na.rm = TRUE)
    brain_dict <- setNames(avg_by_brain$infection_percentage, avg_by_brain$brain_name)
    df$brain_infection <- as.numeric(brain_dict[df$brain_name])
  } else {
    df$brain_infection <- as.numeric(df$brain_infection)
  }

  temp_data_micro <- data.frame()
  for (ctype in subtypes) {
    temp <- df[, c("brain_infection", "strain", "structure_id_v1", paste0("norm_", ctype))]
    colnames(temp) <- c("brain_infection", "strain", "structure_id_v1", "subtype_density")
    temp$subtype <- ctype
    temp_data_micro <- bind_rows(temp_data_micro, temp)
  }

  temp_data_micro <- temp_data_micro %>%
    mutate(
      brain_infection = as.numeric(brain_infection),
      subtype_density = as.numeric(subtype_density),
      strain = as.character(strain),
      subtype = factor(subtype, levels = subtypes)
    ) %>%
    filter(
      strain %in% c("Asian", "African"),
      is.finite(brain_infection),
      is.finite(subtype_density)
    )

  if (nrow(temp_data_micro) == 0) {
    stop("No finite rows available for Figure 4H after long-format conversion.")
  }

  temp_data_micro
}

fit_lm_stats <- function(df) {
  if (nrow(df) < 3 || length(unique(df$brain_infection)) < 2) {
    return(c(coef = NA_real_, se = NA_real_, p = NA_real_))
  }
  model <- lm(subtype_density ~ brain_infection, data = df)
  sm <- summary(model)$coefficients
  if (!"brain_infection" %in% rownames(sm)) {
    return(c(coef = NA_real_, se = NA_real_, p = NA_real_))
  }
  c(
    coef = unname(sm["brain_infection", "Estimate"]),
    se = unname(sm["brain_infection", "Std. Error"]),
    p = unname(sm["brain_infection", "Pr(>|t|)"])
  )
}

compute_structure_stats <- function(a_struc, subtypes = c("Inflammatory", "Inflammatory_1", "Stressed", "DAM")) {
  out <- data.frame(subtype = subtypes, AS_C = NA_real_, AF_C = NA_real_, AS_S = NA_real_, AF_S = NA_real_, AS_P = NA_real_, AF_P = NA_real_, stringsAsFactors = FALSE)
  for (ctype in subtypes) {
    asian <- subset(a_struc, strain == "Asian" & subtype == ctype)
    african <- subset(a_struc, strain == "African" & subtype == ctype)
    as_fit <- fit_lm_stats(asian)
    af_fit <- fit_lm_stats(african)
    out[out$subtype == ctype, c("AS_C", "AS_S", "AS_P")] <- as_fit
    out[out$subtype == ctype, c("AF_C", "AF_S", "AF_P")] <- af_fit
  }
  out[order(-out$AS_C), , drop = FALSE]
}

fmt_num <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%.2f", x))
}

build_structure_panel <- function(
  a_struc,
  ctype_df,
  structure_label,
  subtype_colors,
  subtype_dict,
  linetype_dict,
  global_xmin,
  global_xmax,
  global_ymin,
  global_ymax
) {
  y_span <- max(1, global_ymax - global_ymin)
  y_top <- global_ymax - 0.04 * y_span
  y_step <- 0.085 * y_span
  x_annot <- global_xmax

  p1 <- ggplot(a_struc, aes(x = brain_infection, y = subtype_density, color = subtype, linetype = strain)) +
    geom_smooth(method = "lm", linewidth = 1.1, se = FALSE) +
    scale_color_manual(values = subtype_colors, name = "Subtype") +
    scale_linetype_manual(values = linetype_dict, name = "Strain") +
    coord_cartesian(xlim = c(global_xmin, global_xmax), ylim = c(global_ymin, global_ymax)) +
    labs(
      title = structure_label,
      x = "Brain infection (%)",
      y = "MG subtype density"
    ) +
    theme(
      panel.background = element_blank(),
      axis.text.x = element_text(size = 11, angle = 45, hjust = 1),
      axis.text.y = element_text(size = 12),
      axis.title.x = element_text(size = 12),
      axis.title.y = element_text(size = 12),
      plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
      legend.position = "none"
    )

  for (i in seq_len(nrow(ctype_df))) {
    ctype <- ctype_df$subtype[i]
    p1 <- p1 +
      annotate(
        "text",
        x = x_annot,
        y = y_top - (i - 1) * y_step,
        label = paste0(subtype_dict[[ctype]], ":AS:coef=", fmt_num(ctype_df$AS_C[i]), ",SE=", fmt_num(ctype_df$AS_S[i]), ",P=", fmt_num(ctype_df$AS_P[i])),
        hjust = 1,
        vjust = 1,
        size = 3.4,
        color = subtype_colors[[ctype]]
      ) +
      annotate(
        "text",
        x = x_annot,
        y = y_top - (i - 1) * y_step - 0.045 * y_span,
        label = paste0(subtype_dict[[ctype]], ":AF:coef=", fmt_num(ctype_df$AF_C[i]), ",SE=", fmt_num(ctype_df$AF_S[i]), ",P=", fmt_num(ctype_df$AF_P[i])),
        hjust = 1,
        vjust = 1,
        size = 3.4,
        color = subtype_colors[[ctype]]
      )
  }

  p1
}

run_figure4h <- function() {
  structures <- c("4532", "6232", "10092", "5002", "312", "311", "5001", "10091", "6231", "4531")
  structure_names <- c(
    "4532" = "SSp(R)",
    "6232" = "CPu(R)",
    "10092" = "CC(R)",
    "5002" = "MO(R)",
    "312" = "ACC(R)",
    "311" = "ACC(L)",
    "5001" = "MO(L)",
    "10091" = "CC(L)",
    "6231" = "CPu(L)",
    "4531" = "SSp(L)"
  )
  subtypes <- c("Inflammatory", "Inflammatory_1", "Stressed", "DAM")
  subtype_colors <- c("Inflammatory" = "#08A4A0", "DAM" = "#DF5A0C", "Inflammatory_1" = "#5A4793", "Stressed" = "#ff00ff")
  subtype_dict <- c("Inflammatory" = "C0", "DAM" = "C1", "Inflammatory_1" = "C3", "Stressed" = "C2")
  linetype_dict <- c("Asian" = "solid", "African" = "solid")

  data_frame <- load_main_metadata()
  temp_data_micro <- prepare_figure4h_data(data_frame, subtypes = subtypes)

  global_xmin <- min(temp_data_micro$brain_infection, na.rm = TRUE)
  global_xmax <- max(temp_data_micro$brain_infection, na.rm = TRUE)
  global_ymin <- min(temp_data_micro$subtype_density, na.rm = TRUE)
  global_ymax <- 60

  all_plots <- list()
  i <- 1
  for (struc in structures) {
    a_struc <- subset(temp_data_micro, structure_id_v1 == struc)
    if (nrow(a_struc) == 0) {
      next
    }
    ctype_df <- compute_structure_stats(a_struc, subtypes = subtypes)
    p1 <- build_structure_panel(
      a_struc = a_struc,
      ctype_df = ctype_df,
      structure_label = unname(structure_names[struc]),
      subtype_colors = subtype_colors,
      subtype_dict = subtype_dict,
      linetype_dict = linetype_dict,
      global_xmin = global_xmin,
      global_xmax = global_xmax,
      global_ymin = global_ymin,
      global_ymax = global_ymax
    )
    all_plots[[i]] <- p1
    i <- i + 1
  }

  if (length(all_plots) == 0) {
    stop("No structure panels generated for Figure 4H.")
  }

  p_grid <- ggarrange(plotlist = all_plots, nrow = 2, ncol = 5, common.legend = FALSE)

  legend_subtype <- data.frame(subtype = factor(subtypes, levels = subtypes), x = 1, y = 1)
  p_leg_sub <- ggplot(legend_subtype, aes(x = x, y = y, color = subtype)) +
    geom_point(size = 4) +
    scale_color_manual(values = subtype_colors, name = "Subtype") +
    theme_void() +
    theme(
      legend.position = "bottom",
      legend.title = element_text(size = 12, face = "bold"),
      legend.text = element_text(size = 10)
    )
  leg_sub <- ggpubr::get_legend(p_leg_sub)

  p_final <- ggarrange(p_grid, leg_sub, ncol = 1, heights = c(20, 1.2))

  fig_dir <- "manuscript-figures/figures/figure4/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }
  out_file <- paste0(fig_dir, "fig4H_trend_all_microglia_subtypes_all_structures.png")
  ggsave(
    filename = out_file,
    plot = p_final,
    width = 22,
    height = 13,
    dpi = 600,
    units = "in",
    device = "png",
    limitsize = FALSE
  )
  cat("Figure 4H saved to:", out_file, "\n")
  invisible(list(data = temp_data_micro, plots = all_plots))
}

if (sys.nframe() == 0) {
  run_figure4h()
}
