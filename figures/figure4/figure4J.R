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

combine_pvalues_fisher <- function(p_values) {
  valid <- p_values[is.finite(p_values) & !is.na(p_values)]
  if (length(valid) == 0) {
    return(NA_real_)
  }

  valid[valid <= 0] <- .Machine$double.xmin
  valid[valid > 1] <- 1

  combined <- -2 * sum(log(valid))
  pchisq(combined, df = 2 * length(valid), lower.tail = FALSE)
}

p_to_stars <- function(p_val) {
  if (is.na(p_val) || !is.finite(p_val)) {
    return("ns")
  }
  if (p_val < 0.001) {
    return("***")
  }
  if (p_val < 0.01) {
    return("**")
  }
  if (p_val < 0.05) {
    return("*")
  }
  "ns"
}

compute_figure4j_stats <- function(
  data_frame,
  n_boot = 5000,
  sample_size = 100,
  min_rows = 100,
  seed = 123,
  eps = 1e-9
) {
  structures <- c("4532", "6232", "10092", "5002", "5001", "10091", "6231", "4531")
  near_injection_region <- c("4532", "6232", "10092")
  distant_injection_region <- setdiff(structures, near_injection_region)

  conditions_inf <- c("as4d", "as6d", "af4d", "af6d")
  subtype_names <- c("Inflammatory", "Inflammatory_1", "Stressed", "Homeostatic", "DAM")

  required_cols <- c("condition", "structure_id_v1", paste0("norm_", subtype_names))
  missing_cols <- setdiff(required_cols, colnames(data_frame))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required metadata columns: ", paste(missing_cols, collapse = ", ")))
  }

  data_log2fc <- data.frame(matrix(NA_real_, nrow = length(subtype_names), ncol = length(conditions_inf)))
  colnames(data_log2fc) <- conditions_inf
  rownames(data_log2fc) <- subtype_names

  data_pval <- data.frame(matrix(NA_real_, nrow = length(subtype_names), ncol = length(conditions_inf)))
  colnames(data_pval) <- conditions_inf
  rownames(data_pval) <- subtype_names

  set.seed(seed)

  for (stype in subtype_names) {
    density_col <- paste0("norm_", stype)

    for (cond in conditions_inf) {
      data_frame_near <- subset(data_frame, condition == cond & structure_id_v1 %in% near_injection_region)
      data_frame_far <- subset(data_frame, condition == cond & structure_id_v1 %in% distant_injection_region)

      if (nrow(data_frame_near) <= min_rows || nrow(data_frame_far) <= min_rows) {
        next
      }
      if (nrow(data_frame_near) < sample_size || nrow(data_frame_far) < sample_size) {
        next
      }

      data_frame_near$cell_density <- as.numeric(data_frame_near[[density_col]])
      data_frame_far$cell_density <- as.numeric(data_frame_far[[density_col]])
      data_frame_near$cell_density[is.na(data_frame_near$cell_density)] <- 0
      data_frame_far$cell_density[is.na(data_frame_far$cell_density)] <- 0

      temp_result <- data.frame(log2FC = rep(NA_real_, n_boot), p_val = rep(NA_real_, n_boot))

      for (i in seq_len(n_boot)) {
        idx_near <- sample.int(nrow(data_frame_near), size = sample_size, replace = FALSE)
        idx_far <- sample.int(nrow(data_frame_far), size = sample_size, replace = FALSE)

        temp_meta_v1_sampled <- data_frame_near$cell_density[idx_near]
        temp_meta_mock_sampled <- data_frame_far$cell_density[idx_far]

        t_test_result <- tryCatch(
          t.test(temp_meta_v1_sampled, temp_meta_mock_sampled),
          error = function(e) NULL
        )

        mean_near <- mean(temp_meta_v1_sampled)
        mean_far <- mean(temp_meta_mock_sampled)
        log2_fc <- log2((mean_near + eps) / (mean_far + eps))

        temp_result$log2FC[i] <- log2_fc
        temp_result$p_val[i] <- if (is.null(t_test_result)) NA_real_ else t_test_result$p.value
      }

      data_log2fc[stype, cond] <- mean(temp_result$log2FC, na.rm = TRUE)
      data_pval[stype, cond] <- combine_pvalues_fisher(temp_result$p_val)
    }
  }

  list(data_log2fc = data_log2fc, data_pval = data_pval)
}

build_figure4j_plot <- function(data_log2fc, data_pval) {
  all_plots <- list()
  i <- 1

  for (stype in c("DAM", "Inflammatory")) {
    temp_data <- data_log2fc[stype, , drop = FALSE]
    temp_data <- as.data.frame(t(temp_data))
    colnames(temp_data) <- "log2fc"
    temp_data$condition <- rownames(temp_data)
    temp_data$p_value <- as.numeric(data_pval[stype, temp_data$condition])
    temp_data$stars <- vapply(temp_data$p_value, p_to_stars, character(1))

    p1 <- ggplot(temp_data, aes(x = reorder(condition, log2fc), y = log2fc, fill = log2fc > 0)) +
      geom_bar(stat = "identity") +
      coord_flip() +
      scale_fill_manual(
        values = c("TRUE" = "#22C341", "FALSE" = "#F67F85"),
        labels = c("TRUE" = "Positive log2FC", "FALSE" = "Negative log2FC"),
        name = "log2FC"
      ) +
      scale_x_discrete(labels = toupper) +
      scale_y_continuous(limits = c(-2, 4)) +
      theme(
        panel.background = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        legend.position = "right",
        plot.title = element_text(size = 16, face = "bold")
      ) +
      ggtitle(stype) +
      labs(caption = "P-value legend: *** < 0.001, ** < 0.01, * < 0.05, ns >= 0.05") +
      geom_text(
        aes(label = round(log2fc, 2)),
        hjust = ifelse(temp_data$log2fc > 0, -0.1, 1.1),
        position = position_nudge(x = -0.12),
        size = 5,
        color = "red"
      ) +
      geom_text(
        aes(label = stars),
        hjust = ifelse(temp_data$log2fc > 0, -0.7, 1.7),
        position = position_nudge(x = 0.12),
        size = 5,
        color = "black",
        fontface = "bold"
      )

    all_plots[[i]] <- p1
    i <- i + 1
  }

  ggarrange(plotlist = all_plots, nrow = 2, ncol = 1, common.legend = FALSE)
}

run_figure4j <- function() {
  temp_meta <- load_main_metadata()

  results <- compute_figure4j_stats(
    data_frame = temp_meta,
    n_boot = 5000,
    sample_size = 100,
    min_rows = 100,
    seed = 123
  )

  p2 <- build_figure4j_plot(results$data_log2fc, results$data_pval)

  fig_dir <- "manuscript-figures/figures/figure4/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }

  out_file <- paste0(fig_dir, "fig4J_barplot_log2fc_near_vs_distant_injection.png")
  ggsave(
    filename = out_file,
    plot = p2,
    width = 8,
    height = 8,
    dpi = 600,
    units = "in",
    device = "png"
  )

  cat("Figure 4J saved to:", out_file, "\n")
  invisible(results)
}

if (sys.nframe() == 0) {
  run_figure4j()
}
