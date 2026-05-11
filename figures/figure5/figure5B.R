library(dplyr)
library(ggplot2)
library(stringr)
library(ggtext)

load_figure5b_data <- function() {
  mock_candidates <- c(
    "manuscript-figures/data/raw/differential_expressions/Functions_infected_celltypes_vs_MOCK_on_imputed_data_whole_brain_v2.csv",
    "data/raw/differential_expressions/Functions_infected_celltypes_vs_MOCK_on_imputed_data_whole_brain_v2.csv"
  )
  asian_candidates <- c(
    "manuscript-figures/data/raw/differential_expressions/Functions_infected_celltypes_vs_asian_on_imputed_data_whole_brain_v2.csv",
    "data/raw/differential_expressions/Functions_infected_celltypes_vs_asian_on_imputed_data_whole_brain_v2.csv"
  )
  mock_path <- mock_candidates[file.exists(mock_candidates)][1]
  asian_path <- asian_candidates[file.exists(asian_candidates)][1]
  if (is.na(mock_path) || is.na(asian_path)) {
    stop("Could not find required Functions_*_whole_brain_v2.csv inputs in project data paths.")
  }

  all_functions_mock <- read.csv(mock_path, stringsAsFactors = FALSE)
  all_functions_mock$back <- "mock"
  all_functions_asian <- read.csv(asian_path, stringsAsFactors = FALSE)
  all_functions_asian$back <- "asian"
  bind_rows(all_functions_mock, all_functions_asian)
}

color_x_label <- function(label, word_colors) {
  for (word in names(word_colors)) {
    color <- word_colors[[word]]
    label <- str_replace_all(label, fixed(word), sprintf("<span style='color:%s'>%s</span>", color, word))
  }
  label
}

run_figure5b <- function() {
  all_functions <- load_figure5b_data()
  required_cols <- c("Description", "strain", "back", "NES", "n_degs", "setSize")
  missing_cols <- setdiff(required_cols, colnames(all_functions))
  if (length(missing_cols) > 0) {
    stop(paste0("Missing required columns in function data: ", paste(missing_cols, collapse = ", ")))
  }

  all_functions$setup <- paste0(all_functions$strain, "_", all_functions$back)

  selected_terms <- c(
    "innate immune response",
    "regulation of apoptotic process",
    "inflammatory response",
    "response to interferon-gamma",
    "phagocytosis",
    "tumor necrosis factor production",
    "neuron projection extension",
    "regulation of synapse assembly",
    "cell killing"
  )

  selected_functions <- subset(all_functions, Description %in% selected_terms)
  if (nrow(selected_functions) == 0) {
    stop("No rows left after filtering selected function descriptions.")
  }

  selected_functions <- selected_functions %>%
    mutate(
      NDEG = ifelse(setSize > 0, (n_degs / setSize) * 100, NA_real_),
      setup = factor(setup, levels = c("as4d_mock", "as6d_mock", "af4d_mock", "af6d_mock", "af4d_asian", "af6d_asian"))
    ) %>%
    filter(!is.na(setup), is.finite(NES), is.finite(NDEG))

  selected_functions <- selected_functions[order(selected_functions$NES), ]
  selected_functions$Description <- factor(selected_functions$Description, levels = unique(selected_functions$Description))

  items <- c("as4d_mock", "as6d_mock", "af4d_mock", "af6d_mock", "af4d_asian", "af6d_asian")
  condition_names <- c(
    "Inf. Asian_4DPI Vs Mock",
    "Inf. Asian_6DPI Vs Mock",
    "Inf. African_4DPI Vs Mock",
    "Inf. African_6DPI Vs Mock",
    "Inf. African_4DPI Vs Inf. Asian_4DPI",
    "Inf. African_6DPI Vs Inf. Asian_6DPI"
  )
  dict <- setNames(condition_names, items)
  selected_functions$setup <- dict[as.character(selected_functions$setup)]
  selected_functions$setup <- factor(selected_functions$setup, levels = condition_names)

  condition_word_colors <- c(
    "African_6DPI" = "#87cdf6",
    "Asian_6DPI" = "#B19CD7",
    "African_4DPI" = "#aee7f8",
    "Asian_4DPI" = "#DDD5F3",
    "Mock" = "darkgreen"
  )

  selected_functions$setup_colored <- vapply(
    as.character(selected_functions$setup),
    color_x_label,
    character(1),
    word_colors = condition_word_colors
  )
  selected_functions <- selected_functions[order(selected_functions$setup), ]
  selected_functions$setup_colored <- factor(selected_functions$setup_colored, levels = unique(selected_functions$setup_colored))

  nes_lim <- max(abs(all_functions$NES), na.rm = TRUE)

  p1 <- ggplot(selected_functions, aes(x = setup_colored, y = Description, color = NES, size = NDEG)) +
    geom_point() +
    scale_colour_gradient2(
      low = "blue",
      mid = "white",
      high = "red",
      midpoint = 0,
      limits = c(-nes_lim, nes_lim)
    ) +
    labs(x = NULL, y = NULL, color = "NES", size = "%overlap") +
    theme(
      axis.text.x = element_markdown(angle = 60, hjust = 1, size = 14),
      axis.text.y = element_text(size = 14),
      panel.background = element_blank(),
      plot.background = element_blank(),
      panel.grid.major = element_line(color = "lightgray"),
      panel.grid.minor = element_line(color = "lightgray"),
      axis.title.y = element_text(size = 14)
    )

  fig_dir <- "manuscript-figures/figures/figure5/output/"
  if (!dir.exists(fig_dir)) {
    dir.create(fig_dir, recursive = TRUE)
  }
  out_file <- paste0(fig_dir, "fig5B_infected_microglia_gsea_dot_plot.png")
  ggsave(
    filename = out_file,
    plot = p1,
    width = 9,
    height = 7,
    dpi = 600,
    units = "in",
    device = "png"
  )
  cat("Figure 5B saved to:", out_file, "\n")
  invisible(selected_functions)
}

if (sys.nframe() == 0) {
  run_figure5b()
}
