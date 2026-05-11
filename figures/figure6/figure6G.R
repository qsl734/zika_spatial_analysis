library(ggplot2)
library(dplyr)
library(ggpubr)
library(cowplot)

# ── Parameters ────────────────────────────────────────────────────────────────
structures      <- c('4532','6232','10092','5002','312','311','5001','10091','6231','4531')
cell_type_short <- c('ex_ne','in_ne','micro','oligo','astro','va_en','va_le','mural','t_cells')

structure_names <- c(
  "4532"="Somatosensory(R)","6232"="Caudoputamen(R)","10092"="Corpus Callosum(R)",
  "5002"="Motor Area(R)","312"="Anterior Cingulate(R)","311"="Anterior Cingulate(L)",
  "5001"="Motor Area(L)","10091"="Corpus Callosum(L)","6231"="Caudoputamen(L)",
  "4531"="Somatosensory(L)"
)

conditions <- c(
  'as4d_vs_mock','as6d_vs_mock','af4d_vs_mock','af6d_vs_mock',
  'as6d_vs_4d','af6d_vs_4d','af4d_vs_asian','af6d_vs_asian'
)

# Selected functions for excitatory neurons
selected_functions_for_all <- c(
  'central nervous system neuron differentiation',
  'neuron projection guidance',
  'positive regulation of axonogenesis',
  'dendrite morphogenesis'
)

# ── Load and combine data from all three comparisons ──────────────────────────
saveloc <- 'manuscript-figures/data/raw/differential_expressions/'

all_functions_mock  <- read.csv(paste0(saveloc, 'Functions_all_infected_celltypes_vs_MOCK_on_imputed_data_ORA_v2.csv'))
all_functions_4d    <- read.csv(paste0(saveloc, 'Functions_infected_celltypes_vs_4D_on_imputed_data_ORA_v2.csv'))
all_functions_asian <- read.csv(paste0(saveloc, 'Functions_infected_celltypes_vs_asian_on_imputed_data_ORA_v2.csv'))

all_functions_mock$strain  <- paste0(all_functions_mock$strain,  "_vs_mock")
all_functions_4d$strain    <- paste0(all_functions_4d$strain,    "_vs_4d")
all_functions_asian$strain <- paste0(all_functions_asian$strain, "_vs_asian")

all_functions       <- rbind(all_functions_mock, all_functions_4d, all_functions_asian)
all_functions$NDEG  <- (all_functions$n_degs / all_functions$setSize) * 100
all_functions$NDEG  <- all_functions$NDEG / 10

# ── Filter to excitatory neuron functions ─────────────────────────────────────
selected_functions <- subset(all_functions,
                             Description %in% selected_functions_for_all & celltypes %in% 'ex_ne')
selected_functions <- selected_functions[order(selected_functions$enrichmentScore), ]
selected_functions$Description <- factor(selected_functions$Description, levels = selected_functions_for_all)

if (nrow(selected_functions) == 0) stop("No rows match selected functions for ex_ne.")

# ── Build long-format matrix ──────────────────────────────────────────────────
temp_data <- data.frame(matrix(0, nrow = 0, ncol = 5))
colnames(temp_data) <- c('condition','description','structure','ES','NDEG')

for (str in structures) {
  for (func in selected_functions_for_all) {
    for (cond in conditions) {
      a <- subset(selected_functions,
                  structure %in% str & Description %in% func & strain %in% cond)
      temp_data <- rbind(temp_data, data.frame(
        condition   = cond,
        description = func,
        structure   = str,
        ES          = if (nrow(a) > 0) a$enrichmentScore else 0,
        NDEG        = if (nrow(a) > 0) a$NDEG else 0
      ))
    }
  }
}

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- 'manuscript-figures/figures/figure6/output/6G'
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ── Extract legend ────────────────────────────────────────────────────────────
p_legend_source <- ggplot(temp_data, aes(x = condition, y = description, color = ES, size = NDEG)) +
  geom_point() +
  scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                         limits = c(-max(abs(selected_functions$enrichmentScore)), max(abs(selected_functions$enrichmentScore))),
                         name = "enrichScore") + scale_size_continuous(range = c(0, 8), breaks = c(0, 2, 4, 6, 8, 10), 
                                          limits = c(0, 10), labels = c(0, 20, 40, 60, 80, 100), name = "% overlap")
legend   <- get_legend(p_legend_source)
p_legend <- plot_grid(legend, ncol = 1)

# ── Per-structure bubble plots (all stacked in one figure) ────────────────────
all_plots <- list()

for (i in seq_along(structures)) {
  str  <- structures[i]
  aall <- subset(temp_data, structure %in% str)
  aall <- aall[order(aall$ES), ]
  aall$description <- factor(aall$description, levels = selected_functions_for_all)
  aall$condition   <- factor(aall$condition,   levels = conditions)
  
  all_plots[[i]] <- ggplot(aall, aes(x = condition, y = description, color = ES, size = NDEG)) +
    geom_point() +
    scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                           limits = c(-1, 1)) +
    scale_size_continuous(range = c(0, 8), breaks = c(0, 2, 4, 6, 8, 10), limits = c(0, 10)) +
    labs(x = NULL, y = NULL, color = "ES", size = "% overlap",
         title = structure_names[str]) +
    theme(
      panel.background = element_blank(),
      panel.grid.major = element_line(color = "lightgray"),
      axis.text.x      = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1),
      axis.ticks.x     = element_line(),
      axis.text.y      = element_text(size = 8),
      axis.ticks.y     = element_line(),
      axis.title.x     = element_text(size = 8),
      axis.title.y     = element_text(size = 8),
      plot.title       = element_text(size = 8, hjust = 0.5),
      legend.title     = element_text(size = 8),
      legend.text      = element_text(size = 8),
      legend.position  = "none"
    )
}

p_combined <- ggarrange(plotlist = all_plots, nrow = 10, ncol = 1, common.legend = FALSE)

ggsave(
  filename = file.path(fig_dir, "fig6G_ex_ne_enriched_functions_bubbleplot.png"),
  plot = p_combined, width = 4, height = 20, dpi = 600, units = "in", device = "png"
)

ggsave(
  filename = file.path(fig_dir, "fig6G_ex_ne_enriched_functions_legend.png"),
  plot = p_legend, width = 2, height = 4, dpi = 600, units = "in", device = "png"
)

cat("✓ Figure 6G ex_ne enrichment bubble plot saved\n")
cat("✓ Figure 6G legend saved\n")