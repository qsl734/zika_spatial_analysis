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

condition_labels <- c("af4d" = "af4d vs as4d", "af6d" = "af6d vs as6d")

selected_functions_for_all <- c(
  'innate immune response', 'inflammatory response', 'apoptotic signaling pathway',
  'positive regulation of programmed cell death', 'tumor necrosis factor-mediated signaling pathway',
  'central nervous system myelination', 'glial cell differentiation',
  'regulation of synapse organization', 'regulation of neurogenesis'
)

# ── Load data ─────────────────────────────────────────────────────────────────
saveloc <- 'manuscript-figures/data/raw/differential_expressions/'
all_functions <- read.csv(paste0(saveloc, 'Functions_infected_celltypes_vs_asian_on_imputed_data_ORA_v2.csv'))
all_functions$NDEG <- (all_functions$n_degs / all_functions$setSize) * 100

selected_functions <- subset(all_functions, Description %in% selected_functions_for_all)
selected_functions <- selected_functions[order(selected_functions$enrichmentScore), ]
selected_functions$Description <- factor(selected_functions$Description, levels = selected_functions_for_all)

# ── Build long-format matrix ──────────────────────────────────────────────────
temp_data <- data.frame(matrix(0, nrow = 0, ncol = 6))
colnames(temp_data) <- c('condition','description','structure','celltype','ES','NDEG')

for (str in structures) {
  for (ctype in unique(selected_functions$celltypes)) {
    for (func in selected_functions_for_all) {
      for (cond in c('af4d','af6d')) {
        a <- subset(selected_functions, structure %in% str & Description %in% func & strain %in% cond & celltypes %in% ctype)
        temp_data <- rbind(temp_data, data.frame(
          condition=cond, celltype=ctype, description=func, structure=str,
          ES   = if (nrow(a) > 0) a$enrichmentScore else 0,
          NDEG = if (nrow(a) > 0) a$NDEG else 0
        ))
      }
    }
  }
}

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- 'manuscript-figures/figures/figure6/output/6S2_background_asian'
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# ── Extract legend ────────────────────────────────────────────────────────────
p_legend_source <- ggplot(temp_data, aes(x = condition, y = description, color = ES, size = NDEG)) +
  geom_point() +
  scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                         limits = c(-max(abs(selected_functions$enrichmentScore)), max(abs(selected_functions$enrichmentScore))),
                         name = "enrichScore") +
  scale_size_continuous(limits = c(0, max(selected_functions$NDEG)), range = c(0, max(selected_functions$NDEG)), name = "% overlap")
legend   <- get_legend(p_legend_source)
p_legend <- plot_grid(legend, ncol = 1)

# ── Per-structure bubble plots ────────────────────────────────────────────────
for (str in structures) {
  struc_label    <- structure_names[str]
  struc_filename <- gsub("[()]","", gsub(" ","_", struc_label))
  all_plots <- list()
  
  for (i in seq_along(c('af4d','af6d'))) {
    cond <- c('af4d','af6d')[i]
    aall <- subset(temp_data, structure %in% str & condition %in% cond)
    aall <- aall[order(aall$ES), ]
    aall$description <- factor(aall$description, levels = selected_functions_for_all)
    aall$celltype    <- factor(aall$celltype,    levels = rev(cell_type_short))
    aall$NDEG        <- aall$NDEG / 10
    
    all_plots[[i]] <- ggplot(aall, aes(y = celltype, x = description, color = ES, size = NDEG)) +
      geom_point() +
      scale_size_continuous(limits = c(0, max(selected_functions$NDEG)), range = c(0, max(selected_functions$NDEG))) +
      scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0,
                             limits = c(-max(abs(selected_functions$enrichmentScore)), max(abs(selected_functions$enrichmentScore)))) +
      labs(x = NULL, y = NULL, color = "ES", size = "%overlap",
           title = paste0(struc_label, " - ", condition_labels[cond])) +
      theme(
        panel.background = element_blank(),
        panel.grid.major = element_line(color = "lightgray"),
        axis.text.x      = element_text(size = 8, angle = 90, vjust = 0.5, hjust = 1),
        axis.ticks.x     = element_line(),
        axis.text.y      = element_text(size = 8),
        axis.ticks.y     = element_line(),
        axis.title.x     = element_text(size = 8),
        axis.title.y     = element_text(size = 8),
        plot.title       = element_text(size = 10, hjust = 0.5),
        legend.title     = element_text(size = 8),
        legend.text      = element_text(size = 8),
        legend.position  = "none"
      )
  }
  
  p2      <- ggarrange(plotlist = all_plots, nrow = 1, ncol = 2, common.legend = FALSE)
  p_final <- p2
  
  ggsave(
    filename = file.path(fig_dir, paste0("fig6S2_vs_asian_", struc_filename, ".png")),
    plot = p_final, width = 12, height = 8, dpi = 600, units = "in", device = "png"
  )
}

p1 <- ggplot(temp_data, aes(x= condition, y = description, color = ES, size = NDEG)) + geom_point() + 
  scale_colour_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, limits = c(-max(abs(selected_functions$enrichmentScore)), max(abs(selected_functions$enrichmentScore)))) +
  labs(x = NULL, y = NULL, color = "enrichScore", size = '%overlap')

library(cowplot)
legend <- get_legend(p1)
# Plot only the legend
p3 <- plot_grid(legend, ncol = 1)

ggsave(
  filename = file.path(fig_dir, "fig6S2_vs_asian_legend.png"),
  plot = p3, width = 2, height = 4, dpi = 600, units = "in", device = "png"
)





cat("✓ Figure 6S2 part2 enrichment bubble plots saved\n")
cat("✓ Figure 6S2 part2 legend saved\n")