library(ggplot2)
library(dplyr)
library(stringr)
library(CellChat)

# ── Parameters ────────────────────────────────────────────────────────────────
structures   <- c('4532','6232','10092','5002','312','311','5001','10091','6231','4531')
sample_group <- c("as6d2ab", "as6d4ab", "as6d3ab", "af6d4ab", "af6d3ab")
recipient    <- c('MICRO_Infected', 'MICRO_Uninfected')
pval_cap     <- 20  # cap for -log10(p-value); note in figure legend

# ── Structure ID to anatomical name dictionary ────────────────────────────────
structure_names <- c(
  "4532"  = "Somatosensory(R)",
  "6232"  = "Caudoputamen(R)",
  "10092" = "Corpus Callosum(R)",
  "5002"  = "Motor Area(R)",
  "312"   = "Anterior Cingulate(R)",
  "311"   = "Anterior Cingulate(L)",
  "5001"  = "Motor Area(L)",
  "10091" = "Corpus Callosum(L)",
  "6231"  = "Caudoputamen(L)",
  "4531"  = "Somatosensory(L)"
)

# ── Sender map: output folder name → CellChat sender cell type ────────────────
# Verify these names match levels(cellchat@idents) in your CellChat objects
sender_map <- list(
  "infected_ex_ne_to_micro"  = c("EX_NE_Infected"),
  "infected_in_ne_to_micro"  = c("IN_NE_Infected"),
  "infected_oligo_to_micro"  = c("OLIGO_Infected"),
  "infected_astro_to_micro"  = c("ASTRO_Infected"),
  "infected_micro_to_micro"  = c("MICRO_Infected")
)

# ── Data directory ────────────────────────────────────────────────────────────
ccc_dir <- "manuscript-figures/data/processed/infected_microglia_to_microglia_CCC/"
if (!dir.exists(ccc_dir)) {
  stop("CellChat data directory not found: ", ccc_dir)
}

# ── Helper: Fisher's combined p-value ─────────────────────────────────────────
combine_p_fisher <- function(p) {
  p <- p[!is.na(p)]
  if (length(p) == 0) return(NA)
  p[p == 0] <- .Machine$double.xmin
  chisq <- -2 * sum(log(p))
  pchisq(chisq, df = 2 * length(p), lower.tail = FALSE)
}

# ── Main loop: one folder per sender type ─────────────────────────────────────
for (fig_name in names(sender_map)) {
  sender <- sender_map[[fig_name]]
  cat("Processing:", fig_name, "\n")
  
  # Output subfolder for this sender
  sender_dir <- file.path("manuscript-figures/figures/figure5/output/fig5D", fig_name)
  if (!dir.exists(sender_dir)) dir.create(sender_dir, recursive = TRUE)
  
  # ── Load and aggregate CellChat objects ──────────────────────────────────────
  data_frame <- data.frame()
  
  for (struc in structures) {
    for (brn in sample_group) {
      inf_env   <- if (startsWith(brn, "as")) "Low-High" else "High-High"
      file_path <- file.path(
        ccc_dir,
        paste0(struc, "_", inf_env, "_", brn, "_infected_cells_to_micro_cellchat.rds")
      )
      
      if (!file.exists(file_path)) next
      
      cellchat <- readRDS(file_path)
      if (length(cellchat@net$LRs) == 0) next
      
      communication_data <- subsetCommunication(
        cellchat,
        sources.use = sender,
        targets.use = recipient
      )
      if (nrow(communication_data) == 0) next
      
      communication_data_joint <- communication_data %>%
        dplyr::group_by(ligand, receptor) %>%
        dplyr::summarise(
          source = sender[1],
          target = "ALL",
          prob   = sum(prob, na.rm = TRUE),
          pval   = combine_p_fisher(pval),
          .groups = "drop"
        )
      
      if (nrow(communication_data_joint) == 0) next
      
      communication_data_joint$brain_name <- brn
      communication_data_joint$structure  <- struc
      data_frame <- rbind(data_frame, communication_data_joint)
    }
  }
  
  if (nrow(data_frame) == 0) {
    warning("No data found for: ", fig_name, " — skipping.")
    next
  }
  
  # ── Prepare LR pairs and filter by significance ────────────────────────────
  data_frame$condition <- substr(data_frame$brain_name, 1, nchar(data_frame$brain_name) - 3)
  data_frame$LR        <- paste0(data_frame$ligand, "_", data_frame$receptor)
  data_frame_sig       <- subset(data_frame, pval < 0.01)
  
  # Keep LR pairs observed in >= 2 samples per condition, per structure
  selected_df <- data.frame()
  
  for (struc in structures) {
    a_struc_sig <- subset(data_frame_sig, structure %in% struc)
    a_struc_all <- subset(data_frame,     structure %in% struc)
    if (nrow(a_struc_sig) == 0) next
    
    counts    <- data.frame(table(a_struc_sig$condition, a_struc_sig$LR))
    counts_as <- subset(counts, Var1 %in% "as6d" & Freq >= 2)
    counts_af <- subset(counts, Var1 %in% "af6d" & Freq >  1)
    counts_v1 <- rbind(counts_as, counts_af)
    if (nrow(counts_v1) == 0) next
    
    selected_df <- rbind(selected_df, subset(a_struc_all, LR %in% unique(counts_v1$Var2)))
  }
  
  if (nrow(selected_df) == 0) {
    warning("No LR pairs passed significance filter for: ", fig_name, " — skipping.")
    next
  }
  
  # Keep top 3 LR pairs per structure × condition by probability
  top3_LR <- selected_df %>%
    group_by(structure, condition) %>%
    arrange(desc(prob)) %>%
    slice_head(n = 3) %>%
    ungroup()
  
  selected_df <- subset(selected_df, LR %in% unique(top3_LR$LR))
  
  # ── Build complete long-format matrix (fill missing with prob=0, pval=1) ────
  plot_df <- data.frame()
  
  for (lr_pair in unique(selected_df$LR)) {
    for (struc in structures) {
      for (brn in sample_group) {
        a_pair  <- subset(selected_df,
                          LR %in% lr_pair & structure %in% struc & brain_name %in% brn)
        plot_df <- rbind(plot_df, data.frame(
          lr_pair        = lr_pair,
          structure      = struc,
          structure_name = structure_names[struc],
          brain_name     = brn,
          probability    = if (nrow(a_pair) > 0) a_pair$prob else 0,
          p_val          = if (nrow(a_pair) > 0) a_pair$pval else 1
        ))
      }
    }
  }
  
  # Replace zero p-values with second-smallest observed p-value
  p_nonzero     <- plot_df$p_val[plot_df$p_val > 0 & !is.na(plot_df$p_val)]
  p_replacement <- sort(p_nonzero)[2]
  plot_df$p_val[plot_df$p_val == 0] <- p_replacement
  
  plot_df$log10_pval <- -log10(plot_df$p_val)
  plot_df$log10_pval[is.infinite(plot_df$log10_pval)] <- 300
  plot_df <- plot_df[complete.cases(plot_df), ]
  plot_df <- plot_df[order(-plot_df$probability), ]
  
  # LR pair order fixed across all structure subplots
  plot_df$lr_pair    <- factor(plot_df$lr_pair,   levels = unique(plot_df$lr_pair))
  plot_df$brain_name <- factor(plot_df$brain_name, levels = rev(sample_group))
  
  # ── One PNG per structure: x = LR pairs, y = samples (5 rows) ────────────────
  for (struc in structures) {
    a_struc      <- subset(plot_df, structure %in% struc)
    struc_label  <- structure_names[struc]  # anatomical name for title and labels
    
    a_struc$lr_pair    <- factor(a_struc$lr_pair,    levels = levels(plot_df$lr_pair))
    a_struc$brain_name <- factor(a_struc$brain_name, levels = levels(plot_df$brain_name))
    
    a_struc$log10_cap <- pmin(a_struc$log10_pval, pval_cap)
    a_struc$log10_cap[a_struc$log10_cap == 0] <- NA
    
    p <- ggplot(
      a_struc,
      aes(x = lr_pair, y = brain_name, color = probability, size = log10_cap)
    ) +
      geom_point() +
      labs(
        x     = NULL,
        y     = NULL,
        title = struc_label,
        color = "Probability",
        size  = paste0("-log10(p), cap=", pval_cap)
      ) +
      scale_color_gradient(
        low    = "#dbd76a",
        high   = "#266b1c",
        limits = c(0, 0.008)
      ) +
      scale_size_continuous(
        range  = c(1.5, 6),
        limits = c(0, pval_cap),
        breaks = c(2, 5, 10, pval_cap)
      ) +
      theme(
        panel.background = element_blank(),
        panel.grid.major = element_line(color = "gray", linewidth = 0.1),
        axis.text.x      = element_text(size = 10, angle = 90, vjust = 0.5, hjust = 1),
        axis.ticks.x     = element_line(),
        axis.text.y      = element_text(size = 10),
        axis.ticks.y     = element_line(),
        axis.title.x     = element_blank(),
        axis.title.y     = element_blank(),
        plot.title       = element_text(size = 12, hjust = 0.5),
        legend.text      = element_text(size = 10),
        legend.title     = element_text(size = 10),
        text             = element_text(size = 10)
      )
    
    # Sanitize anatomical name for filename: spaces → underscores, remove parentheses
    struc_filename <- gsub("[()]", "", gsub(" ", "_", struc_label))
    ggsave(
      filename = file.path(sender_dir, paste0(fig_name, "_", struc_filename, ".png")),
      plot     = p,
      width    = 10,
      height   = 4,
      dpi      = 600,
      units    = "in",
      device   = "png"
    )
  }
  
  cat("✓", fig_name, "— all structure plots saved\n")
}