library(ggplot2)
library(dplyr)
library(ggrastr)
library(ggpubr)
library(sf)
library(viridisLite)
library(entropy)

# ── Load main data ────────────────────────────────────────────────────────────
ref_candidates <- c(
  "manuscript-figures/data/processed/manuscript_figure_data.rds",
  "data/manuscript_figure_data.rds"
)
ref_path <- ref_candidates[file.exists(ref_candidates)][1]
if (is.na(ref_path)) {
  stop("Could not find manuscript_figure_data.rds in manuscript-figures/data/processed/ or data/.")
}
query_obj_v1 <- readRDS(ref_path)

# ── Validate required metadata columns ───────────────────────────────────────
required_meta_cols <- c(
  "ex_ne_cellnumber", "in_ne_cellnumber",
  "oligo_cellnumber", "astro_cellnumber",
  "cellname"
)
missing_meta_cols <- setdiff(required_meta_cols, colnames(query_obj_v1@meta.data))
if (length(missing_meta_cols) > 0) {
  stop(paste0("Missing required metadata columns: ", paste(missing_meta_cols, collapse = ", ")))
}

# ── Load brain reference (sf object for outline) ──────────────────────────────
brain_ref_candidates <- c(
  "manuscript-figures/data/processed/entire_brain_ref_without_grid.rds",
  "data/entire_brain_ref_without_grid.rds"
)
brain_ref_path <- brain_ref_candidates[file.exists(brain_ref_candidates)][1]
if (is.na(brain_ref_path)) {
  stop("Could not find entire_brain_ref_without_grid.rds in manuscript-figures/data/processed/ or data/.")
}
entire_brain_ref_without_grid <- readRDS(brain_ref_path)

# ── Projected cells data directory ────────────────────────────────────────────
proj_dir_candidates <- c(
  "manuscript-figures/data/processed/projected_data",
  "data/projected_data"
)
proj_dir <- proj_dir_candidates[dir.exists(proj_dir_candidates)][1]
if (is.na(proj_dir)) {
  stop("Could not find projected_data/ in manuscript-figures/data/processed/ or data/.")
}

# ── Parameters ────────────────────────────────────────────────────────────────
sample_group <- c(
  "as4d3cd", "as4d1ab", "as4d3ab",
  "as6d2ab", "as6d4ab", "as6d3ab",
  "af4d1ab", "af4d3ab", "af6d4ab", "af6d3ab"
)
conditions <- c("as4d", "as6d", "af4d", "af6d")

condition_name <- c(
  "as4d" = "Asian 4D",
  "as6d" = "Asian 6D",
  "af4d" = "African 4D",
  "af6d" = "African 6D"
)

# ── Compute per-cell Shannon entropy from cell type composition ───────────────
temp_meta   <- query_obj_v1@meta.data
count_cols  <- c("ex_ne_cellnumber", "in_ne_cellnumber", "oligo_cellnumber", "astro_cellnumber")
count_mat   <- temp_meta[, count_cols]

temp_meta$shannon_entropy <- apply(count_mat, 1, function(row) {
  entropy(row, unit = "log2")
})

# Remove cells with zero entropy (uninformative for spatial mapping)
temp_meta <- subset(temp_meta, shannon_entropy > 0)

if (nrow(temp_meta) == 0) {
  stop("No cells remain after filtering for shannon_entropy > 0.")
}

# ── Build density lookup: cellname → Shannon entropy ─────────────────────────
cell_dict <- setNames(temp_meta$shannon_entropy, temp_meta$cellname)

# ── Load and aggregate projected cells ───────────────────────────────────────
all_projected_cells_v1 <- data.frame()

for (smpl in sample_group) {
  proj_path <- file.path(proj_dir, paste0(smpl, "_all_projected_cells_v3.rds"))
  if (!file.exists(proj_path)) {
    warning("Projected cells file not found, skipping: ", proj_path)
    next
  }
  all_projected_cells                   <- readRDS(proj_path)
  all_projected_cells$brain_name        <- smpl
  all_projected_cells$shannon_entropy   <- cell_dict[all_projected_cells$cell_id]
  all_projected_cells_v1                <- dplyr::bind_rows(all_projected_cells_v1, all_projected_cells)
}

if (nrow(all_projected_cells_v1) == 0) {
  stop("No projected cells loaded. Check that _all_projected_cells_v3.rds files exist in: ", proj_dir)
}

# Remove cells with no entropy value after mapping
n_before <- nrow(all_projected_cells_v1)
all_projected_cells_v1 <- all_projected_cells_v1[!is.na(all_projected_cells_v1$shannon_entropy), ]
n_removed <- n_before - nrow(all_projected_cells_v1)
if (n_removed > 0) {
  message(n_removed, " cells removed due to missing Shannon entropy values.")
}

# ── Compute color scale limits ────────────────────────────────────────────────
min_value <- min(all_projected_cells_v1$shannon_entropy, na.rm = TRUE)
max_value <- max(all_projected_cells_v1$shannon_entropy, na.rm = TRUE)

# ── Output directory ──────────────────────────────────────────────────────────
fig_dir <- "manuscript-figures/figures/figure6/output/6E/"
if (!dir.exists(fig_dir)) {
  dir.create(fig_dir, recursive = TRUE)
}

# ── Color bar ─────────────────────────────────────────────────────────────────
color_bar_df <- data.frame(
  x = seq(min_value, max_value, length.out = 100),
  y = 1
)

p_colorbar <- ggplot(color_bar_df, aes(x = x, y = y, fill = x)) +
  geom_tile() +
  scale_fill_gradientn(colors = turbo(7), limits = c(min_value, max_value)) +
  theme(
    plot.title       = element_blank(),
    axis.text.y      = element_blank(),
    axis.text.x      = element_text(size = 60),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    legend.position  = "none",
    legend.text      = element_blank(),
    legend.title     = element_blank(),
    axis.title.x     = element_blank(),
    axis.title.y     = element_blank(),
    axis.ticks       = element_blank(),
    panel.background = element_blank()
  )

ggsave(
  filename = paste0(fig_dir, "fig6E_shannon_entropy_colorbar.png"),
  plot     = p_colorbar,
  width    = 10,
  height   = 2,
  dpi      = 600,
  units    = "in",
  device   = "png"
)
cat("✓ Figure 6E color bar saved\n")

# ── Spatial plots: one per condition ─────────────────────────────────────────
all_spatial_plots <- list()

for (i in seq_along(conditions)) {
  cond        <- conditions[i]
  a_condition <- all_projected_cells_v1[
    grepl(paste0("^", cond), all_projected_cells_v1$brain_name), ]
  
  if (nrow(a_condition) == 0) {
    warning("No cells found for condition: ", cond, " — skipping.")
    next
  }
  
  all_spatial_plots[[i]] <- ggplot() +
    geom_sf(
      data  = entire_brain_ref_without_grid[, "geometry"],
      fill  = "white",
      color = "blue"
    ) +
    ggrastr::rasterise(
      geom_point(
        data = a_condition,
        aes(x = X, y = Y, color = shannon_entropy),
        size = 0.1
      ),
      dpi = 600
    ) +
    scale_color_gradientn(
      colors = turbo(7),
      limits = c(min_value, max_value)
    ) +
    labs(title = condition_name[cond]) +
    theme(
      plot.title       = element_text(size = 24),
      axis.text.x      = element_blank(),
      axis.text.y      = element_blank(),
      axis.title.x     = element_blank(),
      axis.title.y     = element_blank(),
      axis.ticks       = element_blank(),
      panel.background = element_blank(),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position  = "none",
      legend.text      = element_blank(),
      legend.title     = element_blank()
    )
}

# ── Combine and save ──────────────────────────────────────────────────────────
p_combined <- ggarrange(
  plotlist      = all_spatial_plots,
  nrow          = length(conditions),
  ncol          = 1,
  common.legend = FALSE
)

ggsave(
  filename  = paste0(fig_dir, "fig6E_shannon_entropy_spatial.png"),
  plot      = p_combined,
  width     = 6,
  height    = 6 * length(conditions),
  units     = "in",
  dpi       = 600,
  device    = "png",
  limitsize = FALSE
)
cat("✓ Figure 6E combined spatial plot saved\n")