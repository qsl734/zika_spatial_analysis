#!/usr/bin/env Rscript

source("manuscript-figures/figures/figure4/figure4H.R")

set.seed(123)

n_per_group <- 80
subtypes <- c("Inflammatory", "Inflammatory_1", "Stressed", "DAM")

synthetic <- data.frame(
  condition = sample(c("as4d", "as6d", "af4d", "af6d"), n_per_group * 4, replace = TRUE),
  strain = sample(c("Asian", "African"), n_per_group * 4, replace = TRUE),
  structure_id_v1 = sample(c("4532", "6232"), n_per_group * 4, replace = TRUE),
  brain_infection = runif(n_per_group * 4, min = 0, max = 100),
  norm_Inflammatory = runif(n_per_group * 4, min = 0, max = 60),
  norm_Inflammatory_1 = runif(n_per_group * 4, min = 0, max = 60),
  norm_Stressed = runif(n_per_group * 4, min = 0, max = 60),
  norm_DAM = runif(n_per_group * 4, min = 0, max = 60),
  stringsAsFactors = FALSE
)

prepared <- prepare_figure4h_data(synthetic, subtypes = subtypes)
stopifnot(is.data.frame(prepared))
stopifnot(all(c("brain_infection", "strain", "structure_id_v1", "subtype_density", "subtype") %in% colnames(prepared)))
stopifnot(setequal(as.character(unique(prepared$subtype)), subtypes))
stopifnot(all(is.finite(prepared$brain_infection)))
stopifnot(all(is.finite(prepared$subtype_density)))

a_struc <- subset(prepared, structure_id_v1 == "4532")
stats_df <- compute_structure_stats(a_struc, subtypes = subtypes)
stopifnot(is.data.frame(stats_df))
stopifnot(all(c("subtype", "AS_C", "AF_C", "AS_S", "AF_S", "AS_P", "AF_P") %in% colnames(stats_df)))
stopifnot(nrow(stats_df) == length(subtypes))

cat("PASS: Figure 4H helpers returned expected structure and stats outputs.\n")
