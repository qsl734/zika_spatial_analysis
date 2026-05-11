#!/usr/bin/env Rscript

source("manuscript-figures/figures/figure4/figure4I.R")

main_meta <- data.frame(
  cellname = c("c1", "c2", "c3", "c4", "c5", "c6"),
  condition = c("as4d", "as6d", "af4d", "af6d", "m4d", "as4d"),
  projected_X.y = c(1, 2, 3, 4, 5, NA),
  projected_Y.y = c(2, 3, 4, 5, 6, 7),
  stringsAsFactors = FALSE
)

micro_meta <- data.frame(
  cellname = c("c1", "c2", "c3", "c4", "c5", "x1"),
  cluster = c("0", "1", "2", "3", "9", "4"),
  stringsAsFactors = FALSE
)

prepared <- prepare_figure4i_data(main_meta, micro_meta)

stopifnot(is.data.frame(prepared))
stopifnot(all(c("cellname", "condition", "X", "Y", "micro_subtype") %in% colnames(prepared)))
stopifnot(all(prepared$condition %in% c("as4d", "as6d", "af4d", "af6d")))
stopifnot(all(is.finite(prepared$X)))
stopifnot(all(is.finite(prepared$Y)))
stopifnot(setequal(as.character(unique(prepared$micro_subtype)), c("Inflammatory(C0)", "DAM(C1)")))

cat("PASS: Figure 4I data-prep helper returned expected mapped rows.\n")
