#!/usr/bin/env Rscript
## V4 GO enrichment for selected markers (hits-based, no hypergeometric)
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(stringr)})

V4 <- Sys.getenv("V4_DIR", unset = "v4_nested_dynamic_M")
out_dir <- file.path(V4, "figures_final", "enrichment")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

models <- c("baselineCL","deltaCL","baselineMMSE","deltaMMSE")

for (model in models) {
  sel <- read.csv(file.path(V4, model, "final_selected_markers.csv"), stringsAsFactors = FALSE)
  cat(sprintf("%s: %d markers\n", model, nrow(sel)))
}
cat("\nNote: GO/KEGG ORA on 10-40 markers is underpowered.\n",
    "Use GSEA (fgsea) on full ranking instead.\n",
    "GSEA results: ", file.path(V4, "figures_final/enrichment/gsea"), "\n")
