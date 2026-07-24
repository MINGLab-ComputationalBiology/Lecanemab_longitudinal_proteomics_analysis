#!/usr/bin/env Rscript
## V4 protein overlap — ggvenn, SHAP-matched colors, Nature style
suppressPackageStartupMessages({library(ggvenn); library(ggplot2); library(dplyr)})

# Auto-detect output path from script location
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))
V4 <- file.path(script_dir, "..", "output")
cat(sprintf("V4: %s\n", V4))

out_dir <- file.path(V4, "figures_final", "overlap")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
BLUE <- "#2C7BB6"; RED <- "#E41A1C"

read_sel <- function(m) {
  read.csv(file.path(V4, m, "final_selected_markers.csv"), stringsAsFactors = FALSE)$protein
}

bl_cl <- read_sel("baselineCL"); dl_cl <- read_sel("deltaCL")
cl_shared <- intersect(bl_cl, dl_cl)
write.csv(data.frame(protein=cl_shared), file.path(out_dir, "CL_overlap_proteins.csv"), row.names=FALSE)

cl_list <- list("BM" = bl_cl, "LM" = dl_cl)
p1 <- ggvenn(cl_list, fill_color = c(BLUE, RED), stroke_size = 0.3,
             set_name_size = 5.5, text_size = 5, show_percentage = FALSE) +
  theme(plot.margin = margin(10,10,10,10))
ggsave(file.path(out_dir, "overlap_CL.pdf"), p1, width=5, height=4.8, device="pdf")

bl_mmse <- read_sel("baselineMMSE"); dl_mmse <- read_sel("deltaMMSE")
mmse_shared <- intersect(bl_mmse, dl_mmse)
write.csv(data.frame(protein=mmse_shared), file.path(out_dir, "MMSE_overlap_proteins.csv"), row.names=FALSE)

mmse_list <- list("BM" = bl_mmse, "LM" = dl_mmse)
p2 <- ggvenn(mmse_list, fill_color = c(BLUE, RED), stroke_size = 0.3,
             set_name_size = 5.5, text_size = 5, show_percentage = FALSE) +
  theme(plot.margin = margin(10,10,10,10))
ggsave(file.path(out_dir, "overlap_MMSE.pdf"), p2, width=5, height=4.8, device="pdf")

cat("Done:", out_dir, "\n")
