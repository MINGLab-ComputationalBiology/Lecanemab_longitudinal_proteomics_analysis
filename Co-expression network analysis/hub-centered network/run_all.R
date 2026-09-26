#!/usr/bin/env Rscript
# Run the existing analysis and figure scripts in dependency order.
# Run from this directory. No input data are downloaded or generated here.
args <- commandArgs(trailingOnly = TRUE)
if ("--help" %in% args) {
  cat("Usage: Rscript run_all.R [--check] [--pastel]\n",
      "--check: validate dependencies and input files without running analyses.\n",
      "--pastel: use the pastel variant for the final horizontal TREM2 plot.\n", sep = "")
  quit(status = 0L)
}
unknown <- setdiff(args, c("--check", "--pastel"))
if (length(unknown)) stop("Unknown options: ", paste(unknown, collapse = ", "))

packages <- c("CoDiNA", "data.table", "igraph", "AnnotationDbi", "org.Hs.eg.db",
              "GO.db", "ggplot2", "ggrepel", "readxl", "patchwork", "svglite",
              "ragg", "pdftools", "scales")
scripts <- c("run_codina.R", "analyze_figure_B_twohop_enrichment.R",
             "plot_figure_B_twohop_enrichment.R", "plot_figure_A_fullPFN_lookup.R",
             "plot_TREM2_FigureB_network.R", "plot_TREM2_horizontal_46.R")
inputs <- c("CI/MEGENA_Network.txt", "therapy_paired_post/MEGENA_Network.txt",
            "data/brain_enrichment.rds",
            "Time_0M6M_DeltaNPX_PC1_Adjusted_LMM_Results.xlsx")
missing_packages <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
missing_files <- c(scripts, inputs)[!file.exists(c(scripts, inputs))]
if (length(missing_packages)) message("Missing R packages: ", paste(missing_packages, collapse = ", "))
if (length(missing_files)) message("Missing files relative to the working directory:\n  ",
                                   paste(missing_files, collapse = "\n  "))
codina_dirs <- c("codina_TREM2_2hop", "codina_M93_2hop", "codina_M90_2hop")
occupied <- codina_dirs[vapply(codina_dirs, function(path) {
  dir.exists(path) && length(list.files(path, all.files = TRUE, no.. = TRUE)) > 0L
}, logical(1))]
if (length(occupied)) message("CoDiNA requires new or empty output directories: ",
                              paste(occupied, collapse = ", "))
if (length(missing_packages) || length(missing_files) || length(occupied)) {
  stop("Preflight failed. See README.md; no analysis was started.", call. = FALSE)
}
if (!isTRUE(capabilities("cairo"))) stop("Cairo graphics support is required for PDF export.")
message("Preflight passed. Input schemas and manuscript-specific counts are checked by the analysis scripts.")
if ("--check" %in% args) quit(status = 0L)

rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
run_step <- function(script, options = character()) {
  message("Running: ", paste(c(script, options), collapse = " "))
  status <- system2(rscript, args = shQuote(c(script, options)))
  if (status != 0L) stop("Step failed: ", script, " (exit status ", status, ")")
}
seeds <- c("TREM2", "CD163,CSF1R", "TNFRSF1B,IL18BP,TNFRSF1A,TNFRSF4,CD74,SIRPB1")
for (i in seq_along(seeds)) {
  run_step("run_codina.R", c("--dir", ".", "--kind", "pfn", "--cutoff", "0.33",
                           "--seeds", seeds[i], "--hops", "2", "--neighbor-cutoff", "0.33",
                           "--out", codina_dirs[i]))
}
run_step("analyze_figure_B_twohop_enrichment.R")
# This creates Figure_B_source_data.csv, required by plot_TREM2_FigureB_network.R.
run_step("plot_figure_B_twohop_enrichment.R")
run_step("plot_figure_A_fullPFN_lookup.R")
run_step("plot_TREM2_FigureB_network.R")
run_step("plot_TREM2_horizontal_46.R", if ("--pastel" %in% args) "--pastel" else character())
message("Workflow completed.")
