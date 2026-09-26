#!/usr/bin/env Rscript
# Build a MEGENA network, identify modules, and export module/hub tables.
# Run as a standalone Rscript process; the script clears its environment.
# Example: Rscript build_megena_network_standardized.R root.dir=. data.file=Olink_adjusted_covar_batch_CI_Abeta_pos.csv
# Input: CSV/TSV/TXT, with sample IDs in the first column and proteins in the remaining columns.
# Use relative paths. data.file is interpreted relative to root.dir, not to this script.
# Output: MEGENA_<input_filename_without_extension>/ under root.dir.
# Required packages: MEGENA, data.table, igraph, foreach, doParallel.
# Network parameters, seed placement, file names, and console messages are preserved.

# Clear the R session, preserving the original standalone-script behavior.
rm(list = ls())

suppressPackageStartupMessages({
  library(MEGENA)
  library(data.table)
  library(igraph)
  library(foreach)
  library(doParallel)
})

# Read key=value arguments; data.file is resolved after changing to root.dir.
args <- commandArgs(trailingOnly = TRUE)
parse_kv <- function(x){
  kv <- strsplit(x, "=", fixed = TRUE)[[1]]
  if (length(kv) == 2) return(setNames(list(kv[2]), kv[1])) else return(NULL)
}
arglist <- do.call(c, lapply(args, parse_kv))

# Default to the current working directory; pass relative paths for portable runs.
root.dir <- if (!is.null(arglist[["root.dir"]])) arglist[["root.dir"]] else "."
data.file <- if (!is.null(arglist[["data.file"]])) arglist[["data.file"]] else "NPX_adjusted_remove_sexEduPlate_APOE.csv"

cat("root.dir =", root.dir, "\n")
cat("data.file =", data.file, "\n")

# Set the input root directory.
setwd(root.dir)

# Derive the output directory name from the input filename.
wkdir <- paste("MEGENA", gsub("\\.(tsv|csv|txt)$", "", basename(data.file), ignore.case = TRUE), sep = "_")
if (!dir.exists(wkdir)) dir.create(wkdir, recursive = TRUE)

# Parallel settings; preserve the original maximum of 70 workers.
n.cores <- 70
doPar <- TRUE

# Correlation method and significance thresholds.
method <- "pearson"
FDR.cutoff <- 0.05
module.pval <- 0.05
hub.pval <- 0.05

# Input identifier column (sample IDs when transpose.input is TRUE).
annot.col <- 1

# TRUE: rows are samples and columns are proteins; transpose internally to proteins x samples.
transpose.input <- TRUE

# Optional expression filtering is disabled by default.
enable_filtering <- FALSE

min.sample.expr.frac <- 0.05
min.protein.per.sample <- 100
expr_nonzero_threshold <- 0

# Multiscale clustering parameters.
min.module.size <- 3
n.perm <- 100

# Select the delimiter by extension; TXT uses comma if present in the first line, otherwise tab.
ext <- tolower(tools::file_ext(data.file))

guess_sep_for_txt <- function(f) {

  ln <- readLines(f, n = 1L, warn = FALSE)
  if (length(ln) == 0) return("\t")
  if (grepl(",", ln[1], fixed = TRUE)) return(",") else return("\t")
}

sep <- switch(
  ext,
  "tsv" = "\t",
  "csv" = ",",
  "txt" = guess_sep_for_txt(data.file),
  "\t"
)

message("File extension: ", ext, ", delimiter: '", ifelse(sep == "\t", "\\t", sep), "'")

# Read the expression table without modifying protein column names.
data.Df <- fread(data.file, sep = sep, header = TRUE, data.table = FALSE, check.names = FALSE)

# Separate the numeric expression matrix and identifier column.
expr <- as.matrix(data.Df[, -annot.col, drop = FALSE])
rownms <- as.character(data.Df[[annot.col]])
rm(data.Df)

# Construct datExpr with proteins in rows and samples in columns.
if (transpose.input) {

  rownames(expr) <- rownms
  datExpr <- t(expr)
} else {

  rownames(expr) <- rownms
  datExpr <- expr
}
rm(expr, rownms); gc()

# Optionally filter proteins and samples using the configured expression threshold.
if (enable_filtering) {
  message("Running optional filtering...")

  is_expressed <- !is.na(datExpr) & (datExpr > expr_nonzero_threshold)

  min.samples <- ceiling(ncol(datExpr) * min.sample.expr.frac)
  nc <- rowSums(is_expressed, na.rm = TRUE)
  ii <- which(nc >= min.samples)
  message("Proteins retained: ", length(ii), " / ", nrow(datExpr))

  ng <- colSums(is_expressed[ii, , drop = FALSE], na.rm = TRUE)
  jj <- which(ng >= min.protein.per.sample)
  message("Samples retained: ", length(jj), " / ", ncol(datExpr))

  if (length(ii) < 3 || length(jj) < 3) {
    stop("Too few observations after filtering; relax thresholds or check the input data.")
  }
  datExpr <- datExpr[ii, jj, drop = FALSE]
}

# Write all subsequent output files into the derived output directory.
setwd(wkdir)
message("Working directory: ", file.path(root.dir, wkdir))

# Calculate pairwise correlations and apply the original FDR selection.
set.seed(2026)
message("Computing pairwise correlations and filtering by FDR...")
ijw <- calculate.correlation(
  datExpr = as.matrix(datExpr),
  doPerm = 10,
  method = method,
  FDR.cutoff = FDR.cutoff
)
message("Edges passing the FDR threshold: ", nrow(ijw))
write.table(ijw, file = "MEGENA_correlation_results.txt", sep = "\t",
            row.names = FALSE, col.names = TRUE, quote = FALSE)

# Register a parallel backend only when one is not already active.
if (doPar) {

  cores_to_use <- min(n.cores, parallel::detectCores(logical = TRUE))
  if (foreach::getDoParWorkers() <= 1) {
    cl <- parallel::makeCluster(cores_to_use)
    doParallel::registerDoParallel(cl)
    message("Parallel workers: ", foreach::getDoParWorkers())
  } else {
    message("Existing parallel backend detected; workers: ", foreach::getDoParWorkers())
  }
}

message("Computing PFN...")
# Build the planar filtered network from retained correlations.
el <- calculate.PFN(ijw[, 1:3], doPar = doPar, num.cores = foreach::getDoParWorkers())
write.table(el, file = "MEGENA_Network.txt", sep = "\t",
            row.names = FALSE, col.names = TRUE, quote = FALSE)
rm(ijw); gc()

message("Running multiscale clustering...")
# Construct the graph and run multiscale clustering.
g <- graph.data.frame(el, directed = FALSE)

MEGENA.output <- do.MEGENA(
  g,
  mod.pval = module.pval,
  hub.pval = hub.pval,
  remove.unsig = TRUE,
  min.size = min.module.size,
  max.size = vcount(g)/2,
  doPar = doPar,
  num.cores = foreach::getDoParWorkers(),
  n.perm = n.perm,
  save.output = TRUE
)

save(MEGENA.output, file = "MEGENA_output.RData")

message("Summarizing modules and hubs...")
# Summarize significant modules and hubs.
summary.output <- MEGENA.ModuleSummary(
  MEGENA.output,
  mod.pvalue = module.pval,
  hub.pvalue = hub.pval,
  min.size = min.module.size,
  max.size = vcount(g)/2,
  annot.table = NULL,
  symbol.col = NULL,
  id.col = NULL,
  output.sig = TRUE
)

# Export the module hierarchy table.
if (!is.null(summary.output$module.table)) {
  write.table(summary.output$module.table, file = "MEGENA_module_table.txt",
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Export module membership (id and module columns).
if (!is.null(summary.output$modules)) {
  modules <- summary.output$modules
  member_df <- do.call(rbind, lapply(names(modules), function(m) {
    data.frame(id = modules[[m]], module = m, stringsAsFactors = FALSE)
  }))
  write.table(member_df, file = "MEGENA_module_members.txt",
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# Export significant hubs for each module.
if (!is.null(MEGENA.output$hub.output$module.degreeStat)) {
  hubs <- lapply(
    MEGENA.output$hub.output$module.degreeStat,
    function(x, hp) as.character(x[[1]])[which(x$pvalue < hp)],
    hp = hub.pval
  )
  hub_df <- do.call(rbind, lapply(names(hubs), function(m) {
    if (length(hubs[[m]]) == 0) return(NULL)
    data.frame(module = m, hub_id = hubs[[m]], stringsAsFactors = FALSE)
  }))
  if (!is.null(hub_df)) {
    write.table(hub_df, file = "MEGENA_hubs.txt", sep = "\t",
                quote = FALSE, row.names = FALSE)
  }
}

# Preserve the original backend-inspection block; it does not stop cluster workers.
if (doPar && foreach::getDoParWorkers() > 1) {

  try({
    cl_obj <- getDoParName()

  }, silent = TRUE)

}

message("Done! Outputs saved in: ", file.path(root.dir, wkdir))
