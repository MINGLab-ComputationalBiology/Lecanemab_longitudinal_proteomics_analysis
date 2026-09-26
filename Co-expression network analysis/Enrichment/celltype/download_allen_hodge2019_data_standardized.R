#!/usr/bin/env Rscript
# Download the Allen Hodge2019 atlas files for local use by the enrichment script.
# Usage: Rscript download_allen_hodge2019_data_standardized.R [relative_output_directory]
# Default output: ./allen_hodge2019_data, relative to the working directory.
# Existing files are skipped; download validation and failure handling are unchanged.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args) >= 1) args[1] else "allen_hodge2019_data"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

files <- c(
  data_Hodge2019.rda = "https://raw.githubusercontent.com/AllenInstitute/hodge2019data/master/data/data_Hodge2019.rda",
  metadata_Hodge2019.rda = "https://raw.githubusercontent.com/AllenInstitute/hodge2019data/master/data/metadata_Hodge2019.rda"
)

download_one <- function(url, dest) {
  if (file.exists(dest)) {
    message("Already exists; skipping: ", dest)
    return(invisible(TRUE))
  }
  message("Downloading: ", basename(dest), " ...")
  ok <- tryCatch(
    {
      utils::download.file(url, dest, mode = "wb", quiet = TRUE)
      TRUE
    },
    error = function(e) {
      message("  Failed: ", conditionMessage(e))
      FALSE
    }
  )
  if (!ok || !file.exists(dest) || file.info(dest)$size < 1000) {
    if (file.exists(dest)) unlink(dest)
    stop("Download failed: ", url, call. = FALSE)
  }
  invisible(TRUE)
}

for (nm in names(files)) {
  download_one(files[[nm]], file.path(out_dir, nm))
}

message("\nDone. File directory: ", out_dir)
message("Next, run cell_type_enrichment_merged_standardized.R from its script directory.")
