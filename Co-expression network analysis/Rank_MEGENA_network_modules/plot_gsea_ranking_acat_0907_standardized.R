#!/usr/bin/env Rscript

# Paths are relative to the working directory; pass relative paths to all file options.
# Example: Rscript plot_gsea_ranking_acat_0907_standardized.R --gsea_dir ./gsea_results --output ./ranking_output
# Optional: --track_map ./track_map.csv --cell_annotation ./cell_annotation.xlsx
# Existing CLI messages, data labels, analysis settings, and output names are preserved.

# Read batch GSEA results from one subdirectory per comparison group.
# Combine GSEA FDR values (padj) using ACAT, rank modules, and draw a fan plot.
# Leave nonsignificant cells unfilled; optionally split Up/Down tracks or supply a track map.
#
# References: enrich_dep.R, plot_ranking_module2.R

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(RColorBrewer)
})

if (!requireNamespace("ACAT", quietly = TRUE)) {
  stop("Install ACAT first: remotes::install_github('yaowuliu/ACAT')", call. = FALSE)
}
if (!requireNamespace("NetWeaver", quietly = TRUE)) {
  stop("Install the NetWeaver package first.", call. = FALSE)
}

library(ACAT)
library(NetWeaver)

option_list <- list(
  make_option(c("-i", "--gsea_dir"), type = "character",
              help = "GSEA result root (one subdirectory per group containing gsea_module_results.csv)"),
  make_option(c("-o", "--output"), type = "character", default = NULL,
              help = "Output prefix or directory; default: gsea_dir"),
  make_option(c("--top_n"), type = "integer", default = 30,
              help = "Number of top modules in the fan plot [default: 30]"),
  make_option(c("--min_groups"), type = "integer", default = 2,
              help = "Minimum number of valid groups for ACAT [default: 2]"),
  make_option(c("--result_file"), type = "character",
              default = "gsea_module_results.csv",
              help = "GSEA result filename in each group subdirectory"),
  make_option(c("--exclude_dirs"), type = "character", default = NULL,
              help = "Comma-separated subdirectory exclusion patterns (regular expressions)"),
  make_option(c("--track_fill"), type = "character", default = "fdr",
              help = "Group-track fill: fdr or nes [default: fdr]"),
  make_option(c("--track_order"), type = "character", default = "direction",
              help = paste(
                "Track order: direction (all Up tracks followed by all Down tracks)",
                "or group (Up then Down within each comparison) [default: direction]"
              )),
  make_option(c("--mirror"), type = "logical", default = TRUE,
              help = paste(
                "Mirror the fan plot to the left while keeping module labels readable",
                "[default: TRUE]"
              )),
  make_option(c("--sort_by"), type = "character", default = "acat",
              help = paste(
                "Module ranking: acat, nes, nes_mean, nes_median,",
                "nes_mean_abs, nes_median_abs [default: acat]"
              )),
  make_option(c("--fdr_cutoff"), type = "double", default = 0.05,
              help = paste(
                "Significance threshold: cells with FDR above this value remain unfilled;",
                "also used for module filtering when track_fill=nes [default: 0.05]"
              )),
  make_option(c("--max_nes"), type = "double", default = NULL,
              help = "Upper limit for NES colors; default: estimated from plotted data"),
  make_option(c("--split_up_down"), type = "logical", default = TRUE,
              help = paste(
                "Split Up/Down into two tracks;",
                "FALSE draws both directions in one track per group [default: TRUE]"
              )),
  make_option(c("--track_map"), type = "character", default = NULL,
              help = paste(
                "Two-column table: first column contains group names (row order determines track order),",
                "second column contains display labels; csv/tsv supported, header optional"
              )),
  make_option(c("--cell_annotation"), type = "character", default = NULL,
              help = paste(
                "Cell-annotation file (xlsx/xls/csv/tsv); adds an innermost",
                "cell-annotation track"
              )),
  make_option(c("--cell_annotation_p_cutoff"), type = "double", default = 0.05,
              help = paste(
                "Cell-annotation Pvalue threshold; select the lowest-Pvalue eligible annotation per module:",
                "Celltype [default: 0.05]"
              ))
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$gsea_dir) || !dir.exists(opt$gsea_dir)) {
  print_help(opt_parser)
  stop("Provide a valid GSEA result directory with --gsea_dir.", call. = FALSE)
}

opt$track_fill <- tolower(opt$track_fill)
opt$track_order <- tolower(opt$track_order)
opt$sort_by <- tolower(opt$sort_by)
if (!opt$track_fill %in% c("fdr", "nes")) {
  stop("--track_fill must be fdr or nes.", call. = FALSE)
}
valid_track_order <- c("direction", "group", "up_down", "by_group")
if (!opt$track_order %in% valid_track_order) {
  stop(
    "--track_order must be direction (or up_down) or group (or by_group).",
    call. = FALSE
  )
}
if (opt$track_order %in% c("up_down")) {
  opt$track_order <- "direction"
}
if (opt$track_order %in% c("by_group")) {
  opt$track_order <- "group"
}
valid_sort_by <- c("acat", "nes", "nes_mean", "nes_median", "nes_mean_abs", "nes_median_abs")
if (!opt$sort_by %in% valid_sort_by) {
  stop(
    "--sort_by must be: ", paste(valid_sort_by, collapse = ", "),
    call. = FALSE
  )
}
if (opt$sort_by == "nes") {
  opt$sort_by <- "nes_mean_abs"
}
if (!is.finite(opt$fdr_cutoff) || opt$fdr_cutoff <= 0 || opt$fdr_cutoff > 1) {
  stop("--fdr_cutoff must be a number in (0, 1].", call. = FALSE)
}
if (!is.null(opt$max_nes) && (!is.finite(opt$max_nes) || opt$max_nes <= 0)) {
  stop("--max_nes must be positive.", call. = FALSE)
}
if (!is.null(opt$track_map) && !nzchar(opt$track_map)) {
  opt$track_map <- NULL
}
if (!is.null(opt$track_map) && !file.exists(opt$track_map)) {
  stop("--track_map file not found: ", opt$track_map, call. = FALSE)
}
if (!is.null(opt$cell_annotation) && !nzchar(opt$cell_annotation)) {
  opt$cell_annotation <- NULL
}
if (!is.null(opt$cell_annotation) && !file.exists(opt$cell_annotation)) {
  stop("--cell_annotation file not found: ", opt$cell_annotation, call. = FALSE)
}
if (!is.finite(opt$cell_annotation_p_cutoff) ||
    opt$cell_annotation_p_cutoff <= 0 || opt$cell_annotation_p_cutoff > 1) {
  stop("--cell_annotation_p_cutoff must be a number in (0, 1].", call. = FALSE)
}

gsea_dir <- opt$gsea_dir
out_dir <- if (is.null(opt$output)) gsea_dir else opt$output
if (!dir.exists(out_dir)) {
  dir.create(out_dir, recursive = TRUE)
}
out_prefix <- if (dir.exists(out_dir) && !grepl("\\.(pdf|tsv|csv)$", out_dir)) {
  file.path(out_dir, "gsea_module_ACAT")
} else {
  tools::file_path_sans_ext(out_dir)
}

cat("=== ACAT ranking and fan plot of GSEA results ===\n")
cat("Input directory:", gsea_dir, "\n")
cat("Output prefix:", out_prefix, "\n")
cat("Group-track fill:", opt$track_fill, "\n")
cat("Group-track order:", opt$track_order, "\n")
cat("Separate Up/Down tracks:", opt$split_up_down, "\n")
cat("Mirrored layout:", opt$mirror, "\n")
cat("Module ranking:", opt$sort_by, "\n")
cat("Significance fill threshold: FDR <=", opt$fdr_cutoff, "\n")
if (!is.null(opt$track_map)) {
  cat("Track mapping table:", opt$track_map, "\n")
}
if (!is.null(opt$cell_annotation)) {
  cat(
    "Cell-annotation file:",
    opt$cell_annotation, "\n"
  )
  cat("Cell-annotation threshold: Pvalue <=", opt$cell_annotation_p_cutoff, "\n")
}
if (opt$track_fill == "nes") {
  cat("NES-mode module filter: any group FDR <=", opt$fdr_cutoff, "\n")
}

# Helper functions
clean_p_for_acat <- function(p_vec) {
  p_vec <- p_vec[is.finite(p_vec)]
  if (length(p_vec) == 0) return(numeric(0))
  pmin(pmax(p_vec, 1e-16), 1 - 1e-16)
}

safe_neglog10 <- function(p) {
  p <- pmax(p, 1e-320)
  -log10(p)
}

make_display_label <- function(group_name) {
  label <- gsub("_", " ", group_name)
  label <- gsub("Interaction FullCohort", "interaction", label, ignore.case = TRUE)
  label <- gsub("Sub ", "", label, ignore.case = TRUE)
  label
}

looks_like_track_map_header <- function(col1, col2 = "") {
  tokens <- c(
    "group", "name", "track", "id", "folder", "analysis",
    "dir", "directory", "sample", "label", "display", "tag", "title"
  )
  c1 <- tolower(trimws(as.character(col1)))
  c2 <- tolower(trimws(as.character(col2)))
  c1 %in% tokens ||
    grepl("group|name|track|folder|analysis|dir", c1) ||
    grepl("^label$|^name$|^display|tag|title|mark", c2)
}

read_track_map <- function(path) {
  first_line <- readLines(path, n = 1, warn = FALSE, encoding = "UTF-8")
  if (length(first_line) == 0 || !nzchar(trimws(first_line))) {
    stop("track_map file is empty: ", path, call. = FALSE)
  }

  sep <- if (grepl("\t", first_line)) {
    "\t"
  } else if (grepl(",", first_line)) {
    ","
  } else {
    ""
  }

  df <- tryCatch(
    utils::read.table(
      path,
      sep = sep,
      header = FALSE,
      stringsAsFactors = FALSE,
      quote = "\"",
      comment.char = "",
      fill = TRUE,
      check.names = FALSE,
      fileEncoding = "UTF-8"
    ),
    error = function(e) {
      utils::read.table(
        path,
        sep = sep,
        header = FALSE,
        stringsAsFactors = FALSE,
        quote = "\"",
        comment.char = "",
        fill = TRUE,
        check.names = FALSE
      )
    }
  )

  if (nrow(df) == 0 || ncol(df) < 1) {
    stop("track_map requires at least one group-name column: ", path, call. = FALSE)
  }

  keep <- nzchar(trimws(as.character(df[[1]])))
  df <- df[keep, , drop = FALSE]
  if (nrow(df) == 0) {
    stop("track_map has no valid rows: ", path, call. = FALSE)
  }

  col2_first <- if (ncol(df) >= 2) df[1, 2] else ""
  if (looks_like_track_map_header(df[1, 1], col2_first)) {
    df <- df[-1, , drop = FALSE]
  }
  if (nrow(df) == 0) {
    stop("track_map has no data after removing the header: ", path, call. = FALSE)
  }

  group <- trimws(as.character(df[[1]]))
  if (ncol(df) >= 2) {
    label <- apply(df[, -1, drop = FALSE], 1, function(x) {
      x <- trimws(as.character(x))
      paste(x[nzchar(x) & !is.na(x)], collapse = " ")
    })
    label[!nzchar(label)] <- group[!nzchar(label)]
  } else {
    label <- group
  }

  out <- data.frame(group = group, label = label, stringsAsFactors = FALSE)
  out <- out[nzchar(out$group), , drop = FALSE]
  if (anyDuplicated(out$group)) {
    stop(
      "Duplicate group names in track_map: ",
      paste(unique(out$group[duplicated(out$group)]), collapse = ", "),
      call. = FALSE
    )
  }
  out
}

find_column_ignore_case <- function(df, candidates) {
  idx <- match(tolower(candidates), tolower(names(df)), nomatch = 0L)
  idx <- idx[idx > 0L]
  if (length(idx) == 0L) NA_character_ else names(df)[idx[1]]
}

read_cell_annotation <- function(path, pvalue_cutoff = 0.05) {
  ext <- tolower(tools::file_ext(path))

  if (ext %in% c("xlsx", "xls")) {
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop(
        "Reading Excel annotations requires readxl; install it with install.packages('readxl')",
        call. = FALSE
      )
    }
    sheets <- readxl::excel_sheets(path)
    # Prefer full results so P-value filtering is not restricted by prior FDR filtering.
    preferred <- c(
      "Enrichment_All", "Enrichment_Subclass_Detail", "Enrichment_FDR_0_05"
    )
    sheet_order <- c(intersect(preferred, sheets), setdiff(sheets, preferred))
    annotation_df <- NULL
    annotation_sheet <- NULL
    for (sheet in sheet_order) {
      candidate <- as.data.frame(
        readxl::read_excel(path, sheet = sheet), stringsAsFactors = FALSE
      )
      required <- c(
        find_column_ignore_case(candidate, c("Module", "module", "pathway")),
        find_column_ignore_case(candidate, c("Celltype", "celltype", "cell_type")),
        find_column_ignore_case(candidate, c("Pvalue", "pvalue", "p_value", "P.Value"))
      )
      if (all(!is.na(required))) {
        annotation_df <- candidate
        annotation_sheet <- sheet
        break
      }
    }
    if (is.null(annotation_df)) {
      stop(
        "No Excel sheet contains all required columns (Module, Celltype, Pvalue): ", path,
        call. = FALSE
      )
    }
    cat("Cell-annotation sheet:", annotation_sheet, "\n")
  } else if (ext == "csv") {
    annotation_df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    annotation_df <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    stop("--cell_annotation supports only xlsx/xls/csv/tsv/txt files.", call. = FALSE)
  }

  module_col <- find_column_ignore_case(
    annotation_df, c("Module", "module", "pathway")
  )
  celltype_col <- find_column_ignore_case(
    annotation_df, c("Celltype", "celltype", "cell_type")
  )
  pvalue_col <- find_column_ignore_case(
    annotation_df, c("Pvalue", "pvalue", "p_value", "P.Value")
  )
  if (any(is.na(c(module_col, celltype_col, pvalue_col)))) {
    stop("Cell-annotation file must contain Module, Celltype, and Pvalue columns.", call. = FALSE)
  }

  out <- annotation_df %>%
    transmute(
      module = trimws(as.character(.data[[module_col]])),
      celltype = trimws(as.character(.data[[celltype_col]])),
      annotation_pvalue = suppressWarnings(as.numeric(.data[[pvalue_col]]))
    ) %>%
    filter(
      nzchar(module), nzchar(celltype),
      is.finite(annotation_pvalue), annotation_pvalue <= pvalue_cutoff
    ) %>%
    arrange(module, annotation_pvalue, celltype) %>%
    group_by(module) %>%
    slice_head(n = 1) %>%
    ungroup()

  if (nrow(out) == 0L) {
    warning(
      "No valid cell-annotation records with Pvalue <= ", pvalue_cutoff,
      "; all track entries will be shown as unannotated.",
      call. = FALSE
    )
  }
  out
}

make_annotation_colors <- function(celltypes) {
  celltypes <- sort(unique(celltypes[nzchar(celltypes) & !is.na(celltypes)]))
  if (length(celltypes) == 0L) return(setNames(character(0), character(0)))
  base_cols <- c(


    brewer.pal(8, "Set2")
  )
  cols <- if (length(celltypes) <= length(base_cols)) {
    base_cols[seq_along(celltypes)]
  } else {
    colorRampPalette(base_cols)(length(celltypes))
  }
  setNames(cols, celltypes)
}

apply_track_map <- function(group_names, track_map) {
  missing <- setdiff(track_map$group, group_names)
  unused <- setdiff(group_names, track_map$group)
  if (length(missing) > 0) {
    warning(
      "Unmatched groups in track_map were skipped: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
  if (length(unused) > 0) {
    cat(
      "Groups absent from track_map are excluded from ACAT and plotting: ",
      paste(unused, collapse = ", "), "\n", sep = ""
    )
  }

  keep <- track_map$group %in% group_names
  if (!any(keep)) {
    stop("No groups in track_map match the GSEA results.", call. = FALSE)
  }

  list(
    group_names = track_map$group[keep],
    display_labels = track_map$label[keep]
  )
}

discover_gsea_groups <- function(root_dir, result_file, exclude_pattern = NULL) {
  subdirs <- list.dirs(root_dir, recursive = FALSE, full.names = TRUE)
  if (length(subdirs) == 0) {
    return(list())
  }

  found <- list()
  for (d in subdirs) {
    group_name <- basename(d)
    if (!is.null(exclude_pattern) && nzchar(exclude_pattern)) {
      if (grepl(exclude_pattern, group_name)) next
    }
    result_path <- file.path(d, result_file)
    alt_path <- sub("\\.csv$", ".txt", result_path)
    if (file.exists(result_path)) {
      found[[group_name]] <- result_path
    } else if (file.exists(alt_path)) {
      found[[group_name]] <- alt_path
    }
  }
  found[order(names(found))]
}

read_one_gsea_result <- function(path, group_name) {
  if (grepl("\\.csv$", path, ignore.case = TRUE)) {
    df <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    df <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  }

  module_col <- intersect(c("Module", "module", "pathway"), names(df))[1]
  padj_col <- intersect(c("padj", "FDR", "fdr", "adj.P.Val"), names(df))[1]
  nes_col <- intersect(c("NES", "nes"), names(df))[1]
  if (is.na(module_col) || is.na(padj_col)) {
    stop("File is missing Module/pathway or padj/FDR columns: ", path, call. = FALSE)
  }

  df %>%
    transmute(
      module = .data[[module_col]],
      padj = suppressWarnings(as.numeric(.data[[padj_col]])),
      nes = if (is.na(nes_col)) {
        NA_real_
      } else {
        suppressWarnings(as.numeric(.data[[nes_col]]))
      }
    ) %>%
    filter(!is.na(module), !is.na(padj)) %>%
    group_by(module) %>%
    slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(group = group_name)
}

build_acat_table <- function(group_results, min_groups = 2) {
  long_df <- bind_rows(group_results)

  wide_padj <- long_df %>%
    dplyr::select(module, group, padj) %>%
    pivot_wider(names_from = group, values_from = padj, names_prefix = "FDR_")

  wide_nes <- long_df %>%
    dplyr::select(module, group, nes) %>%
    pivot_wider(names_from = group, values_from = nes, names_prefix = "NES_")

  wide_df <- wide_padj %>%
    left_join(wide_nes, by = "module")

  p_cols <- grep("^FDR_", names(wide_df), value = TRUE)

  wide_df %>%
    mutate(
      p_vec_clean = pmap(
        .l = as.list(dplyr::select(., all_of(p_cols))),
        function(...) clean_p_for_acat(c(...))
      ),
      n_groups_valid = map_int(p_vec_clean, length),
      p_ACAT = map2_dbl(
        p_vec_clean, n_groups_valid,
        function(pv, n) if (n >= min_groups) ACAT(pv) else NA_real_
      )
    ) %>%
    mutate(
      negLog10_pACAT = safe_neglog10(p_ACAT),
      FDR_ACAT = p.adjust(p_ACAT, method = "BH")
    ) %>%
    dplyr::select(-p_vec_clean)
}

get_track_y <- function(track_id) {
  rc.get.coordinates(track_id, 1, 1)$y[1]
}

build_signed_heatmap <- function(module_data, p_cols, nes_cols,
                                 direction = c("up", "down", "both"),
                                 fill_by = c("fdr", "nes"), max_value = 25,
                                 fdr_cutoff = 0.05) {
  direction <- match.arg(direction)
  fill_by <- match.arg(fill_by)
  nes_mat <- as.matrix(module_data[, nes_cols, drop = FALSE])
  storage.mode(nes_mat) <- "numeric"
  fdr_mat <- as.matrix(module_data[, p_cols, drop = FALSE])
  storage.mode(fdr_mat) <- "numeric"
  sig <- is.finite(fdr_mat) & fdr_mat <= fdr_cutoff

  if (fill_by == "nes") {
    mat <- nes_mat
    if (direction == "up") {
      mat[mat <= 0 | is.na(mat)] <- 0
    } else if (direction == "down") {
      mat[mat >= 0 | is.na(mat)] <- 0
      mat <- abs(mat)
    }
    mat[!is.finite(mat)] <- 0
    mat[!sig] <- 0
    mat[mat > max_value] <- max_value
    mat[mat < -max_value] <- -max_value
    return(t(mat))
  }

  signed_mat <- safe_neglog10(fdr_mat)
  if (direction == "up") {
    signed_mat[nes_mat <= 0 | is.na(nes_mat)] <- 0
  } else if (direction == "down") {
    signed_mat[nes_mat >= 0 | is.na(nes_mat)] <- 0
  } else {
    signed_mat <- signed_mat * sign(nes_mat)
    signed_mat[is.na(nes_mat) | !is.finite(nes_mat) | nes_mat == 0] <- 0
  }
  signed_mat[!sig] <- 0
  signed_mat[!is.finite(signed_mat)] <- 0
  signed_mat[signed_mat > max_value] <- max_value
  signed_mat[signed_mat < -max_value] <- -max_value
  t(signed_mat)
}

nice_ceil <- function(x, step = 0.5) {
  if (!is.finite(x) || x <= 0) return(step)
  ceiling(x / step) * step
}

compute_nes_heat_max <- function(module_data, nes_cols, direction = c("up", "down", "both"),
                                 manual_max = NULL, fallback_max = 2,
                                 fdr_cutoff = 0.05, p_cols = NULL) {
  direction <- match.arg(direction)
  if (!is.null(manual_max)) {
    return(as.numeric(manual_max))
  }

  nes_mat <- as.matrix(module_data[, nes_cols, drop = FALSE])
  storage.mode(nes_mat) <- "numeric"
  if (!is.null(p_cols)) {
    fdr_mat <- as.matrix(module_data[, p_cols, drop = FALSE])
    storage.mode(fdr_mat) <- "numeric"
    sig <- is.finite(fdr_mat) & fdr_mat <= fdr_cutoff
  } else {
    sig <- is.finite(nes_mat)
  }

  if (direction == "up") {
    vals <- nes_mat[sig & is.finite(nes_mat) & nes_mat > 0]
  } else if (direction == "down") {
    vals <- abs(nes_mat[sig & is.finite(nes_mat) & nes_mat < 0])
  } else {
    vals <- abs(nes_mat[sig & is.finite(nes_mat) & nes_mat != 0])
  }

  if (length(vals) == 0) {
    return(fallback_max)
  }

  nice_ceil(max(stats::quantile(vals, 0.95, na.rm = TRUE), fallback_max * 0.5))
}

make_heat_legend <- function(max_value) {
  signif(c(0, max_value / 2, max_value), 3)
}

filter_significant_any_group <- function(module_data, group_names, fdr_cutoff = 0.05) {
  p_cols <- paste0("FDR_", group_names)
  missing_cols <- setdiff(p_cols, names(module_data))
  if (length(missing_cols) > 0) {
    stop("Missing columns for significance filtering: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  fdr_mat <- as.matrix(module_data[, p_cols, drop = FALSE])
  storage.mode(fdr_mat) <- "numeric"
  keep <- apply(fdr_mat, 1, function(x) any(is.finite(x) & x <= fdr_cutoff))
  module_data[keep, , drop = FALSE]
}

compute_nes_sort_score <- function(nes_df, sort_by) {
  nes_mat <- as.matrix(nes_df)
  storage.mode(nes_mat) <- "numeric"

  score <- switch(
    sort_by,
    nes_mean = apply(nes_mat, 1, function(x) mean(x, na.rm = TRUE)),
    nes_median = apply(nes_mat, 1, function(x) stats::median(x, na.rm = TRUE)),
    nes_mean_abs = rowMeans(abs(nes_mat), na.rm = TRUE),
    nes_median_abs = apply(nes_mat, 1, function(x) stats::median(abs(x), na.rm = TRUE)),
    stop("Unknown NES ranking method: ", sort_by, call. = FALSE)
  )
  ifelse(is.finite(score), score, -Inf)
}

sort_module_data <- function(module_data, group_names,
                             sort_by = c("acat", "nes_mean", "nes_median",
                                         "nes_mean_abs", "nes_median_abs")) {
  sort_by <- match.arg(sort_by)
  if (sort_by == "acat") {
    return(module_data %>% arrange(desc(negLog10_pACAT), p_ACAT))
  }

  nes_cols <- paste0("NES_", group_names)
  missing_cols <- setdiff(nes_cols, names(module_data))
  if (length(missing_cols) > 0) {
    stop("Missing columns for NES ranking: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  nes_sort_score <- compute_nes_sort_score(
    module_data[, nes_cols, drop = FALSE],
    sort_by
  )

  module_data %>%
    mutate(nes_sort_score = nes_sort_score) %>%
    arrange(desc(nes_sort_score), module) %>%
    dplyr::select(-nes_sort_score)
}

sort_by_uses_nes <- function(sort_by) {
  sort_by != "acat"
}

sort_by_label <- function(sort_by) {
  switch(
    sort_by,
    acat = "ACAT",
    nes_mean = "NES mean",
    nes_median = "NES median",
    nes_mean_abs = "NES mean |.|",
    nes_median_abs = "NES median |.|",
    sort_by
  )
}

prepare_acat_export <- function(df) {
  df %>%
    dplyr::select(where(~ !is.list(.x)))
}

# Place module labels outside the arc and keep mirrored labels upright.
plot_module_id_labels <- function(modules, track.id = 1, cex = 0.9,
                                  mirror = FALSE, col = "black") {
  for (chr in modules) {
    pos_raw <- rc.get.coordinates(
      track.id, Pos = 50, Chr = chr,
      innerSide = FALSE, adjust.origin = FALSE
    )
    pos_plot <- rc.get.coordinates(
      track.id, Pos = 50, Chr = chr,
      innerSide = FALSE, adjust.origin = TRUE
    )
    deg <- atan2(pos_raw$y[1], pos_raw$x[1]) * 180 / pi
    deg <- (deg %% 360 + 360) %% 360

    # Rotate labels on the left semicircle by 180 degrees to keep them upright.
    srt <- deg
    if (deg > 90 && deg < 270) {
      srt <- deg + 180
    }

    # Place labels outside the fan: right for the original layout, left when mirrored.
    text_pos <- if (mirror) 2 else 4
    text(
      pos_plot$x[1], pos_plot$y[1],
      labels = chr,
      col = col,
      srt = srt,
      cex = cex,
      pos = text_pos,
      offset = 0.15
    )
  }
}

plot_gsea_fan <- function(module_data, group_names, out_pdf, top_n = 30,
                          track_fill = c("fdr", "nes"),
                          track_order = c("direction", "group"),
                          sort_by = c("acat", "nes_mean", "nes_median",
                                      "nes_mean_abs", "nes_median_abs"),
                          fdr_cutoff = 0.05, max_nes = NULL,
                          split_up_down = TRUE,
                          display_labels = NULL,
                          cell_annotation = NULL,
                          mirror = TRUE, slice_size = 135) {
  track_fill <- match.arg(track_fill)
  track_order <- match.arg(track_order)
  sort_by <- match.arg(sort_by)
  mirror <- isTRUE(mirror)
  split_up_down <- isTRUE(split_up_down)
  if (is.null(display_labels)) {
    display_labels <- vapply(
      group_names, make_display_label, character(1), USE.NAMES = FALSE
    )
  }
  if (length(display_labels) != length(group_names)) {
    stop("display_labels and group_names must have the same length.", call. = FALSE)
  }

  if (track_fill == "nes") {
    n_before <- nrow(module_data)
    module_data <- filter_significant_any_group(
      module_data, group_names, fdr_cutoff = fdr_cutoff
    )
    cat(
      "NES fill mode: any group FDR <=", fdr_cutoff,
      "Retained", nrow(module_data), "/", n_before, "modules\n"
    )
    if (nrow(module_data) == 0) {
      stop(
        "No module in any group satisfies FDR <= ", fdr_cutoff,
        "; cannot plot.", call. = FALSE
      )
    }
  }

  module_data <- sort_module_data(module_data, group_names, sort_by = sort_by)

  n_take <- min(top_n, nrow(module_data))

  module_data <- module_data %>%
    slice_head(n = n_take) %>%
    mutate(
      moduleRankingOrder = dplyr::row_number(),
      ranking_score = sqrt(1 / moduleRankingOrder)
    )

  if (nrow(module_data) == 0) {
    stop("No modules available for plotting.", call. = FALSE)
  }

  n_modules <- nrow(module_data)
  if (n_modules <= 12) {
    module_colors <- brewer.pal(max(3, n_modules), "Set3")
  } else {
    module_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_modules)
  }
  module_data$BandColor <- module_colors

  # Reverse modules and rotate the fan left; keep rank 1 at the top and retain module colors.
  if (mirror) {
    module_data <- module_data[rev(seq_len(nrow(module_data))), , drop = FALSE]
  }

  n_groups <- length(group_names)
  p_cols <- paste0("FDR_", group_names)
  nes_cols <- paste0("NES_", group_names)
  missing_cols <- setdiff(c(p_cols, nes_cols), names(module_data))
  if (length(missing_cols) > 0) {
    stop("Missing columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  cyto <- data.frame(
    Chr = module_data$module,
    Start = 1,
    End = 100,
    BandColor = module_data$BandColor,
    stringsAsFactors = FALSE
  )

  nCol <- 60
  colfuncHeatUp <- colorRampPalette(c("white", "red"))
  colfuncHeatDown <- colorRampPalette(c("white", "blue"))
  colfuncHeatBoth <- colorRampPalette(c("blue", "white", "red"))

  # Map colors to a fixed limit to prevent NetWeaver from rescaling each track separately.
  map_heat_colors <- function(mat, palette, max_value) {
    if (!is.finite(max_value) || max_value <= 0) {
      max_value <- 1
    }
    idx <- pmax(
      1L,
      pmin(
        length(palette),
        as.integer(floor(as.matrix(mat) * length(palette) / max_value))
      )
    )
    matrix(
      palette[idx],
      nrow = nrow(mat),
      ncol = ncol(mat),
      dimnames = dimnames(mat)
    )
  }
  map_diverging_heat_colors <- function(mat, palette, max_value) {
    if (!is.finite(max_value) || max_value <= 0) {
      max_value <- 1
    }
    n <- length(palette)
    mid <- as.integer(round((n + 1) / 2))
    raw <- as.matrix(mat)
    idx <- as.integer(round((raw / max_value) * (mid - 1) + mid))
    idx <- pmax(1L, pmin(n, idx))
    idx[!is.finite(raw) | abs(raw) < 1e-12] <- mid
    matrix(
      palette[idx],
      nrow = nrow(raw),
      ncol = ncol(raw),
      dimnames = dimnames(raw)
    )
  }

  heat_track_start <- 5
  heatmapUpCols <- NULL
  heatmapDownCols <- NULL
  heatmapBothCols <- NULL

  if (split_up_down) {
    if (track_fill == "nes") {
      maxHeatValueUp <- compute_nes_heat_max(
        module_data, nes_cols, "up",
        manual_max = max_nes, fdr_cutoff = fdr_cutoff, p_cols = p_cols
      )
      maxHeatValueDown <- compute_nes_heat_max(
        module_data, nes_cols, "down",
        manual_max = max_nes, fdr_cutoff = fdr_cutoff, p_cols = p_cols
      )
      heat_legend_up <- make_heat_legend(maxHeatValueUp)
      heat_legend_down <- make_heat_legend(maxHeatValueDown)
      heat_title_up <- "NES (+)"
      heat_title_down <- "NES (-)"
    } else {
      maxHeatValueUp <- 25
      maxHeatValueDown <- 25
      heat_legend_up <- make_heat_legend(maxHeatValueUp)
      heat_legend_down <- heat_legend_up
      heat_title_up <- expression(paste(-log[10], "(FDR), Up"))
      heat_title_down <- expression(paste(-log[10], "(FDR), Down"))
    }

    heatmapUp <- build_signed_heatmap(
      module_data, p_cols, nes_cols, "up",
      fill_by = track_fill, max_value = maxHeatValueUp,
      fdr_cutoff = fdr_cutoff
    )
    heatmapDown <- build_signed_heatmap(
      module_data, p_cols, nes_cols, "down",
      fill_by = track_fill, max_value = maxHeatValueDown,
      fdr_cutoff = fdr_cutoff
    )
    colnames(heatmapUp) <- module_data$module
    colnames(heatmapDown) <- module_data$module
    heatmapUpCols <- map_heat_colors(heatmapUp, colfuncHeatUp(nCol), maxHeatValueUp)
    heatmapDownCols <- map_heat_colors(heatmapDown, colfuncHeatDown(nCol), maxHeatValueDown)

    if (track_fill == "nes") {
      cat(
        "NES legend range: Up 0 -", maxHeatValueUp,
        ", Down 0 -", maxHeatValueDown, "\n"
      )
    }

    if (track_order == "direction") {
      track_meta <- data.frame(
        track_id = heat_track_start + seq_len(2 * n_groups) - 1L,
        direction = rep(c("up", "down"), each = n_groups),
        group_idx = rep(seq_len(n_groups), times = 2L),
        stringsAsFactors = FALSE
      )
    } else {
      track_meta <- data.frame(
        track_id = heat_track_start + seq_len(2 * n_groups) - 1L,
        direction = rep(c("up", "down"), times = n_groups),
        group_idx = rep(seq_len(n_groups), each = 2L),
        stringsAsFactors = FALSE
      )
    }
  } else {
    if (track_fill == "nes") {
      maxHeatValueBoth <- compute_nes_heat_max(
        module_data, nes_cols, "both",
        manual_max = max_nes, fdr_cutoff = fdr_cutoff, p_cols = p_cols
      )
      heat_legend_both <- signif(c(-maxHeatValueBoth, 0, maxHeatValueBoth), 3)
      heat_title_both <- "NES"
    } else {
      maxHeatValueBoth <- 25
      heat_legend_both <- c(-25, 0, 25)
      heat_title_both <- expression(paste("signed ", -log[10], "(FDR)"))
    }

    heatmapBoth <- build_signed_heatmap(
      module_data, p_cols, nes_cols, "both",
      fill_by = track_fill, max_value = maxHeatValueBoth,
      fdr_cutoff = fdr_cutoff
    )
    colnames(heatmapBoth) <- module_data$module
    heatmapBothCols <- map_diverging_heat_colors(
      heatmapBoth, colfuncHeatBoth(nCol), maxHeatValueBoth
    )

    if (track_fill == "nes") {
      cat("NES legend range: ", -maxHeatValueBoth, " - ", maxHeatValueBoth, "\n", sep = "")
    }

    track_meta <- data.frame(
      track_id = heat_track_start + seq_len(n_groups) - 1L,
      direction = rep("both", n_groups),
      group_idx = seq_len(n_groups),
      stringsAsFactors = FALSE
    )
  }
  cell_track_id <- if (is.null(cell_annotation)) {
    NA_integer_
  } else {
    max(track_meta$track_id) + 1L
  }
  num_tracks <- if (is.na(cell_track_id)) max(track_meta$track_id) else cell_track_id

  annotation_colors <- NULL
  annotation_legend_colors <- NULL
  if (!is.null(cell_annotation)) {
    annotation_celltype <- cell_annotation$celltype[
      match(module_data$module, cell_annotation$module)
    ]
    annotation_palette <- make_annotation_colors(annotation_celltype)
    annotation_colors <- unname(annotation_palette[annotation_celltype])
    annotation_colors[is.na(annotation_colors)] <- "white"
    annotation_colors <- matrix(
      annotation_colors,
      nrow = 1,
      dimnames = list("cell_annotation", module_data$module)
    )
    used_celltypes <- names(annotation_palette)
    annotation_legend_colors <- annotation_palette[used_celltypes]
    if (any(is.na(annotation_celltype))) {
      annotation_legend_colors <- c(
        annotation_legend_colors,
        "No significant annotation" = "white"
      )
    }
  }

  slice_rotate <- if (mirror) (360 - slice_size) %% 360 else 0

  pdf(out_pdf, width = 12, height = 12)

  rc.initialize(
    cyto,
    num.tracks = num_tracks,
    params = list(
      chr.padding = 0.2,
      slice.size = slice_size,
      slice.rotate = slice_rotate
    )
  )
  params <- rc.get.params()
  params$track.height <- 0.08
  rc.reset.params(params)
  rc.plot.area(size = 1)

  # Draw module labels explicitly to keep mirrored labels outside the arc.
  rc.plot.ideogram(
    track.ids = 1:2,
    plot.band = TRUE,
    plot.chromosome.id = FALSE,
    track.border = NA,
    polygon.border = NA
  )
  plot_module_id_labels(
    modules = cyto$Chr,
    track.id = 1,
    cex = 0.9,
    mirror = mirror,
    col = "black"
  )

  Rank <- data.frame(
    Chr = cyto$Chr,
    Start = cyto$Start,
    End = cyto$End,
    Score = module_data$ranking_score,
    stringsAsFactors = FALSE
  )
  maxScore <- max(Rank$Score, na.rm = TRUE)
  Rank$col <- colorRampPalette(c("white", "purple"))(nCol)[
    pmax(1, floor(Rank$Score * nCol / maxScore))
  ]

  rc.plot.histogram(
    Rank,
    track.id = 4,
    data.col = "Score",
    color.col = "col",
    fixed.height = FALSE,
    custom.track.height = params$track.height * 2,
    polygon.border = NA,
    track.border = NA,
    track.color = "white"
  )

  # Draw tracks in track_order; color.gradient = NULL uses the supplied color matrix.
  for (i in seq_len(nrow(track_meta))) {
    g_idx <- track_meta$group_idx[i]
    dir_i <- track_meta$direction[i]
    if (dir_i == "up") {
      heat_row <- heatmapUpCols[g_idx, , drop = FALSE]
    } else if (dir_i == "down") {
      heat_row <- heatmapDownCols[g_idx, , drop = FALSE]
    } else {
      heat_row <- heatmapBothCols[g_idx, , drop = FALSE]
    }
    rownames(heat_row) <- paste0(dir_i, "_", group_names[g_idx])
    rc.plot.heatmap(
      heat_row,
      track_meta$track_id[i],
      color.gradient = NULL,
      track.color = "white",
      track.border = "#999999",
      polygon.border = NA
    )
  }

  if (!is.na(cell_track_id)) {
    rc.plot.heatmap(
      annotation_colors,
      cell_track_id,
      color.gradient = NULL,
      track.color = "white",
      track.border = "#999999",
      polygon.border = NA
    )
  }

  y.cor <- rc.get.coordinates(1, 1, 1)$y[1] - 0.5
  # Place legends in the open region opposite the fan.
  if (mirror) {
    x.cor <- -params$radius * 0.9
    legend_step <- -0.8
    label_x <- params$radius * 0.82
    label_pos <- 2
  } else {
    x.cor <- params$radius * 0.5
    legend_step <- 0.8
    label_x <- -params$radius * 0.82
    label_pos <- 4
  }
  bht <- 1.0
  bwt <- 0.25

  ranking_title <- if (sort_by_uses_nes(sort_by)) {
    paste0(sort_by_label(sort_by), "\nRanking")
  } else {
    "ACAT\nRanking"
  }

  if (split_up_down) {
    rc.plot.grColLegend(
      x.cor, y.cor,
      colfuncHeatUp(nCol),
      at = c(1, floor(nCol / 2), nCol),
      legend = heat_legend_up,
      title = heat_title_up,
      width = bwt,
      height = bht,
      cex.text = 0.8
    )
    rc.plot.grColLegend(
      x.cor + legend_step, y.cor,
      colfuncHeatDown(nCol),
      at = c(1, floor(nCol / 2), nCol),
      legend = heat_legend_down,
      title = heat_title_down,
      width = bwt,
      height = bht,
      cex.text = 0.8
    )
    ranking_x <- x.cor + 2 * legend_step
  } else {
    rc.plot.grColLegend(
      x.cor, y.cor,
      colfuncHeatBoth(nCol),
      at = c(1, floor(nCol / 2), nCol),
      legend = heat_legend_both,
      title = heat_title_both,
      width = bwt,
      height = bht,
      cex.text = 0.8
    )
    ranking_x <- x.cor + legend_step
  }

  rc.plot.grColLegend(
    ranking_x, y.cor,
    colorRampPalette(c("white", "purple"))(nCol),
    at = c(1, floor(nCol / 2), nCol),
    legend = signif(c(0, maxScore / 2, maxScore), 2),
    title = ranking_title,
    width = bwt,
    height = bht,
    cex.text = 0.8
  )

  if (!is.na(cell_track_id) && length(annotation_legend_colors) > 0L) {
    legend(
      if (mirror) "bottomright" else "bottomleft",
      legend = names(annotation_legend_colors),
      fill = unname(annotation_legend_colors),
      title = "Cell annotation",
      border = NA,
      bty = "n",
      cex = 0.72,
      ncol = if (length(annotation_legend_colors) > 8L) 2 else 1,
      inset = 0.01
    )
  }

  label_cex <- if (n_groups > 6) 0.62 else 0.72

  text(
    x = label_x, y = get_track_y(2),
    labels = "1. Network modules", pos = label_pos, cex = label_cex, font = 2
  )
  text(
    x = label_x, y = get_track_y(4),
    labels = if (sort_by_uses_nes(sort_by)) {
      paste0("2. ", sort_by_label(sort_by), " module ranking")
    } else {
      "2. ACAT module ranking"
    },
    pos = label_pos, cex = label_cex, font = 2
  )

  for (i in seq_len(nrow(track_meta))) {
    g_idx <- track_meta$group_idx[i]
    dir_i <- track_meta$direction[i]
    if (dir_i == "both") {
      track_label <- paste0(i + 2, ". ", display_labels[g_idx])
    } else {
      dir_tag <- if (dir_i == "up") "Up" else "Down"
      track_label <- paste0(i + 2, ". [", dir_tag, "] ", display_labels[g_idx])
    }
    text(
      x = label_x,
      y = get_track_y(track_meta$track_id[i]),
      labels = track_label,
      pos = label_pos,
      cex = label_cex
    )
  }
  if (!is.na(cell_track_id)) {
    text(
      x = label_x,
      y = get_track_y(cell_track_id),
      labels = paste0(nrow(track_meta) + 3L, ". Cell annotation"),
      pos = label_pos,
      cex = label_cex
    )
  }

  dev.off()

  invisible(module_data)
}

# 1. Discover GSEA results for each group
group_files <- discover_gsea_groups(
  root_dir = gsea_dir,
  result_file = opt$result_file,
  exclude_pattern = opt$exclude_dirs
)

if (length(group_files) == 0) {
  stop(
    "No subdirectories containing ", opt$result_file, " were found under:\n", gsea_dir,
    call. = FALSE
  )
}

if (!is.null(opt$track_map)) {
  track_map <- read_track_map(opt$track_map)
  mapped <- apply_track_map(names(group_files), track_map)
  group_files <- group_files[mapped$group_names]
  display_labels <- mapped$display_labels
} else {
  display_labels <- vapply(
    names(group_files), make_display_label, character(1), USE.NAMES = FALSE
  )
}

cat("Found", length(group_files), "comparison groups:\n")
for (i in seq_along(group_files)) {
  cat(
    sprintf(
      "  - %s [%s] : %s\n",
      names(group_files)[i],
      display_labels[i],
      group_files[[i]]
    )
  )
}

# 2. Read and combine results
group_results <- lapply(names(group_files), function(gn) {
  read_one_gsea_result(group_files[[gn]], gn)
})
names(group_results) <- names(group_files)

acat_table <- build_acat_table(group_results, min_groups = opt$min_groups)
group_names <- names(group_files)

acat_sorted <- acat_table %>%
  arrange(desc(negLog10_pACAT), p_ACAT) %>%
  prepare_acat_export()

write_tsv(acat_sorted, paste0(out_prefix, "_enrichment_ACAT.tsv"))
write.csv(acat_sorted, paste0(out_prefix, "_enrichment_ACAT.csv"), row.names = FALSE)

cat("\nACAT tables saved:\n")
cat("  -", paste0(out_prefix, "_enrichment_ACAT.tsv\n"))
cat("  -", paste0(out_prefix, "_enrichment_ACAT.csv\n"))

sig_n <- sum(acat_sorted$FDR_ACAT < 0.05, na.rm = TRUE)
cat("Modules with FDR_ACAT < 0.05:", sig_n, "\n")

cell_annotation <- if (is.null(opt$cell_annotation)) {
  NULL
} else {
  read_cell_annotation(
    opt$cell_annotation,
    pvalue_cutoff = opt$cell_annotation_p_cutoff
  )
}
if (!is.null(cell_annotation)) {
  matched_n <- sum(acat_sorted$module %in% cell_annotation$module)
  cat(
    "Modules with significant cell annotations:", nrow(cell_annotation),
    "; matched to ACAT modules:", matched_n, "\n"
  )
}

# 3. Draw the fan plot
split_tag <- if (isTRUE(opt$split_up_down)) "split" else "combined"
fan_pdf <- paste0(
  out_prefix, "_comparison_upDown_fan_",
  "fill_", opt$track_fill,
  "_order_", if (isTRUE(opt$split_up_down)) opt$track_order else "combined",
  "_split_", split_tag,
  "_mirror_", ifelse(opt$mirror, "yes", "no"),
  "_sort_", opt$sort_by, ".pdf"
)
plotted <- plot_gsea_fan(
  module_data = acat_sorted,
  group_names = group_names,
  out_pdf = fan_pdf,
  top_n = opt$top_n,
  track_fill = opt$track_fill,
  track_order = opt$track_order,
  sort_by = opt$sort_by,
  fdr_cutoff = opt$fdr_cutoff,
  max_nes = opt$max_nes,
  split_up_down = opt$split_up_down,
  display_labels = display_labels,
  cell_annotation = cell_annotation,
  mirror = opt$mirror
)

cat("\nFan plot saved:", fan_pdf, "\n")
cat("Modules displayed:", nrow(plotted), "\n")
cat("Done.\n")
