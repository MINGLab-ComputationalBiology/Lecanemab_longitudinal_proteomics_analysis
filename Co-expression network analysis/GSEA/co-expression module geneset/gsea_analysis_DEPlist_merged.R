#!/usr/bin/env Rscript
# Portable GSEA workflow; see the package README.md for inputs and execution order.
# Run from this script directory. Data and output paths are relative to the working directory.
# Statistical settings, ranking rules, NES conventions, plot styles, and output names are preserved.
# Existing console messages and data labels are retained.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(openxlsx)
  library(fgsea)
  library(ggplot2)
})

# Embedded Sunburst hierarchy repair; no external utility file is required.
prepare_module_df_for_sunburst <- function(mdf,
                                           id.col = "module.id",
                                           parent.col = "module.parent") {
  mdf <- as.data.frame(mdf, stringsAsFactors = FALSE)
  if (!all(c(id.col, parent.col) %in% colnames(mdf))) {
    stop("Module table is missing ", paste(c(id.col, parent.col), collapse = " / "), call. = FALSE)
  }

  mdf[[id.col]] <- as.character(mdf[[id.col]])
  mdf[[parent.col]] <- as.character(mdf[[parent.col]])

  virtual_root <- ".__MEGENA_ROOT__"
  valid_ids <- mdf[[id.col]]

  invalid_parent <- is.na(mdf[[parent.col]]) |
    mdf[[parent.col]] == "" |
    mdf[[parent.col]] == "NA"
  orphan_parent <- !invalid_parent & !(mdf[[parent.col]] %in% valid_ids)
  self_parent <- !invalid_parent & mdf[[parent.col]] == mdf[[id.col]]

  fix_idx <- invalid_parent | orphan_parent | self_parent
  if (any(fix_idx, na.rm = TRUE)) {
    mdf[[parent.col]][fix_idx] <- virtual_root
    message(sprintf(
      "Sunburst hierarchy repair: set the parent of %d modules to the virtual root (%s)",
      sum(fix_idx, na.rm = TRUE), virtual_root
    ))
  }

  mdf[mdf[[id.col]] != virtual_root, , drop = FALSE]
}


option_list <- list(
  make_option(c("-d", "--deplist"), type = "character",
              default = "./data/Each_Subgroup_Independent_PrePost_Effects_Summary_MeanGroup.xlsx",
              help = "Differential-protein summary workbook (one comparison per sheet)"),
  make_option(c("-m", "--module"), type = "character",
              default = "./data/MEGENA_module_members.txt",
              help = "Module file containing id and module columns"),
  make_option(c("-t", "--module_table"), type = "character", default = NULL,
              help = "Optional module hierarchy file for Sunburst plots"),
  make_option(c("-o", "--output"), type = "character",
              default = "./output_DEPlist",
              help = "Output root directory (results saved under <output>/<group>/)"),
  make_option(c("-f", "--file_type"), type = "character", default = "auto",
              help = "Input type [auto|subgroup|interaction]; auto detects the type"),
  make_option(c("--include_sheets"), type = "character", default = NULL,
              help = "Comma-separated sheets to analyze; default: all eligible sheets"),
  make_option(c("--exclude_pattern"), type = "character", default = NULL,
              help = "Regular expression for excluded sheet names; default depends on file_type"),
  make_option(c("-r", "--rank_col"), type = "character", default = "t_value",
              help = "GSEA ranking column [default: t_value]"),
  make_option(c("-p", "--padj_threshold"), type = "numeric", default = 0.05,
              help = "GSEA significance threshold [default: 0.05]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$deplist) || is.null(opt$module) || is.null(opt$output)) {
  print_help(opt_parser)
  stop("deplist, module, and output arguments are required!", call. = FALSE)
}

if (!file.exists(opt$deplist)) {
  stop("Differential-protein file not found: ", opt$deplist, call. = FALSE)
}

if (!dir.exists(opt$output)) {
  dir.create(opt$output, recursive = TRUE)
}

sig_threshold <- opt$padj_threshold
file_type <- tolower(opt$file_type)
if (!file_type %in% c("auto", "subgroup", "interaction")) {
  stop("file_type must be auto, subgroup, or interaction.", call. = FALSE)
}

cat("=== Batch module GSEA from DEP results ===\n")
cat("Input file:", opt$deplist, "\n")
cat("Output directory:", opt$output, "\n")
cat("Input type:", file_type, "\n")
cat("Ranking column:", opt$rank_col, "\n")

read_module_file <- function(path) {
  if (grepl("\\.xlsx$", path, ignore.case = TRUE)) {
    module_info <- read.xlsx(path, sheet = 1)
  } else {
    module_info <- fread(path, data.table = FALSE)
  }
  if (ncol(module_info) < 2) {
    stop("Module file requires at least two columns: id, module", call. = FALSE)
  }
  colnames(module_info)[1:2] <- c("id", "module")
  module_info
}

detect_file_type <- function(deplist_path, sheet_names) {
  fname <- basename(deplist_path)
  if (grepl("Interaction", fname, ignore.case = TRUE)) {
    return("interaction")
  }
  if (grepl("Subgroup_Independent", fname, ignore.case = TRUE)) {
    return("subgroup")
  }
  if (any(grepl("Interaction_FullCohort", sheet_names))) {
    return("interaction")
  }
  if (any(grepl("ScatterData", sheet_names))) {
    return("interaction")
  }
  "subgroup"
}

default_exclude_pattern <- function(resolved_file_type) {
  if (resolved_file_type == "interaction") {
    return("ScatterData")
  }
  NULL
}

is_gsea_ready_sheet <- function(dep_df, rank_col) {
  "Protein" %in% names(dep_df) && rank_col %in% names(dep_df)
}

select_sheets_for_gsea <- function(deplist_path, sheet_names, file_type, rank_col,
                                   include_sheets = NULL, exclude_pattern = NULL) {
  resolved_type <- if (file_type == "auto") {
    detect_file_type(deplist_path, sheet_names)
  } else {
    file_type
  }

  if (is.null(exclude_pattern)) {
    exclude_pattern <- default_exclude_pattern(resolved_type)
  }

  if (!is.null(include_sheets) && nzchar(include_sheets)) {
    requested <- trimws(strsplit(include_sheets, ",")[[1]])
    missing <- setdiff(requested, sheet_names)
    if (length(missing) > 0) {
      stop("Requested sheets not found: ", paste(missing, collapse = ", "), call. = FALSE)
    }
    candidate_sheets <- requested
  } else if (resolved_type == "interaction") {
    preferred <- sheet_names[grepl("Interaction_FullCohort", sheet_names)]
    candidate_sheets <- if (length(preferred) > 0) preferred else sheet_names
  } else {
    candidate_sheets <- sheet_names
  }

  if (!is.null(exclude_pattern) && nzchar(exclude_pattern)) {
    candidate_sheets <- candidate_sheets[!grepl(exclude_pattern, candidate_sheets)]
  }

  ready_sheets <- character(0)
  skipped_reason <- list()

  for (sheet in candidate_sheets) {
    dep_df <- as.data.frame(read.xlsx(deplist_path, sheet = sheet))
    if (is_gsea_ready_sheet(dep_df, rank_col)) {
      ready_sheets <- c(ready_sheets, sheet)
    } else {
      skipped_reason[[sheet]] <- paste0(
        "Missing Protein or ", rank_col,
        "(columns: ", paste(names(dep_df), collapse = ", "), "）"
      )
    }
  }

  list(
    resolved_type = resolved_type,
    ready_sheets = ready_sheets,
    skipped_reason = skipped_reason,
    exclude_pattern = exclude_pattern
  )
}

flatten_gsea_df <- function(gsea_df) {
  out <- as.data.frame(gsea_df)
  if ("leadingEdge" %in% names(out) && is.list(out$leadingEdge)) {
    out$leadingEdge <- vapply(
      out$leadingEdge,
      function(x) paste(x, collapse = ";"),
      character(1)
    )
  }
  out
}

build_module_list <- function(module_info, ranked_names, min_size = 5) {
  module_list <- split(module_info$id, module_info$module)
  module_list <- lapply(module_list, function(genes) {
    genes[genes %in% ranked_names]
  })
  module_sizes <- sapply(module_list, length)
  module_list[module_sizes >= min_size]
}

make_ranked_list <- function(dep_df, rank_col) {
  if (!"Protein" %in% names(dep_df)) {
    stop("Differential results must contain the Protein column.", call. = FALSE)
  }
  if (!rank_col %in% names(dep_df)) {
    stop("Ranking column not found in differential results: ", rank_col, call. = FALSE)
  }

  dep_df <- dep_df %>%
    filter(!is.na(Protein), !is.na(.data[[rank_col]])) %>%
    group_by(Protein) %>%
    slice_min(
      order_by = if ("P" %in% names(dep_df)) P else .data[[rank_col]],
      n = 1,
      with_ties = FALSE
    ) %>%
    ungroup()

  ranked_list <- dep_df[[rank_col]]
  names(ranked_list) <- dep_df$Protein
  ranked_list <- ranked_list[!is.na(ranked_list)]
  sort(ranked_list, decreasing = TRUE)
}

save_gsea_tables <- function(gsea_df, dep_df, ranked_list, group_name, out_dir,
                             sig_threshold, rank_col, analysis_type) {
  gsea_output <- gsea_df[, c("pathway", "pval", "padj", "ES", "NES", "size")]
  colnames(gsea_output) <- c("Module", "pvalue", "padj", "ES", "NES", "Size")
  gsea_output$Significance <- ifelse(
    gsea_output$padj < 0.001, "***",
    ifelse(gsea_output$padj < 0.01, "**",
           ifelse(gsea_output$padj < 0.05, "*", ""))
  )
  gsea_output$Direction <- ifelse(
    gsea_output$NES > 0, "Enriched_at_positive_end", "Enriched_at_negative_end"
  )

  write.csv(gsea_output, file.path(out_dir, "gsea_module_results.csv"), row.names = FALSE)
  write.table(
    gsea_output,
    file = file.path(out_dir, "gsea_module_results.txt"),
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  sig_results <- gsea_df[gsea_df$padj < sig_threshold, ]
  if (nrow(sig_results) > 0) {
    sig_output <- sig_results[, c("pathway", "pval", "padj", "ES", "NES", "size")]
    colnames(sig_output) <- c("Module", "pvalue", "padj", "ES", "NES", "Size")
    sig_output$Significance <- ifelse(
      sig_output$padj < 0.001, "***",
      ifelse(sig_output$padj < 0.01, "**",
             ifelse(sig_output$padj < 0.05, "*", ""))
    )
    sig_output$Direction <- ifelse(
      sig_output$NES > 0, "Enriched_at_positive_end", "Enriched_at_negative_end"
    )
    write.csv(sig_output, file.path(out_dir, "gsea_significant_modules.csv"), row.names = FALSE)
  }

  ranked_df <- data.frame(
    Protein = names(ranked_list),
    rank_stat = ranked_list,
    stringsAsFactors = FALSE
  )
  join_cols <- intersect(
    c(
      "Protein", "Raw_Beta", "Std_Beta", "t_value", "P", "FDR",
      "Direction", "Status",
      "Subgroup_N_Patients", "Subgroup_Total_Obs"
    ),
    names(dep_df)
  )
  if (length(join_cols) > 1) {
    ranked_df <- ranked_df %>%
      left_join(dep_df[, join_cols, drop = FALSE], by = "Protein")
  }
  write.csv(ranked_df, file.path(out_dir, "ranked_protein_list.csv"), row.names = FALSE)
  write.csv(dep_df, file.path(out_dir, "dep_input_used.csv"), row.names = FALSE)

  meta_info <- data.frame(
    Group = group_name,
    Analysis_Type = analysis_type,
    Rank_Column = rank_col,
    N_Proteins_Ranked = length(ranked_list),
    N_Modules_Tested = nrow(gsea_df),
    N_Significant_Modules = nrow(sig_results),
    stringsAsFactors = FALSE
  )
  write.csv(meta_info, file.path(out_dir, "analysis_meta.csv"), row.names = FALSE)

  list(gsea_output = gsea_output, sig_results = sig_results)
}

plot_gsea_lollipop <- function(sig_results, group_name, out_dir, sig_threshold, analysis_type) {
  if (nrow(sig_results) == 0) {
    return(invisible(NULL))
  }

  plot_data <- sig_results[, c("pathway", "NES", "padj")]
  colnames(plot_data) <- c("Module", "NES", "padj")
  plot_data <- plot_data[order(plot_data$NES), ]
  plot_data$Module <- factor(plot_data$Module, levels = plot_data$Module)
  plot_data$Direction <- ifelse(plot_data$NES > 0, "Positive NES", "Negative NES")

  subtitle_text <- if (analysis_type == "interaction") {
    paste0("Interaction effect; significant modules (padj < ", sig_threshold, ")")
  } else {
    paste0("Subgroup pre-post effect; significant modules (padj < ", sig_threshold, ")")
  }

  p <- ggplot(plot_data, aes(x = NES, y = Module)) +
    geom_segment(
      aes(x = 0, xend = NES, y = Module, yend = Module, color = Direction),
      linewidth = 1
    ) +
    geom_point(aes(color = Direction, size = -log10(padj))) +
    scale_color_manual(values = c("Positive NES" = "#E74C3C", "Negative NES" = "#3498DB")) +
    scale_size_continuous(name = "-log10(padj)", range = c(3, 8)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    labs(
      title = paste0("GSEA Module Analysis: ", group_name),
      subtitle = subtitle_text,
      x = "Normalized Enrichment Score (NES)",
      y = "Module",
      color = "Direction"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(out_dir, "gsea_module_lollipop.pdf"), p,
         width = 10, height = max(6, nrow(plot_data) * 0.4), limitsize = FALSE)
  ggsave(file.path(out_dir, "gsea_module_lollipop.png"), p,
         width = 10, height = max(6, nrow(plot_data) * 0.4), dpi = 300, limitsize = FALSE)
}

plot_sunburst_if_possible <- function(gsea_output, module_table_path, out_dir, sig_threshold) {
  if (is.null(module_table_path) || !file.exists(module_table_path)) return(invisible(NULL))
  if (!requireNamespace("MEGENA", quietly = TRUE)) return(invisible(NULL))

  suppressPackageStartupMessages(library(MEGENA))
  module_table <- read.delim(module_table_path, header = TRUE, stringsAsFactors = FALSE)

  gsea_summary <- gsea_output %>%
    mutate(
      GSEA_Status = case_when(
        padj < sig_threshold & NES > 0 ~ "Positive_NES",
        padj < sig_threshold & NES < 0 ~ "Negative_NES",
        TRUE ~ "Not_Significant"
      )
    ) %>%
    dplyr::select(Module, NES, padj, GSEA_Status)

  mdf <- module_table %>%
    left_join(gsea_summary, by = c("module.id" = "Module"))
  mdf$NES[is.na(mdf$GSEA_Status)] <- 0
  mdf$GSEA_Status[is.na(mdf$GSEA_Status)] <- "Not_Significant"
  mdf$padj[is.na(mdf$padj)] <- 1
  mdf$GSEA_Status <- factor(
    mdf$GSEA_Status,
    levels = c("Not_Significant", "Positive_NES", "Negative_NES")
  )
  if (exists("prepare_module_df_for_sunburst", mode = "function")) {
    mdf <- prepare_module_df_for_sunburst(mdf, id.col = "module.id", parent.col = "module.parent")
  }

  tryCatch({
    sbobj <- draw_sunburst_wt_fill(
      module.df = mdf,
      feat.col = "GSEA_Status",
      fill.type = "discrete",
      min.angle = 0,
      fill.scale = scale_fill_manual(
        values = c(
          "Not_Significant" = "white",
          "Positive_NES" = "#E74C3C",
          "Negative_NES" = "#3498DB"
        ),
        na.value = "white"
      ),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    ggsave(file.path(out_dir, "gsea_sunburst_status.pdf"), sbobj, width = 10, height = 10)
    ggsave(file.path(out_dir, "gsea_sunburst_status.png"), sbobj, width = 10, height = 10, dpi = 300)
    cat("  Status Sunburst saved.\n")
  }, error = function(e) {
    cat("  Status Sunburst plotting failed:", conditionMessage(e), "\n")
  })

  tryCatch({

    mdf$NES_plot <- ifelse(mdf$padj < sig_threshold, mdf$NES, 0)
    sbobj_nes <- draw_sunburst_wt_fill(
      module.df = mdf,
      feat.col = "NES_plot",
      fill.type = "continuous",
      log.transform = FALSE,
      min.angle = 0,
      fill.scale = scale_fill_gradient2(
        low = "#3498DB",
        mid = "white",
        high = "#E74C3C",
        midpoint = 0,
        name = paste0("NES\n(padj < ", sig_threshold, ")"),
        na.value = "white"
      ),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    ggsave(file.path(out_dir, "gsea_sunburst_NES.pdf"), sbobj_nes, width = 10, height = 10)
    ggsave(file.path(out_dir, "gsea_sunburst_NES.png"), sbobj_nes, width = 10, height = 10, dpi = 300)
    cat("  NES Sunburst saved.\n")
  }, error = function(e) {
    cat("  NES Sunburst plotting failed:", conditionMessage(e), "\n")
  })

  write.csv(mdf, file.path(out_dir, "module_gsea_merged.csv"), row.names = FALSE)
}

run_one_group_gsea <- function(dep_df, group_name, module_list,
                               out_root, rank_col, sig_threshold,
                               module_table_path, analysis_type) {
  out_dir <- file.path(out_root, group_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\n----------------------------------------\n")
  cat("Processing group:", group_name, "\n")
  cat("Analysis type:", analysis_type, "\n")
  cat("Output directory:", out_dir, "\n")

  ranked_list <- make_ranked_list(dep_df, rank_col)
  cat("  Ranked proteins:", length(ranked_list), "\n")
  cat("  Eligible modules:", length(module_list), "\n")

  if (length(ranked_list) < 20 || length(module_list) == 0) {
    warning("Group ", group_name, " has insufficient data; skipping.")
    return(NULL)
  }

  set.seed(42)
  gsea_result <- fgsea(
    pathways = module_list,
    stats = ranked_list,
    minSize = 5,
    maxSize = 500,
    nPermSimple = 10000
  )

  gsea_df <- flatten_gsea_df(gsea_result)
  gsea_df <- gsea_df[order(gsea_df$pval), ]

  saved <- save_gsea_tables(
    gsea_df = gsea_df,
    dep_df = dep_df,
    ranked_list = ranked_list,
    group_name = group_name,
    out_dir = out_dir,
    sig_threshold = sig_threshold,
    rank_col = rank_col,
    analysis_type = analysis_type
  )

  n_sig <- nrow(saved$sig_results)
  cat("  Significant modules (padj <", sig_threshold, "):", n_sig, "\n")

  plot_gsea_lollipop(saved$sig_results, group_name, out_dir, sig_threshold, analysis_type)
  plot_sunburst_if_possible(saved$gsea_output, module_table_path, out_dir, sig_threshold)

  gsea_df$Group <- group_name
  gsea_df$Analysis_Type <- analysis_type
  gsea_df
}

cat("\nReading module information...\n")
module_info <- read_module_file(opt$module)
module_sizes_all <- table(module_info$module)
n_valid_modules <- sum(module_sizes_all >= 5)
cat("Total modules (>=5 proteins):", n_valid_modules, "\n")

module_table_path <- opt$module_table
if (is.null(module_table_path)) {
  default_module_table <- "./data/MEGENA_module_table.txt"
  if (file.exists(default_module_table)) {
    module_table_path <- default_module_table
  }
}

all_sheet_names <- getSheetNames(opt$deplist)
sheet_plan <- select_sheets_for_gsea(
  deplist_path = opt$deplist,
  sheet_names = all_sheet_names,
  file_type = file_type,
  rank_col = opt$rank_col,
  include_sheets = opt$include_sheets,
  exclude_pattern = opt$exclude_pattern
)

resolved_type <- sheet_plan$resolved_type
ready_sheets <- sheet_plan$ready_sheets

cat("Detected input type:", resolved_type, "\n")
cat("Total sheets:", length(all_sheet_names), "\n")
cat("Sheets to analyze:", length(ready_sheets), "\n")
cat("Analyzed sheets:", paste(ready_sheets, collapse = ", "), "\n")

if (length(sheet_plan$skipped_reason) > 0) {
  cat("Skipped sheets:\n")
  for (nm in names(sheet_plan$skipped_reason)) {
    cat("  -", nm, ":", sheet_plan$skipped_reason[[nm]], "\n")
  }
}

if (length(ready_sheets) == 0) {
  stop("No eligible sheets; check input files and file_type / rank_col settings.", call. = FALSE)
}

write.csv(
  data.frame(
    Input_File = basename(opt$deplist),
    Resolved_Type = resolved_type,
    Rank_Column = opt$rank_col,
    Sheet = ready_sheets,
    stringsAsFactors = FALSE
  ),
  file.path(opt$output, "input_sheet_plan.csv"),
  row.names = FALSE
)

all_gsea_results <- list()

for (group_name in ready_sheets) {
  dep_df <- as.data.frame(read.xlsx(opt$deplist, sheet = group_name))
  ranked_list_preview <- make_ranked_list(dep_df, opt$rank_col)
  group_module_list <- build_module_list(module_info, names(ranked_list_preview))

  gsea_df <- tryCatch(
    run_one_group_gsea(
      dep_df = dep_df,
      group_name = group_name,
      module_list = group_module_list,
      out_root = opt$output,
      rank_col = opt$rank_col,
      sig_threshold = sig_threshold,
      module_table_path = module_table_path,
      analysis_type = resolved_type
    ),
    error = function(e) {
      cat("  Group", group_name, "analysis failed:", conditionMessage(e), "\n")
      NULL
    }
  )

  if (!is.null(gsea_df)) {
    all_gsea_results[[group_name]] <- gsea_df
  }
}

if (length(all_gsea_results) > 0) {
  summary_all <- bind_rows(lapply(all_gsea_results, flatten_gsea_df))
  write.csv(summary_all, file.path(opt$output, "all_groups_gsea_summary.csv"), row.names = FALSE)

  sig_summary <- summary_all %>%
    filter(padj < sig_threshold) %>%
    arrange(Analysis_Type, Group, pval)
  write.csv(sig_summary, file.path(opt$output, "all_groups_significant_modules.csv"), row.names = FALSE)

  run_summary <- data.frame(
    Group = names(all_gsea_results),
    Analysis_Type = resolved_type,
    n_modules_tested = vapply(all_gsea_results, nrow, integer(1)),
    n_significant = vapply(all_gsea_results, function(x) sum(x$padj < sig_threshold, na.rm = TRUE), integer(1)),
    stringsAsFactors = FALSE
  )
  write.csv(run_summary, file.path(opt$output, "run_summary_by_group.csv"), row.names = FALSE)

  cat("\n========== Batch analysis complete ==========\n")
  cat("Input type:", resolved_type, "\n")
  cat("Successfully analyzed groups:", length(all_gsea_results), "/", length(ready_sheets), "\n")
  cat("Summary files:\n")
  cat("  - input_sheet_plan.csv\n")
  cat("  - all_groups_gsea_summary.csv\n")
  cat("  - all_groups_significant_modules.csv\n")
  cat("  - run_summary_by_group.csv\n")
  print(run_summary, row.names = FALSE)
} else {
  stop("GSEA failed to complete for all groups.", call. = FALSE)
}
