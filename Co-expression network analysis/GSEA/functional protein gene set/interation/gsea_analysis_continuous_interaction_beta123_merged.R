#!/usr/bin/env Rscript
# Portable GSEA workflow; see the package README.md for inputs and execution order.
# Run from this script directory. Data and output paths are relative to the working directory.
# Statistical settings, ranking rules, NES conventions, plot styles, and output names are preserved.
# Existing console messages and data labels are retained.

# Despite the folder name, this script tests module gene sets from an id/module table.
# Analyze interaction effects only; generic t_value must represent the interaction.

suppressPackageStartupMessages({
  library(optparse)
  library(data.table)
  library(dplyr)
  library(openxlsx)
  library(fgsea)
  library(ggplot2)
  library(readr)
  library(RColorBrewer)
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
  make_option(c("-x", "--xlsx"), type = "character",
              default = "./data/Olink_Time_MMSEChange_Interaction_LMM_All_Effects(1).xlsx",
              help = "Single multi-sheet interaction LMM result workbook"),
  make_option(c("-d", "--dep_dir"), type = "character", default = NULL,
              help = "Directory input mode: continuous-interaction DEP results (one analysis per xlsx)"),
  make_option(c("-m", "--module"), type = "character",
              default = "./data/MEGENA_module_members.txt",
              help = "Module membership file (id, module)"),
  make_option(c("-t", "--module_table"), type = "character", default = NULL,
              help = "Optional module hierarchy file for Sunburst"),
  make_option(c("-o", "--output"), type = "character",
              default = "./output_gsea_Time_MMSEChange",
              help = "Output root directory"),
  make_option(c("--include_sheets"), type = "character",
              default = "Time_x_Change",
              help = "Comma-separated sheets to analyze in workbook mode"),
  make_option(c("--include_files"), type = "character", default = NULL,
              help = "Directory input mode: comma-separated xlsx files to analyze"),
  make_option(c("-r", "--rank_col"), type = "character", default = "auto",
              help = "GSEA ranking column; auto selects the corresponding t statistic [default: auto]"),
  make_option(c("-p", "--padj_threshold"), type = "numeric", default = 0.05,
              help = "GSEA significance threshold")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

xlsx_path <- opt$xlsx
use_xlsx_mode <- !is.null(xlsx_path) && nzchar(xlsx_path) && file.exists(xlsx_path)
use_dir_mode <- !is.null(opt$dep_dir) && nzchar(opt$dep_dir) && dir.exists(opt$dep_dir)

if (!use_xlsx_mode && !use_dir_mode) {
  print_help(opt_parser)
  stop("Provide a valid interaction workbook with --xlsx or a valid directory with --dep_dir.", call. = FALSE)
}

if (!dir.exists(opt$output)) {
  dir.create(opt$output, recursive = TRUE)
}

sig_threshold <- opt$padj_threshold

cat("=== Continuous-variable interaction GSEA ===\n")
if (use_xlsx_mode) {
  cat("Input file:", xlsx_path, "\n")
  cat("Analyzed sheets:", opt$include_sheets, "\n")
} else {
  cat("Input directory:", opt$dep_dir, "\n")
}
cat("Output directory:", opt$output, "\n")
cat("Ranking column:", opt$rank_col, "\n")

read_module_file <- function(path) {
  if (grepl("\\.xlsx$", path, ignore.case = TRUE)) {
    module_info <- read.xlsx(path, sheet = 1)
  } else {
    module_info <- fread(path, data.table = FALSE)
  }
  colnames(module_info)[1:2] <- c("id", "module")
  module_info
}

flatten_gsea_df <- function(gsea_df) {
  out <- as.data.frame(gsea_df)
  if ("leadingEdge" %in% names(out) && is.list(out$leadingEdge)) {
    out$leadingEdge <- vapply(out$leadingEdge, paste, collapse = ";", character(1))
  }
  out
}

pick_first_col <- function(available, candidates) {
  hit <- candidates[candidates %in% available]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

infer_interaction_title <- function(file_stem) {
  nm <- tolower(file_stem)
  if (grepl("clchang|cl_change|clchange", nm)) {
    return("Time x CL_change (continuous)")
  }
  if (grepl("mmse", nm)) {
    return("Time x MMSE_change (continuous)")
  }
  if (grepl("tau|baselinetau", nm)) {
    return("Time x Baseline_Tau (continuous)")
  }
  if (grepl("multivariable|independent", nm)) {
    return("Independent multivariable interaction")
  }
  gsub("_", " ", file_stem)
}

resolve_effect_spec <- function(analysis_name, df_names, rank_col_opt = "auto") {
  nm <- tolower(analysis_name)
  if (grepl("time[ _]main|change[ _]main|main[ _]effect", nm)) {
    stop("Only interaction effects are supported.", call. = FALSE)
  }
  if (!rank_col_opt %in% c("auto", "Interaction_Std_t", "Interaction_Raw_t", "t_value")) {
    stop("Select an interaction t-statistic column.", call. = FALSE)
  }

  if (grepl("time_x_change|time.?x.?change|time_x_|interaction", nm) &&
      !grepl("time_main|change_main", nm)) {
    spec <- list(
      effect = "interaction",
      title = "Time x MMSE_change (continuous interaction)",
      rank_candidates = c("Interaction_Std_t", "Interaction_Raw_t", "t_value"),
      p_candidates = c("Interaction_Std_P", "Interaction_Raw_P", "P"),
      fdr_candidates = c("Interaction_FDR", "Interaction_Std_FDR", "Interaction_Raw_FDR", "FDR"),
      pos_dir = "Modifier_enhances_treatment_response",
      neg_dir = "Modifier_suppresses_treatment_response"
    )
  } else {
    spec <- list(
      effect = "generic",
      title = infer_interaction_title(analysis_name),
      rank_candidates = c("t_value", "Interaction_Std_t", "Interaction_Raw_t"),
      p_candidates = c("P", "Interaction_Std_P", "Interaction_Raw_P"),
      fdr_candidates = c("FDR", "Interaction_FDR"),
      pos_dir = "Modifier_enhances_treatment_response",
      neg_dir = "Modifier_suppresses_treatment_response"
    )
  }

  if (!is.null(rank_col_opt) && nzchar(rank_col_opt) && !identical(rank_col_opt, "auto")) {
    spec$rank_col <- rank_col_opt
  } else {
    spec$rank_col <- pick_first_col(df_names, spec$rank_candidates)
  }
  spec$p_col <- pick_first_col(df_names, spec$p_candidates)
  spec$fdr_col <- pick_first_col(df_names, spec$fdr_candidates)
  spec
}

discover_dep_xlsx <- function(dep_dir, include_files = NULL) {
  all_xlsx <- list.files(dep_dir, pattern = "\\.xlsx$", full.names = TRUE, ignore.case = TRUE)
  if (length(all_xlsx) == 0) {
    return(character(0))
  }

  if (!is.null(include_files) && nzchar(include_files)) {
    requested <- trimws(strsplit(include_files, ",")[[1]])
    matched <- character(0)
    for (req in requested) {
      hit <- all_xlsx[basename(all_xlsx) == req | tools::file_path_sans_ext(basename(all_xlsx)) == req]
      if (length(hit) == 0) {
        stop("Requested file not found: ", req, call. = FALSE)
      }
      matched <- c(matched, hit[1])
    }
    return(matched)
  }

  sort(all_xlsx)
}

discover_analysis_jobs <- function(xlsx_path = NULL, include_sheets = NULL,
                                   dep_dir = NULL, include_files = NULL) {
  jobs <- list()

  if (!is.null(xlsx_path) && nzchar(xlsx_path) && file.exists(xlsx_path)) {
    sheet_names <- openxlsx::getSheetNames(xlsx_path)
    requested <- if (!is.null(include_sheets) && nzchar(include_sheets)) {
      trimws(strsplit(include_sheets, ",")[[1]])
    } else {
      sheet_names[grepl("time_x_|interaction", sheet_names, ignore.case = TRUE)]
    }
    if (any(grepl("main[ _]effect|time[ _]main|change[ _]main", requested, ignore.case = TRUE))) {
      stop("Only interaction sheets are supported.", call. = FALSE)
    }
    missing <- setdiff(requested, sheet_names)
    if (length(missing) > 0) {
      stop("Requested sheets not found: ", paste(missing, collapse = ", "),
           "; available: ", paste(sheet_names, collapse = ", "), call. = FALSE)
    }
    for (sheet in requested) {
      jobs[[length(jobs) + 1]] <- list(
        path = xlsx_path,
        sheet = sheet,
        analysis_name = sheet
      )
    }
    return(jobs)
  }

  dep_files <- discover_dep_xlsx(dep_dir, include_files)
  for (f in dep_files) {
    jobs[[length(jobs) + 1]] <- list(
      path = f,
      sheet = 1,
      analysis_name = tools::file_path_sans_ext(basename(f))
    )
  }
  jobs
}

read_interaction_dep <- function(path, sheet = 1, rank_col, p_col = NA_character_,
                                 fdr_col = NA_character_) {
  df <- as.data.frame(read.xlsx(path, sheet = sheet))
  protein_col <- intersect(c("Protein", "protein", "id"), names(df))[1]
  if (is.na(protein_col)) {
    stop("File is missing the Protein column: ", path, " [", sheet, "]", call. = FALSE)
  }
  if (!rank_col %in% names(df)) {
    stop("Missing ranking column ", rank_col, ": ", path, " [", sheet, "]",
         "; available columns: ", paste(names(df), collapse = ", "), call. = FALSE)
  }

  order_col <- if (!is.na(p_col) && p_col %in% names(df)) {
    p_col
  } else if (!is.na(fdr_col) && fdr_col %in% names(df)) {
    fdr_col
  } else {
    rank_col
  }

  out <- df %>%
    rename(Protein = all_of(protein_col)) %>%
    mutate(
      Protein = as.character(Protein),
      rank_stat = suppressWarnings(as.numeric(.data[[rank_col]])),
      order_stat = suppressWarnings(as.numeric(.data[[order_col]]))
    ) %>%
    filter(!is.na(Protein), !is.na(rank_stat)) %>%
    group_by(Protein) %>%
    slice_min(order_by = order_stat, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    as.data.frame()

  out
}

make_ranked_list <- function(dep_df, rank_col = "rank_stat") {
  ranked_list <- dep_df[[rank_col]]
  names(ranked_list) <- dep_df$Protein
  ranked_list <- ranked_list[!is.na(ranked_list)]
  sort(ranked_list, decreasing = TRUE)
}

build_module_list <- function(module_info, ranked_names, min_size = 5) {
  module_list <- split(module_info$id, module_info$module)
  module_list <- lapply(module_list, function(genes) genes[genes %in% ranked_names])
  module_sizes <- sapply(module_list, length)
  module_list[module_sizes >= min_size]
}

plot_gsea_lollipop <- function(sig_results, title_text, subtitle_text, out_dir, file_prefix) {
  if (nrow(sig_results) == 0) return(invisible(NULL))

  plot_data <- sig_results[, c("pathway", "NES", "padj")]
  colnames(plot_data) <- c("Module", "NES", "padj")
  plot_data <- plot_data[order(plot_data$NES), ]
  plot_data$Module <- factor(plot_data$Module, levels = plot_data$Module)
  plot_data$Direction <- ifelse(plot_data$NES > 0, "Positive NES", "Negative NES")

  p <- ggplot(plot_data, aes(x = NES, y = Module)) +
    geom_segment(aes(x = 0, xend = NES, y = Module, yend = Module, color = Direction), linewidth = 1) +
    geom_point(aes(color = Direction, size = -log10(padj))) +
    scale_color_manual(values = c("Positive NES" = "#E74C3C", "Negative NES" = "#3498DB")) +
    scale_size_continuous(name = "-log10(padj)", range = c(3, 8)) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
    labs(
      title = title_text,
      subtitle = subtitle_text,
      x = "Normalized Enrichment Score (NES)",
      y = "Module",
      color = "Direction"
    ) +
    theme_bw() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 13, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 9),
      legend.position = "right",
      panel.grid.minor = element_blank()
    )

  ggsave(file.path(out_dir, paste0(file_prefix, ".pdf")), p,
         width = 10, height = max(6, nrow(plot_data) * 0.4), limitsize = FALSE)
  ggsave(file.path(out_dir, paste0(file_prefix, ".png")), p,
         width = 10, height = max(6, nrow(plot_data) * 0.4), dpi = 300, limitsize = FALSE)
}

plot_sunburst_if_possible <- function(gsea_output, module_table_path, out_dir, sig_threshold) {
  if (is.null(module_table_path) || !file.exists(module_table_path)) {
    cat("  Skipping Sunburst: no valid --module_table / MEGENA_module_table.txt supplied\n")
    return(invisible(NULL))
  }
  if (!requireNamespace("MEGENA", quietly = TRUE)) {
    cat("  Skipping Sunburst: MEGENA is not installed\n")
    return(invisible(NULL))
  }

  suppressPackageStartupMessages({
    library(MEGENA)
    library(ggplot2)
  })
  module_table <- read.delim(module_table_path, header = TRUE, stringsAsFactors = FALSE)

  if (!"Module" %in% names(gsea_output) && "pathway" %in% names(gsea_output)) {
    gsea_output$Module <- gsea_output$pathway
  }
  needed <- c("Module", "NES", "padj")
  if (!all(needed %in% names(gsea_output))) {
    cat("  Skipping Sunburst: missing columns ",
        paste(setdiff(needed, names(gsea_output)), collapse = ", "), "\n", sep = "")
    return(invisible(NULL))
  }

  cat("  Drawing Sunburst (module_table =", basename(module_table_path), ")...\n")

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

  mdf$GSEA_Status <- factor(
    as.character(mdf$GSEA_Status),
    levels = c("Not_Significant", "Positive_NES", "Negative_NES")
  )
  mdf$NES_plot <- ifelse(mdf$padj <= sig_threshold, mdf$NES, 0)

  tryCatch({
    sb_status <- draw_sunburst_wt_fill(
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
        na.value = "white",
        drop = FALSE
      ),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    stem <- file.path(out_dir, "gsea_sunburst_status")
    if (exists("save_sunburst_ggplot", mode = "function")) {
      save_sunburst_ggplot(sb_status, stem, width = 10, height = 10)
    } else {
      ggsave(paste0(stem, ".pdf"), plot = sb_status, width = 10, height = 10)
      ggsave(paste0(stem, ".png"), plot = sb_status, width = 10, height = 10, dpi = 300)
    }
    cat("  Status Sunburst saved: gsea_sunburst_status.pdf/.png\n")
  }, error = function(e) {
    cat("  Status Sunburst failed:", conditionMessage(e), "\n")
  })

  tryCatch({
    sb_nes <- draw_sunburst_wt_fill(
      module.df = mdf,
      feat.col = "NES_plot",
      fill.type = "continuous",
      min.angle = 0,
      log.transform = FALSE,
      fill.scale = scale_fill_gradient2(
        low = "#3498DB", mid = "white", high = "#E74C3C",
        midpoint = 0,
        name = paste0("NES\n(padj <= ", sig_threshold, ")"),
        na.value = "white"
      ),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    stem <- file.path(out_dir, "gsea_sunburst_NES")
    if (exists("save_sunburst_ggplot", mode = "function")) {
      save_sunburst_ggplot(sb_nes, stem, width = 10, height = 10)
    } else {
      ggsave(paste0(stem, ".pdf"), plot = sb_nes, width = 10, height = 10)
      ggsave(paste0(stem, ".png"), plot = sb_nes, width = 10, height = 10, dpi = 300)
    }
    cat("  NES Sunburst saved: gsea_sunburst_NES.pdf/.png\n")
  }, error = function(e) {
    cat("  NES Sunburst failed:", conditionMessage(e), "\n")
  })

  write.csv(mdf, file.path(out_dir, "module_gsea_merged.csv"), row.names = FALSE)
}

run_one_interaction_gsea <- function(job, module_info, module_table_path,
                                     out_root, rank_col_opt, sig_threshold) {
  dep_path <- job$path
  sheet <- job$sheet
  analysis_name <- job$analysis_name

  preview <- as.data.frame(read.xlsx(dep_path, sheet = sheet, rows = 1:2))
  spec <- resolve_effect_spec(analysis_name, names(preview), rank_col_opt)
  rank_col <- spec$rank_col
  if (is.na(rank_col) || !nzchar(rank_col)) {
    stop("Unable to identify a ranking column for ", analysis_name, ".", call. = FALSE)
  }

  interaction_title <- spec$title
  out_dir <- file.path(out_root, analysis_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\n----------------------------------------\n")
  cat("Analysis:", analysis_name, "\n")
  cat("Effect:", interaction_title, "\n")
  cat("Sheet:", as.character(sheet), "\n")
  cat("Ranking column:", rank_col, "\n")
  cat("Output:", out_dir, "\n")

  dep_df <- read_interaction_dep(
    dep_path,
    sheet = sheet,
    rank_col = rank_col,
    p_col = spec$p_col,
    fdr_col = spec$fdr_col
  )
  ranked_list <- make_ranked_list(dep_df, "rank_stat")
  group_module_list <- build_module_list(module_info, names(ranked_list))

  cat("  Ranked proteins:", length(ranked_list), "\n")
  cat("  Eligible modules:", length(group_module_list), "\n")

  if (length(ranked_list) < 20 || length(group_module_list) == 0) {
    warning("Insufficient data; skipping: ", analysis_name)
    return(NULL)
  }

  set.seed(42)
  gsea_result <- fgsea(
    pathways = group_module_list,
    stats = ranked_list,
    minSize = 5,
    maxSize = 500,
    nPermSimple = 10000
  )

  gsea_df <- flatten_gsea_df(gsea_result)
  gsea_df <- gsea_df[order(gsea_df$pval), ]

  gsea_output <- gsea_df[, c("pathway", "pval", "padj", "ES", "NES", "size")]
  colnames(gsea_output) <- c("Module", "pvalue", "padj", "ES", "NES", "Size")
  gsea_output$Significance <- ifelse(
    gsea_output$padj < 0.001, "***",
    ifelse(gsea_output$padj < 0.01, "**",
           ifelse(gsea_output$padj < 0.05, "*", ""))
  )
  gsea_output$Direction <- ifelse(
    gsea_output$NES > 0,
    spec$pos_dir,
    spec$neg_dir
  )

  write.csv(gsea_output, file.path(out_dir, "gsea_module_results.csv"), row.names = FALSE)
  write.table(gsea_output, file.path(out_dir, "gsea_module_results.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  sig_results <- gsea_df[gsea_df$padj < sig_threshold, ]
  cat("  Significant modules (padj <", sig_threshold, "):", nrow(sig_results), "\n")

  if (nrow(sig_results) > 0) {
    sig_output <- gsea_output[gsea_output$padj < sig_threshold, ]
    write.csv(sig_output, file.path(out_dir, "gsea_significant_modules.csv"), row.names = FALSE)
  }

  ranked_df <- data.frame(Protein = names(ranked_list), rank_stat = ranked_list, stringsAsFactors = FALSE)
  join_cols <- intersect(
    c(
      "Protein", "N_Subjects", "N_Observations",
      "Time_Raw_Beta", "Time_Std_Beta", "Time_Raw_t", "Time_Std_t", "Time_Raw_P", "Time_FDR",
      "Change_Raw_Beta", "Change_Std_Beta", "Change_Raw_t", "Change_Std_t", "Change_Raw_P", "Change_FDR",
      "Interaction_Raw_Beta", "Interaction_Std_Beta", "Interaction_Raw_t", "Interaction_Std_t",
      "Interaction_Raw_P", "Interaction_FDR",
      "Raw_Beta", "Std_Beta", "Delta_Beta", "t_value", "P", "FDR", "Group"
    ),
    names(dep_df)
  )
  if (length(join_cols) > 1) {
    ranked_df <- ranked_df %>% left_join(dep_df[, join_cols, drop = FALSE], by = "Protein")
  }
  write.csv(ranked_df, file.path(out_dir, "ranked_protein_list.csv"), row.names = FALSE)
  write.csv(dep_df, file.path(out_dir, "interaction_dep_input_used.csv"), row.names = FALSE)

  write.csv(
    data.frame(
      Analysis = analysis_name,
      Interaction = interaction_title,
      Source_File = basename(dep_path),
      Sheet = as.character(sheet),
      Rank_Column = rank_col,
      P_Column = spec$p_col,
      FDR_Column = spec$fdr_col,
      N_Proteins = length(ranked_list),
      N_Modules_Tested = nrow(gsea_df),
      N_Significant_Modules = nrow(sig_results),
      stringsAsFactors = FALSE
    ),
    file.path(out_dir, "analysis_meta.csv"),
    row.names = FALSE
  )

  subtitle <- paste0(
    "Module GSEA; ranked by ", rank_col,
    "; padj < ", sig_threshold
  )
  if (nrow(sig_results) > 0) {
    plot_gsea_lollipop(
      sig_results, paste0("GSEA: ", interaction_title),
      subtitle, out_dir, "gsea_module_lollipop"
    )
  } else {
    plot_gsea_lollipop(
      gsea_df, paste0("GSEA: ", interaction_title),
      paste0("No significant modules; ", subtitle),
      out_dir, "gsea_module_lollipop_all"
    )
  }

  plot_sunburst_if_possible(gsea_output, module_table_path, out_dir, sig_threshold)

  gsea_df$Analysis <- analysis_name
  gsea_df$Interaction <- interaction_title
  gsea_df$Rank_Column <- rank_col
  gsea_df
}

module_info <- read_module_file(opt$module)
module_sizes_all <- table(module_info$module)
cat("Total modules (>=5 proteins):", sum(module_sizes_all >= 5), "\n")

module_table_path <- opt$module_table
if (is.null(module_table_path)) {
  default_candidates <- c(
    "./data/MEGENA_module_table.txt",
    "./data/MEGENA_module_table.txt"
  )
  for (p in default_candidates) {
    if (file.exists(p)) {
      module_table_path <- p
      break
    }
  }
}
if (is.null(module_table_path)) {
  cat("Warning: MEGENA_module_table.txt not found; skipping Sunburst.\n")
} else {
  cat("Sunburst module_table:", module_table_path, "\n")
}

jobs <- discover_analysis_jobs(
  xlsx_path = if (use_xlsx_mode) xlsx_path else NULL,
  include_sheets = opt$include_sheets,
  dep_dir = if (use_dir_mode && !use_xlsx_mode) opt$dep_dir else NULL,
  include_files = opt$include_files
)
if (length(jobs) == 0) {
  stop("No eligible sheets or xlsx files found.", call. = FALSE)
}

cat("Will analyze", length(jobs), "effects:\n")
for (job in jobs) {
  cat("  -", job$analysis_name, " (", basename(job$path), " / sheet=", job$sheet, ")\n", sep = "")
}

module_list_all <- split(module_info$id, module_info$module)
cat("Total module definitions:", length(module_list_all), "\n")
all_results <- list()

for (job in jobs) {
  gsea_df <- tryCatch(
    run_one_interaction_gsea(
      job = job,
      module_info = module_info,
      module_table_path = module_table_path,
      out_root = opt$output,
      rank_col_opt = opt$rank_col,
      sig_threshold = sig_threshold
    ),
    error = function(e) {
      cat("  Failed:", job$analysis_name, "-", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(gsea_df)) {
    all_results[[job$analysis_name]] <- gsea_df
  }
}

if (length(all_results) == 0) {
  stop("All analyses failed to complete.", call. = FALSE)
}

summary_all <- bind_rows(lapply(all_results, flatten_gsea_df))
write.csv(summary_all, file.path(opt$output, "all_continuous_interaction_gsea_summary.csv"), row.names = FALSE)

run_summary <- data.frame(
  Analysis = names(all_results),
  Interaction = vapply(all_results, function(x) unique(x$Interaction)[1], character(1)),
  Rank_Column = vapply(all_results, function(x) unique(x$Rank_Column)[1], character(1)),
  n_modules_tested = vapply(all_results, nrow, integer(1)),
  n_significant = vapply(all_results, function(x) sum(x$padj < sig_threshold, na.rm = TRUE), integer(1)),
  stringsAsFactors = FALSE
)
write.csv(run_summary, file.path(opt$output, "run_summary_by_analysis.csv"), row.names = FALSE)

cat("\n========== Complete ==========\n")
cat("Successful analyses:", length(all_results), "/", length(jobs), "\n")
cat("Summary:\n")
cat("  - all_continuous_interaction_gsea_summary.csv\n")
cat("  - run_summary_by_analysis.csv\n")
print(run_summary, row.names = FALSE)
