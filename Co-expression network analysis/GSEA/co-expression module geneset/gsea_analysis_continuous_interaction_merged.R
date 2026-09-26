#!/usr/bin/env Rscript
# Portable GSEA workflow; see the package README.md for inputs and execution order.
# Run from this script directory. Data and output paths are relative to the working directory.
# Statistical settings, ranking rules, NES conventions, plot styles, and output names are preserved.
# Existing console messages and data labels are retained.

# --reverse_nes_groups reverses NES in main exports; *_origin.* retains original NES.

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
  make_option(c("-d", "--dep_dir"), type = "character",
              default = "./data/interaction",
              help = "Continuous-interaction DEP directory (one analysis per xlsx)"),
  make_option(c("-m", "--module"), type = "character",
              default = "./data/MEGENA_module_members.txt",
              help = "Module membership file (id, module)"),
  make_option(c("-t", "--module_table"), type = "character", default = NULL,
              help = "Optional module hierarchy file for Sunburst"),
  make_option(c("-o", "--output"), type = "character",
              default = "./output_continuous_interaction",
              help = "Output root directory"),
  make_option(c("--include_files"), type = "character", default = NULL,
              help = "Comma-separated xlsx files to analyze; default: all xlsx files in the directory"),
  make_option(c("--reverse_nes_groups"), type = "character", default = NULL,
              help = "Comma-separated groups for NES reversal in plots and main tables; original NES is saved as *_origin.*; use file stems or unique phenotype suffixes such as BaselineTau,MMSEchange"),
  make_option(c("-r", "--rank_col"), type = "character", default = "t_value",
              help = "GSEA ranking column [default: t_value]"),
  make_option(c("-p", "--padj_threshold"), type = "numeric", default = 0.05,
              help = "GSEA significance threshold")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if (is.null(opt$dep_dir) || !dir.exists(opt$dep_dir)) {
  print_help(opt_parser)
  stop("Provide a valid interaction DEP directory with --dep_dir.", call. = FALSE)
}

if (!dir.exists(opt$output)) {
  dir.create(opt$output, recursive = TRUE)
}

sig_threshold <- opt$padj_threshold
dep_dir <- opt$dep_dir

cat("=== Continuous-variable interaction GSEA ===\n")
cat("Input directory:", dep_dir, "\n")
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

resolve_reverse_nes_groups <- function(spec, dep_files) {
  if (is.null(spec) || !nzchar(trimws(spec))) return(character(0))
  requested <- trimws(strsplit(spec, ",", fixed = TRUE)[[1]])
  if (any(!nzchar(requested))) {
    stop("--reverse_nes_groups contains an empty group name.", call. = FALSE)
  }
  stems <- tools::file_path_sans_ext(basename(dep_files))
  resolved <- vapply(requested, function(req) {
    key <- tolower(tools::file_path_sans_ext(basename(req)))
    exact <- stems[tolower(stems) == key]
    hits <- if (length(exact)) exact else stems[endsWith(tolower(stems), paste0("_", key))]
    if (length(hits) != 1L) {
      stop("Group name in --reverse_nes_groups: '", req, "' matched ", length(hits),
           " analyses; use a unique file stem. Available groups: ",
           paste(stems, collapse = ", "), call. = FALSE)
    }
    hits
  }, character(1))
  unique(resolved)
}

read_interaction_dep <- function(path) {
  df <- as.data.frame(read.xlsx(path, sheet = 1))
  protein_col <- intersect(c("Protein", "protein", "id"), names(df))[1]
  rank_col <- opt$rank_col
  if (!rank_col %in% names(df)) {
    stop("File is missing ranking column ", rank_col, ": ", path, call. = FALSE)
  }
  if (is.na(protein_col)) {
    stop("File is missing the Protein column: ", path, call. = FALSE)
  }

  out <- df %>%
    rename(Protein = all_of(protein_col)) %>%
    mutate(
      Protein = as.character(Protein),
      rank_stat = suppressWarnings(as.numeric(.data[[rank_col]]))
    ) %>%
    filter(!is.na(Protein), !is.na(rank_stat)) %>%
    group_by(Protein) %>%
    slice_min(
      order_by = if ("P" %in% names(df)) P else if ("FDR" %in% names(df)) FDR else rank_stat,
      n = 1,
      with_ties = FALSE
    ) %>%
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

plot_gsea_lollipop <- function(sig_results, title_text, subtitle_text, out_dir, file_prefix,
                               reverse_nes = FALSE) {
  if (nrow(sig_results) == 0) return(invisible(NULL))

  plot_data <- sig_results[, c("pathway", "NES", "padj")]
  colnames(plot_data) <- c("Module", "NES", "padj")
  if (reverse_nes) plot_data$NES <- -plot_data$NES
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

plot_sunburst_if_possible <- function(gsea_output, gsea_output_origin,
                                      module_table_path, out_dir, sig_threshold) {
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

  make_sunburst_table <- function(results) {
    gsea_summary <- results %>%
      mutate(
        GSEA_Status = case_when(
          padj < sig_threshold & NES > 0 ~ "Positive_NES",
          padj < sig_threshold & NES < 0 ~ "Negative_NES",
          TRUE ~ "Not_Significant"
        )
      ) %>%
      dplyr::select(Module, NES, padj, GSEA_Status)

    merged <- module_table %>%
      left_join(gsea_summary, by = c("module.id" = "Module"))
    merged$NES[is.na(merged$GSEA_Status)] <- 0
    merged$GSEA_Status[is.na(merged$GSEA_Status)] <- "Not_Significant"
    merged$padj[is.na(merged$padj)] <- 1
    merged$GSEA_Status <- factor(
      merged$GSEA_Status,
      levels = c("Not_Significant", "Positive_NES", "Negative_NES")
    )
    if (exists("prepare_module_df_for_sunburst", mode = "function")) {
      merged <- prepare_module_df_for_sunburst(merged, id.col = "module.id", parent.col = "module.parent")
    }

    merged$GSEA_Status <- factor(
      as.character(merged$GSEA_Status),
      levels = c("Not_Significant", "Positive_NES", "Negative_NES")
    )
    merged$NES_plot <- ifelse(merged$padj <= sig_threshold, merged$NES, 0)
    merged
  }
  mdf <- make_sunburst_table(gsea_output)
  mdf_origin <- make_sunburst_table(gsea_output_origin)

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
  write.csv(mdf_origin, file.path(out_dir, "module_gsea_merged_origin.csv"), row.names = FALSE)
}

run_one_interaction_gsea <- function(dep_path, module_info, module_table_path,
                                     out_root, rank_col, sig_threshold,
                                     reverse_nes = FALSE) {
  analysis_name <- tools::file_path_sans_ext(basename(dep_path))
  interaction_title <- infer_interaction_title(analysis_name)
  out_dir <- file.path(out_root, analysis_name)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  cat("\n----------------------------------------\n")
  cat("Analysis:", analysis_name, "\n")
  cat("Interaction:", interaction_title, "\n")
  cat("NES direction in plots and main tables:", if (reverse_nes) "Reversed" else "Original", "\n")
  cat("Output:", out_dir, "\n")

  dep_df <- read_interaction_dep(dep_path)
  dep_df$rank_stat <- dep_df[[rank_col]]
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
    "Modifier_enhances_treatment_response",
    "Modifier_suppresses_treatment_response"
  )
  gsea_output_origin <- gsea_output
  if (reverse_nes) gsea_output$NES <- -gsea_output$NES
  gsea_output$Direction <- ifelse(
    gsea_output$NES > 0,
    "Modifier_enhances_treatment_response",
    "Modifier_suppresses_treatment_response"
  )
  gsea_output$NES_plot <- gsea_output$NES
  gsea_output$NES_direction_reversed <- reverse_nes

  write.csv(gsea_output, file.path(out_dir, "gsea_module_results.csv"), row.names = FALSE)
  write.table(gsea_output, file.path(out_dir, "gsea_module_results.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)
  write.csv(gsea_output_origin, file.path(out_dir, "gsea_module_results_origin.csv"), row.names = FALSE)
  write.table(gsea_output_origin, file.path(out_dir, "gsea_module_results_origin.txt"),
              sep = "\t", row.names = FALSE, quote = FALSE)

  sig_results <- gsea_df[gsea_df$padj < sig_threshold, ]
  cat("  Significant modules (padj <", sig_threshold, "):", nrow(sig_results), "\n")

  if (nrow(sig_results) > 0) {
    sig_output <- gsea_output[gsea_output$padj < sig_threshold, ]
    write.csv(sig_output, file.path(out_dir, "gsea_significant_modules.csv"), row.names = FALSE)
    sig_output_origin <- gsea_output_origin[gsea_output_origin$padj < sig_threshold, ]
    write.csv(sig_output_origin, file.path(out_dir, "gsea_significant_modules_origin.csv"), row.names = FALSE)
  }

  ranked_df <- data.frame(Protein = names(ranked_list), interaction_t = ranked_list, stringsAsFactors = FALSE)
  join_cols <- intersect(c("Protein", "Raw_Beta", "Std_Beta", "Delta_Beta", "t_value", "P", "FDR", "Group"), names(dep_df))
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
      Rank_Column = rank_col,
      NES_Direction_Reversed = reverse_nes,
      N_Proteins = length(ranked_list),
      N_Modules_Tested = nrow(gsea_df),
      N_Significant_Modules = nrow(sig_results),
      stringsAsFactors = FALSE
    ),
    file.path(out_dir, "analysis_meta.csv"),
    row.names = FALSE
  )

  subtitle <- paste0(
    "Continuous interaction GSEA; ranked by ", rank_col,
    "; padj < ", sig_threshold,
    if (reverse_nes) "; NES direction reversed for benefit" else ""
  )
  if (nrow(sig_results) > 0) {
    plot_gsea_lollipop(
      sig_results, paste0("GSEA: ", interaction_title),
      subtitle, out_dir, "gsea_module_lollipop", reverse_nes
    )
  } else {
    plot_gsea_lollipop(
      gsea_df, paste0("GSEA: ", interaction_title),
      paste0("No significant modules; ", subtitle),
      out_dir, "gsea_module_lollipop_all", reverse_nes
    )
  }

  plot_sunburst_if_possible(gsea_output, gsea_output_origin,
                            module_table_path, out_dir, sig_threshold)

  gsea_df$NES_plot <- if (reverse_nes) -gsea_df$NES else gsea_df$NES
  gsea_df$NES_direction_reversed <- reverse_nes
  gsea_df$Analysis <- analysis_name
  gsea_df$Interaction <- interaction_title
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

dep_files <- discover_dep_xlsx(dep_dir, opt$include_files)
if (length(dep_files) == 0) {
  stop("No xlsx files found in directory: ", dep_dir, call. = FALSE)
}
reverse_nes_groups <- resolve_reverse_nes_groups(opt$reverse_nes_groups, dep_files)
cat("Groups with reversed NES in plots and main tables:",
    if (length(reverse_nes_groups)) paste(reverse_nes_groups, collapse = ", ") else "None", "\n")

cat("Will analyze", length(dep_files), "interaction result files:\n")
for (f in dep_files) cat("  -", basename(f), "\n")

module_list_all <- split(module_info$id, module_info$module)
cat("Total module definitions:", length(module_list_all), "\n")
all_results <- list()

for (dep_path in dep_files) {
  gsea_df <- tryCatch(
    run_one_interaction_gsea(
      dep_path = dep_path,
      module_info = module_info,
      module_table_path = module_table_path,
      out_root = opt$output,
      rank_col = opt$rank_col,
      sig_threshold = sig_threshold,
      reverse_nes = tools::file_path_sans_ext(basename(dep_path)) %in% reverse_nes_groups
    ),
    error = function(e) {
      cat("  Failed:", basename(dep_path), "-", conditionMessage(e), "\n")
      NULL
    }
  )
  if (!is.null(gsea_df)) {
    all_results[[tools::file_path_sans_ext(basename(dep_path))]] <- gsea_df
  }
}

if (length(all_results) == 0) {
  stop("All analyses failed to complete.", call. = FALSE)
}

summary_all <- bind_rows(lapply(all_results, flatten_gsea_df))
summary_origin <- summary_all
summary_origin$NES_plot <- NULL
summary_all$NES <- summary_all$NES_plot
write.csv(summary_all, file.path(opt$output, "all_continuous_interaction_gsea_summary.csv"), row.names = FALSE)
write.csv(summary_origin, file.path(opt$output, "all_continuous_interaction_gsea_summary_origin.csv"), row.names = FALSE)

run_summary <- data.frame(
  Analysis = names(all_results),
  Interaction = vapply(all_results, function(x) unique(x$Interaction)[1], character(1)),
  n_modules_tested = vapply(all_results, nrow, integer(1)),
  n_significant = vapply(all_results, function(x) sum(x$padj < sig_threshold, na.rm = TRUE), integer(1)),
  stringsAsFactors = FALSE
)
write.csv(run_summary, file.path(opt$output, "run_summary_by_analysis.csv"), row.names = FALSE)

cat("\n========== Complete ==========\n")
cat("Successful analyses:", length(all_results), "/", length(dep_files), "\n")
cat("Summary:\n")
cat("  - all_continuous_interaction_gsea_summary.csv\n")
cat("  - all_continuous_interaction_gsea_summary_origin.csv\n")
cat("  - run_summary_by_analysis.csv\n")
print(run_summary, row.names = FALSE)
