#!/usr/bin/env Rscript
# MEGENA module enrichment for HuMicA microglial subtypes.
# Reference recorded in the original analysis: Martins-Ferreira et al., Nat Commun 2025.
# Marker source: Supplementary Data 2, 41467_2025_56124_MOESM4_ESM.xlsx.
# Run from the folder containing MEGENA_module.tsv, background_proteins.txt,
# and the marker workbook. The background file has one identifier per row, no header.
# Sunburst inputs: MEGENA_module_table.txt and MEGENA_Sunburst_Allen_Celltype_merged.csv.
# Hierarchy repair is embedded; no external gsea_sunburst_utils.R file is required.
# All data paths are relative to the working directory; outputs retain original names.
# Statistical settings, data labels, console messages, and plotting calls are unchanged.

# Required packages
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(readxl)
library(openxlsx)
library(ggplot2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(RColorBrewer)

# Relative input/output paths. Module input requires id and module columns.
MODULE_FILE          <- "MEGENA_module.tsv"
BACKGROUND_FILE      <- "background_proteins.txt"
HUMICA_MARKERS_XLSX  <- "41467_2025_56124_MOESM4_ESM.xlsx"
OUTPUT_XLSX          <- "MEGENA_HuMicA_Microglia_Enrichment.xlsx"
OUTPUT_CSV           <- "MEGENA_HuMicA_Microglia_Enrichment.csv"
OUTPUT_MARKER_CSV    <- "HuMicA_marker_sets_used.csv"

# Maximum markers per subtype; Inf retains all markers.
TOP_MARKERS_PER_CLUSTER <- Inf

# Optional marker thresholds; defaults impose no finite threshold.
MIN_AVG_LOG2FC <- -Inf
MAX_P_VAL_ADJ  <- Inf

# HuMicA subtype labels, preserved from the original script.
CLUSTER_LABELS <- c(
  "0" = "0_Homeos1",
  "1" = "1_Inflam.DAM",
  "2" = "2_DIMs",
  "3" = "3_Ribo.DAM1",
  "4" = "4_Homeos2",
  "5" = "5_Ribo.DAM2",
  "6" = "6_Lipo.DAM",
  "7" = "7_MAC",
  "8" = "8_Homeos3"
)

# Gene-name cleaning and marker-loading helpers.
clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- str_replace(x, "_NPQ$", "")
  x <- str_replace_all(x, "Α|α", "A")
  x <- str_replace_all(x, "Β|β", "B")
  x[x == "" | is.na(x)] <- NA_character_
  x
}

label_clusters <- function(cl) {
  cl <- as.character(cl)
  cl_lab <- CLUSTER_LABELS[cl]
  ifelse(is.na(cl_lab), paste0(cl, "_unknown"), cl_lab)
}

read_humica_markers <- function(
  xlsx_path,
  top_n = Inf,
  min_avg_log2fc = -Inf,
  max_p_val_adj = Inf
) {
  markers <- read_excel(xlsx_path, skip = 1)
  need <- c("Gene", "avg_log2FC", "p_val_adj", "cluster")

  if (!all(need %in% colnames(markers))) {
    preview <- read_excel(xlsx_path, col_names = FALSE, n_max = 5)
    hdr_row <- which(apply(preview, 1, function(r) "Gene" %in% as.character(r)))
    if (length(hdr_row) == 0) {
      stop("Unexpected HuMicA marker table columns.")
    }
    markers <- read_excel(xlsx_path, skip = hdr_row[1])
  }

  if (!all(need %in% colnames(markers))) {
    stop(
      "Unexpected HuMicA marker table columns. Expected: ",
      paste(need, collapse = ", "),
      "\nFound: ", paste(colnames(markers), collapse = ", ")
    )
  }

  markers <- markers %>%
    mutate(
      Gene = as.character(Gene),
      cluster = as.character(cluster),
      avg_log2FC = as.numeric(avg_log2FC),
      p_val_adj = as.numeric(p_val_adj)
    ) %>%
    filter(!is.na(Gene), Gene != "", !is.na(cluster)) %>%
    filter(
      is.na(avg_log2FC) | avg_log2FC >= min_avg_log2fc,
      is.na(p_val_adj) | p_val_adj <= max_p_val_adj
    )

  if (is.finite(top_n)) {
    markers <- markers %>%
      group_by(cluster) %>%
      slice_max(order_by = avg_log2FC, n = top_n, with_ties = FALSE) %>%
      ungroup()
  }

  markers %>%
    mutate(
      gene = clean_gene(Gene),
      Reference = "HuMicA microglia atlas (Martins-Ferreira 2025)",
      Level = "HuMicA microglia subtype",
      Celltype = label_clusters(cluster),
      Marker_Score = avg_log2FC
    ) %>%
    filter(!is.na(gene), gene != "") %>%
    distinct(Level, Celltype, gene, .keep_all = TRUE)
}

# Try identifier types in the original order and retain the first successful mapping.
convert_with_orgdb <- function(protein_ids) {
  id_types <- c("UNIPROT", "SYMBOL", "ALIAS", "ENSEMBL", "REFSEQ")

  for (id_type in id_types) {
    conversion <- tryCatch({
      mapIds(
        org.Hs.eg.db,
        keys = protein_ids,
        column = "SYMBOL",
        keytype = id_type,
        multiVals = "first"
      )
    }, error = function(e) {
      NULL
    })

    if (!is.null(conversion)) {
      valid_conversions <- sum(!is.na(conversion))
      if (valid_conversions > 0) {
        cat("Using", id_type, "successfully mapped", valid_conversions, "IDs\n")
        return(data.frame(
          protein_id = names(conversion),
          gene_symbol = as.character(conversion),
          stringsAsFactors = FALSE
        ))
      }
    }
  }
  NULL
}

# Hypergeometric over-representation within the measured background.
hypergeom_enrichment <- function(module_genes, celltype_genes, background_genes) {
  module_genes <- intersect(module_genes, background_genes)
  celltype_genes <- intersect(celltype_genes, background_genes)

  k <- length(intersect(module_genes, celltype_genes))
  n <- length(module_genes)
  M <- length(celltype_genes)
  N <- length(background_genes)

  if (k == 0) {
    pval <- 1
  } else {
    pval <- phyper(k - 1, M, N - M, n, lower.tail = FALSE)
  }

  expected <- (n * M) / N
  fold_enrichment <- ifelse(expected > 0, k / expected, NA)

  list(
    overlap = k,
    module_size = n,
    celltype_size = M,
    background_size = N,
    expected = expected,
    fold_enrichment = fold_enrichment,
    pvalue = pval
  )
}

# Validate and read module membership and background proteins.
if (!file.exists(MODULE_FILE)) {
  stop("Module file not found: ", MODULE_FILE)
}
if (!file.exists(BACKGROUND_FILE)) {
  stop("Background protein file not found: ", BACKGROUND_FILE)
}
if (!file.exists(HUMICA_MARKERS_XLSX)) {
  stop("HuMicA marker file not found: ", HUMICA_MARKERS_XLSX)
}

module_data <- read.delim(MODULE_FILE, header = TRUE, stringsAsFactors = FALSE)
if (!all(c("id", "module") %in% colnames(module_data))) {
  stop("Module file must contain id and module columns")
}

bg <- read.delim(BACKGROUND_FILE, header = FALSE, stringsAsFactors = FALSE)$V1
bg <- unique(bg)
bg <- bg[!is.na(bg) & bg != ""]

cat("Original module protein count:", length(unique(module_data$id)), "\n")
cat("Background protein count:", length(bg), "\n")

cat("\nMapping module protein IDs...\n")
# Convert module identifiers; retain the original gene-symbol fallback.
protein_ids <- unique(module_data$id)
module_mapping <- convert_with_orgdb(protein_ids)

if (is.null(module_mapping)) {

  cat("org.Hs.eg.db mapping failed; treating IDs as gene symbols\n")
  module_mapping <- data.frame(
    protein_id = protein_ids,
    gene_symbol = protein_ids,
    stringsAsFactors = FALSE
  )
}

module_mapping <- module_mapping %>%
  filter(!is.na(gene_symbol) & gene_symbol != "")

module_data <- module_data %>%
  left_join(module_mapping, by = c("id" = "protein_id")) %>%
  filter(!is.na(gene_symbol))

module_data$id <- clean_gene(module_data$gene_symbol)

cat(
  "Genes after module ID mapping:", length(unique(module_data$id)),
  " / Original proteins:", length(protein_ids), "\n"
)

cat("\nMapping background protein IDs...\n")
# Convert background identifiers using the same mapping helper.
bg_mapping <- convert_with_orgdb(bg)

if (is.null(bg_mapping)) {
  cat("org.Hs.eg.db mapping failed; treating background IDs as gene symbols\n")
  bg_mapping <- data.frame(
    protein_id = bg,
    gene_symbol = bg,
    stringsAsFactors = FALSE
  )
}

bg_mapping <- bg_mapping %>%
  filter(!is.na(gene_symbol) & gene_symbol != "")

background_genes <- unique(clean_gene(bg_mapping$gene_symbol))
background_genes <- background_genes[!is.na(background_genes) & background_genes != ""]

cat("Successfully mapped background genes:", length(background_genes), "\n")

cat("\nReading HuMicA microglial subtype markers...\n")
cat("  top markers per cluster:", TOP_MARKERS_PER_CLUSTER, "\n")

# Read HuMicA subtype markers with the configured thresholds.
celltype_anno <- read_humica_markers(
  HUMICA_MARKERS_XLSX,
  top_n = TOP_MARKERS_PER_CLUSTER,
  min_avg_log2fc = MIN_AVG_LOG2FC,
  max_p_val_adj = MAX_P_VAL_ADJ
)

# Restrict marker sets to genes in the measured background.
celltype_anno <- celltype_anno %>%
  filter(gene %in% background_genes)

cat("HuMicA marker count after background filtering:", nrow(celltype_anno), "\n")
cat("Subtype count:", n_distinct(celltype_anno$Celltype), "\n")
print(
  celltype_anno %>%
    count(Celltype, name = "n_markers") %>%
    arrange(Celltype)
)

write.csv(celltype_anno, OUTPUT_MARKER_CSV, row.names = FALSE)

# Test each module against each subtype marker set.
all_modules <- unique(module_data$module)
marker_sets <- celltype_anno %>%
  distinct(Level, Celltype) %>%
  arrange(Level, Celltype)

results_list <- list()

for (mod in all_modules) {
  module_genes <- unique(module_data$id[module_data$module == mod])

  for (i in seq_len(nrow(marker_sets))) {
    lv <- marker_sets$Level[i]
    ct <- marker_sets$Celltype[i]

    celltype_genes <- unique(celltype_anno$gene[
      celltype_anno$Level == lv & celltype_anno$Celltype == ct
    ])

    res <- hypergeom_enrichment(module_genes, celltype_genes, background_genes)
    overlap_genes <- intersect(module_genes, celltype_genes)

    results_list[[length(results_list) + 1]] <- data.frame(
      Module = mod,
      Level = lv,
      Celltype = ct,
      Overlap = res$overlap,
      Module_Size = res$module_size,
      Celltype_Size = res$celltype_size,
      Background_Size = res$background_size,
      Expected = round(res$expected, 3),
      Fold_Enrichment = round(res$fold_enrichment, 3),
      Pvalue = res$pvalue,
      Overlap_Genes = paste(overlap_genes, collapse = ","),
      stringsAsFactors = FALSE
    )
  }
}

enrichment_results <- do.call(rbind, results_list)

# Apply BH adjustment across all module-by-subtype tests.
enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
enrichment_results$Significance <- ifelse(
  enrichment_results$FDR < 0.001, "***",
  ifelse(
    enrichment_results$FDR < 0.01, "**",
    ifelse(enrichment_results$FDR < 0.05, "*", "")
  )
)

enrichment_results <- enrichment_results %>%
  arrange(Module, Level, Pvalue)

cat("\n========================================\n")
cat("HuMicA microglial subtype enrichment complete!\n")
cat("Total tests:", nrow(enrichment_results), "\n")
cat("Significant enrichment (Pvalue <= 0.05):", sum(enrichment_results$Pvalue <= 0.05), "\n")
cat("Significant enrichment (FDR <= 0.05):", sum(enrichment_results$FDR <= 0.05), "\n")

# Export enrichment tables, marker settings, and subtype labels.
write.xlsx(
  list(
    README = tibble::tribble(
      ~Field, ~Value,
      "Reference", "HuMicA microglia atlas (Martins-Ferreira et al., Nat Commun 2025)",
      "Marker source", HUMICA_MARKERS_XLSX,
      "Marker level", "HuMicA microglia subtype (cluster 0-8)",
      "Top markers per cluster", as.character(TOP_MARKERS_PER_CLUSTER),
      "Min avg_log2FC", as.character(MIN_AVG_LOG2FC),
      "Max p_val_adj", as.character(MAX_P_VAL_ADJ),
      "Enrichment test", "Hypergeometric over-representation (ORA)",
      "FDR correction", "Benjamini-Hochberg across module x subtype tests",
      "Sunburst significance", "Allen Top/Celltype = Microglia & P<=0.05, then HuMicA subtype with Pvalue <= 0.05"
    ),
    Cluster_Labels = tibble(
      cluster = names(CLUSTER_LABELS),
      label = unname(CLUSTER_LABELS)
    ),
    HuMicA_Marker_Sets_Used = celltype_anno,
    Enrichment_All = enrichment_results,
    Enrichment_P_0_05 = enrichment_results %>% filter(Pvalue <= 0.05, Overlap > 0),
    Enrichment_FDR_0_05 = enrichment_results %>% filter(FDR <= 0.05, Overlap > 0)
  ),
  OUTPUT_XLSX,
  rowNames = FALSE
)

write.csv(enrichment_results, OUTPUT_CSV, row.names = FALSE)

# Sunburst plotting with embedded hierarchy repair.
library(MEGENA)

# Embedded hierarchy repair from the Allen cell-type enrichment utility.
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


module_file <- "MEGENA_module_table.txt"

# Allen annotation input generated by the cell-type enrichment workflow.
ALLEN_CELLTYPE_ANNO_FILE <- "MEGENA_Sunburst_Allen_Celltype_merged.csv"

# Use HuMicA raw Pvalue <= 0.05 together with the original Allen microglia gate.
sunburst_sig_cutoff <- 0.05

if (file.exists(module_file)) {
  module.table <- read.delim(module_file, header = TRUE, stringsAsFactors = FALSE)

  if (!file.exists(ALLEN_CELLTYPE_ANNO_FILE)) {
    stop(
      "Allen cell-type annotation file not found: ", ALLEN_CELLTYPE_ANNO_FILE, "\n",
      "Sunburst colors only significant Allen microglial modules; run cell_type_enrichment_merged_standardized.R first or provide its annotation file."
    )
  }

  allen_anno <- read.csv(ALLEN_CELLTYPE_ANNO_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  need_allen_cols <- c("module.id", "Celltype", "Top_Celltype", "Is_Significant", "Pvalue")
  missing_allen <- setdiff(need_allen_cols, names(allen_anno))
  if (length(missing_allen) > 0) {
    stop(
      "Allen annotation file is missing columns: ", paste(missing_allen, collapse = ", "),
      "\nFile: ", ALLEN_CELLTYPE_ANNO_FILE
    )
  }

  # Accept logical or character significance flags from the Allen annotation.
  allen_is_sig <- allen_anno$Is_Significant
  if (is.character(allen_is_sig)) {
    allen_is_sig <- toupper(trimws(allen_is_sig)) %in% c("TRUE", "T", "1")
  } else {
    allen_is_sig <- as.logical(allen_is_sig)
  }
  allen_is_sig[is.na(allen_is_sig)] <- FALSE

  allen_pval <- suppressWarnings(as.numeric(allen_anno$Pvalue))
  allen_is_microglia <- grepl("Microglia", as.character(allen_anno$Celltype), ignore.case = TRUE) |
    grepl("Microglia", as.character(allen_anno$Top_Celltype), ignore.case = TRUE)

  allen_microglia_sig_modules <- unique(allen_anno$module.id[
    allen_is_microglia &
      (allen_is_sig | (!is.na(allen_pval) & allen_pval <= sunburst_sig_cutoff))
  ])
  allen_microglia_sig_modules <- allen_microglia_sig_modules[
    !is.na(allen_microglia_sig_modules) & nzchar(allen_microglia_sig_modules)
  ]

  cat(
    "Significant Allen microglial modules:", length(allen_microglia_sig_modules), "\n",
    "  ", paste(allen_microglia_sig_modules, collapse = ", "), "\n",
    sep = ""
  )

  # Color only modules passing both the Allen microglia gate and HuMicA significance.
  module_summary <- enrichment_results %>%
    mutate(Rank_For_Top = Pvalue) %>%
    group_by(Module) %>%
    slice_min(Rank_For_Top, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    mutate(
      Allen_Microglia_Significant = Module %in% allen_microglia_sig_modules,
      HuMicA_Significant = Pvalue <= sunburst_sig_cutoff,
      Is_Significant = Allen_Microglia_Significant & HuMicA_Significant,
      Is_Significant_FDR = Allen_Microglia_Significant & (FDR <= sunburst_sig_cutoff),
      Top_Celltype = ifelse(Is_Significant, Celltype, "Not_Significant"),
      FE_plot = ifelse(Is_Significant, Fold_Enrichment, 0)
    ) %>%
    dplyr::select(
      Module, Level, Celltype, Top_Celltype, Is_Significant, Is_Significant_FDR,
      Allen_Microglia_Significant, HuMicA_Significant,
      FE_plot, Fold_Enrichment, Pvalue, FDR, Rank_For_Top
    )

  mdf <- module.table %>%
    left_join(module_summary, by = c("module.id" = "Module"))

  mdf$Top_Celltype[is.na(mdf$Top_Celltype)] <- "Not_Significant"
  mdf$FE_plot[is.na(mdf$FE_plot)] <- 0
  mdf$Is_Significant[is.na(mdf$Is_Significant)] <- FALSE
  mdf$Allen_Microglia_Significant[is.na(mdf$Allen_Microglia_Significant)] <- FALSE
  mdf$HuMicA_Significant[is.na(mdf$HuMicA_Significant)] <- FALSE
  mdf$Top_Celltype <- as.factor(mdf$Top_Celltype)

  cat(
    "Colored Sunburst modules (significant Allen microglia and HuMicA P<=0.05): ",
    sum(mdf$Is_Significant, na.rm = TRUE), "\n",
    sep = ""
  )

  if (exists("prepare_module_df_for_sunburst", mode = "function")) {
    mdf <- prepare_module_df_for_sunburst(mdf, id.col = "module.id", parent.col = "module.parent")
  } else {
    warning("Sunburst hierarchy helper is unavailable; missing module.parent values may prevent plotting.")
  }

  # Preserve the fixed HuMicA subtype palette; nonsignificant modules remain white.
  humica_fill <- c(
    "0_Homeos1" = "#F5C842",
    "1_Inflam.DAM" = "#F4A460",
    "2_DIMs" = "#9B7BB8",
    "3_Ribo.DAM1" = "#5CB85C",
    "4_Homeos2" = "#E74C3C",
    "5_Ribo.DAM2" = "#3498DB",
    "6_Lipo.DAM" = "#8B1538",
    "7_MAC" = "#8B6914",
    "8_Homeos3" = "#2C6E6E",
    "Not_Significant" = "white"
  )

  celltypes <- levels(mdf$Top_Celltype)
  colors <- setNames(rep("#BDBDBD", length(celltypes)), celltypes)
  overlap_names <- intersect(names(humica_fill), names(colors))
  colors[overlap_names] <- humica_fill[overlap_names]
  if ("Not_Significant" %in% names(colors)) {
    colors["Not_Significant"] <- "white"
  }

  tryCatch({
    sbobj <- draw_sunburst_wt_fill(
      module.df = mdf,
      feat.col = "Top_Celltype",
      fill.type = "discrete",
      fill.scale = scale_fill_manual(values = colors, na.value = "white"),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    print(sbobj)
    ggsave("MEGENA_Sunburst_HuMicA_Microglia.pdf", sbobj, width = 10, height = 10)
    ggsave("MEGENA_Sunburst_HuMicA_Microglia.png", sbobj, width = 10, height = 10, dpi = 300)
    cat("\nHuMicA microglial subtype Sunburst saved\n")
  }, error = function(e) {
    cat("Error plotting categorical Sunburst:", conditionMessage(e), "\n")
  })

  # Draw the fold-enrichment Sunburst with the same significance gate.
  max_fe <- max(mdf$FE_plot, na.rm = TRUE)
  if (!is.finite(max_fe) || max_fe <= 0) max_fe <- 1

  tryCatch({
    sbobj_fe <- draw_sunburst_wt_fill(
      module.df = mdf,
      feat.col = "FE_plot",
      fill.type = "continuous",
      log.transform = FALSE,
      fill.scale = scale_fill_gradient2(
        low = "white",
        mid = "white",
        high = "#E74C3C",
        midpoint = max_fe / 2,
        name = "Fold Enrichment\n(Allen MG + HuMicA P<=0.05)",
        na.value = "white"
      ),
      id.col = "module.id",
      parent.col = "module.parent",
      theme.adjust = theme(panel.background = element_blank())
    )
    print(sbobj_fe)
    ggsave("MEGENA_Sunburst_HuMicA_Microglia_FE.pdf", sbobj_fe, width = 10, height = 10)
    ggsave("MEGENA_Sunburst_HuMicA_Microglia_FE.png", sbobj_fe, width = 10, height = 10, dpi = 300)
    cat("Fold-enrichment Sunburst saved\n")
  }, error = function(e) {
    cat("Error plotting continuous Sunburst:", conditionMessage(e), "\n")
  })

  write.csv(mdf, "MEGENA_Sunburst_HuMicA_Microglia_merged.csv", row.names = FALSE)
} else {
  cat("Module hierarchy file not found: ", module_file, "; skipping Sunburst.\n", sep = "")
}

cat("\nHuMicA microglial subtype enrichment analysis complete!\n")
cat("Result file: ", OUTPUT_XLSX, " / ", OUTPUT_CSV, "\n", sep = "")
