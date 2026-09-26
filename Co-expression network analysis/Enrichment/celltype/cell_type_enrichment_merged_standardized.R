#!/usr/bin/env Rscript
# MEGENA module cell-type enrichment using the Allen Hodge2019 atlas.
# Run from the folder containing MEGENA_module.tsv, background_proteins.txt,
# MEGENA_module_table.txt, and the allen_hodge2019_data subdirectory.
# Sunburst hierarchy utilities are embedded; no external utility script is needed.
# Run download_allen_hodge2019_data_standardized.R first if local atlas files are needed.
# Tables and PDF/PNG figures retain their original names in the working directory.
# Analytical settings, data labels, and console messages are preserved.

# Required packages
library(dplyr)
library(tidyr)
library(tibble)
library(stringr)
library(openxlsx)
library(ggplot2)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(RColorBrewer)

# Marker selection and local atlas data configuration
allen_class_top_n <- 160
allen_subclass_top_n <- 100

allen_merge_neuron_subclass <- TRUE

allen_data_dir <- "allen_hodge2019_data"

# Load the atlas and construct broad-class and subclass marker sets.
load_allen_hodge2019_data <- function(data_dir = allen_data_dir) {
  if (requireNamespace("hodge2019data", quietly = TRUE)) {
    package_data <- tryCatch({
      data_env <- new.env(parent = emptyenv())
      data_names <- c("data_Hodge2019", "metadata_Hodge2019")
      for (name in data_names) {
        value <- tryCatch(getExportedValue("hodge2019data", name),
                          error = function(e) NULL)
        if (!is.null(value)) {
          assign(name, value, envir = data_env)
        } else {
          suppressWarnings(utils::data(list = name, package = "hodge2019data",
                                       envir = data_env))
        }
      }
      if (all(vapply(data_names, exists, logical(1),
                     envir = data_env, inherits = FALSE))) {
        list(counts = get(data_names[1], envir = data_env, inherits = FALSE),
             meta = get(data_names[2], envir = data_env, inherits = FALSE),
             source = "hodge2019data package")
      } else {
        NULL
      }
    }, error = function(e) NULL)
    if (!is.null(package_data)) {
      cat("Loading Allen data from the installed hodge2019data package\n")
      return(package_data)
    }
  }

  counts_path <- file.path(data_dir, "data_Hodge2019.rda")
  meta_path <- file.path(data_dir, "metadata_Hodge2019.rda")
  if (file.exists(counts_path) && file.exists(meta_path)) {
    cat("Loading Allen data from local directory:", data_dir, "\n")
    counts_env <- new.env(parent = emptyenv())
    meta_env <- new.env(parent = emptyenv())
    load(counts_path, envir = counts_env)
    load(meta_path, envir = meta_env)
    counts <- get("data_Hodge2019", envir = counts_env, inherits = FALSE)
    meta <- get("metadata_Hodge2019", envir = meta_env, inherits = FALSE)
    return(list(counts = counts, meta = meta, source = data_dir))
  }

  stop(
    "Unable to load Allen Hodge2019 data.\n",
    "Option 1: Install the R package hodge2019data (requires GitHub access)\n",
    "  devtools::install_github('AllenInstitute/hodge2019data')\n",
    "Option 2: Download the .rda files manually to: ", data_dir, "\n",
    "  data_Hodge2019.rda:\n",
    "    https://raw.githubusercontent.com/AllenInstitute/hodge2019data/master/data/data_Hodge2019.rda\n",
    "  metadata_Hodge2019.rda:\n",
    "    https://raw.githubusercontent.com/AllenInstitute/hodge2019data/master/data/metadata_Hodge2019.rda\n",
    "  Download the files into the directory above, then rerun this script.",
    call. = FALSE
  )
}

clean_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- str_replace(x, "_NPQ$", "")
  x <- str_replace_all(x, "Α|α", "A")
  x <- str_replace_all(x, "Β|β", "B")
  x[x == "" | is.na(x)] <- NA_character_
  x
}

make_markers_from_matrix <- function(counts, meta, group_col, atlas, level, top_n) {
  mat <- as.matrix(counts)
  rownames(mat) <- clean_gene(rownames(mat))

  groups <- as.character(meta[[group_col]])
  groups[is.na(groups) | groups == ""] <- "Unannotated"
  groups <- factor(groups)

  bind_rows(lapply(levels(groups), function(g) {
    idx <- groups == g
    if (sum(idx) < 5) return(NULL)

    mean_in <- rowMeans(mat[, idx, drop = FALSE], na.rm = TRUE)
    mean_out <- rowMeans(mat[, !idx, drop = FALSE], na.rm = TRUE)
    log_fc <- log2((mean_in + 0.1) / (mean_out + 0.1))

    tibble(
      Reference = atlas,
      Level = level,
      Celltype = g,
      gene = rownames(mat),
      Marker_Score = log_fc
    ) %>%
      filter(
        !is.na(gene), gene != "",
        !is.na(Marker_Score), Marker_Score > 0, mean_in > 0
      ) %>%
      arrange(desc(Marker_Score)) %>%
      slice_head(n = top_n)
  }))
}

resolve_allen_meta_cols <- function(meta) {
  class_col <- intersect(c("class", "Class"), names(meta))[1]
  subclass_col <- intersect(c("subclass", "subclass_label"), names(meta))[1]
  if (is.na(class_col)) {
    stop("Allen metadata is missing the class column.", call. = FALSE)
  }
  list(class_col = class_col, subclass_col = subclass_col)
}

classify_allen_neuron_type <- function(class_values) {
  cls <- tolower(trimws(as.character(class_values)))
  tibble(
    is_excitatory = grepl("glutamaterg|excit", cls),
    is_inhibitory = grepl("gabaerg|inhibit", cls)
  ) %>%
    mutate(is_non_neuronal = !is_excitatory & !is_inhibitory)
}

prepare_allen_meta_for_markers <- function(meta) {
  cols <- resolve_allen_meta_cols(meta)
  neuron_type <- classify_allen_neuron_type(meta[[cols$class_col]])

  meta <- bind_cols(meta, neuron_type)
  if (!is.na(cols$subclass_col)) {
    meta$subclass_name <- as.character(meta[[cols$subclass_col]])
  } else {
    meta$subclass_name <- NA_character_
  }
  meta
}

build_subclass_neuron_map <- function(data_dir = allen_data_dir) {
  meta <- prepare_allen_meta_for_markers(load_allen_hodge2019_data(data_dir = data_dir)$meta)
  cols <- resolve_allen_meta_cols(meta)

  meta %>%
    transmute(
      Subclass = subclass_name,
      Broad_Class = .data[[cols$class_col]],
      is_excitatory,
      is_inhibitory,
      is_non_neuronal,
      Neuron_Group = dplyr::case_when(
        is_excitatory ~ "Glutamatergic",
        is_inhibitory ~ "GABAergic",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(Subclass), Subclass != "") %>%
    distinct(Subclass, .keep_all = TRUE)
}

build_allen_markers <- function(class_top_n = 160, subclass_top_n = 100,
                                data_dir = allen_data_dir) {
  allen_data <- load_allen_hodge2019_data(data_dir = data_dir)
  counts <- allen_data$counts
  meta <- prepare_allen_meta_for_markers(allen_data$meta)
  cols <- resolve_allen_meta_cols(meta)

  atlas <- "Allen Human Brain MTG single-nucleus (Hodge 2019)"
  broad <- make_markers_from_matrix(
    counts = counts,
    meta = meta,
    group_col = cols$class_col,
    atlas = atlas,
    level = "Allen broad cell class",
    top_n = class_top_n
  )

  subclass_col <- if (!is.na(cols$subclass_col)) cols$subclass_col else stop("Metadata is missing the subclass column", call. = FALSE)
  subclass <- make_markers_from_matrix(
    counts = counts,
    meta = meta,
    group_col = subclass_col,
    atlas = atlas,
    level = "Allen cell subclass",
    top_n = subclass_top_n
  )

  bind_rows(broad, subclass) %>%
    distinct(Level, Celltype, gene, .keep_all = TRUE)
}

merge_neuron_subclass_enrichment <- function(enrichment_detail, subclass_map) {
  subclass_results <- enrichment_detail %>%
    filter(Level == "Allen cell subclass") %>%
    left_join(
      subclass_map %>% dplyr::select(Subclass, Neuron_Group, Broad_Class),
      by = c("Celltype" = "Subclass")
    )

  merge_one_group <- function(df, group_name) {
    if (nrow(df) == 0) return(tibble())

    df %>%
      group_by(Module) %>%
      summarise(
        Level = "Allen neuron class",
        Celltype = group_name,
        N_Subclass_Tested = n(),
        Best_Subclass = Celltype[which.min(Pvalue)],
        Overlap = Overlap[which.min(Pvalue)],
        Module_Size = dplyr::first(Module_Size),
        Celltype_Size = Celltype_Size[which.min(Pvalue)],
        Background_Size = dplyr::first(Background_Size),
        Expected = Expected[which.min(Pvalue)],
        Fold_Enrichment = Fold_Enrichment[which.min(Pvalue)],
        Pvalue = min(Pvalue),
        Overlap_Genes = paste(
          unique(unlist(strsplit(
            paste(Overlap_Genes[Overlap_Genes != ""], collapse = ","),
            ",", fixed = TRUE
          ))),
          collapse = ","
        ),
        .groups = "drop"
      ) %>%
      mutate(
        Overlap_Genes = ifelse(Overlap_Genes == "", NA_character_, Overlap_Genes),
        Fold_Enrichment = round(Fold_Enrichment, 3),
        Expected = round(Expected, 3)
      )
  }

  merged_excitatory <- subclass_results %>%
    filter(Neuron_Group == "Glutamatergic") %>%
    merge_one_group("Glutamatergic")

  merged_inhibitory <- subclass_results %>%
    filter(Neuron_Group == "GABAergic") %>%
    merge_one_group("GABAergic")

  non_neuronal <- subclass_results %>%
    filter(is.na(Neuron_Group)) %>%
    mutate(Level = "Allen non-neuronal subclass")

  bind_rows(
    enrichment_detail %>% filter(Level == "Allen broad cell class"),
    merged_excitatory,
    merged_inhibitory,
    non_neuronal
  ) %>%
    arrange(Module, Level, Pvalue)
}

# Inputs are resolved relative to the working directory.
module_data <- read.delim("MEGENA_module.tsv", header = TRUE, stringsAsFactors = FALSE)

# Background input: one protein identifier per row, without a header.
bg <- read.delim("background_proteins.txt", header = FALSE, stringsAsFactors = FALSE)$V1
bg <- unique(bg)
bg <- bg[!is.na(bg) & bg != ""]

cat("Original module protein count:", length(unique(module_data$id)), "\n")
cat("Background protein count:", length(bg), "\n")

# Convert protein identifiers to gene symbols.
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
      return(NULL)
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

  return(NULL)
}

cat("\nMapping module protein IDs...\n")

protein_ids <- unique(module_data$id)
module_mapping <- convert_with_orgdb(protein_ids)

if (is.null(module_mapping)) {
  stop("Module protein ID mapping failed; check the identifier type")
}

module_mapping <- module_mapping %>%
  filter(!is.na(gene_symbol) & gene_symbol != "")

module_data <- module_data %>%
  left_join(module_mapping, by = c("id" = "protein_id")) %>%
  filter(!is.na(gene_symbol))

module_data$id <- clean_gene(module_data$gene_symbol)

cat("Module ID mapping success rate:",
    round(nrow(module_mapping) / length(protein_ids) * 100, 2), "%\n")

cat("\nMapping background protein IDs...\n")

bg_mapping <- convert_with_orgdb(bg)

if (is.null(bg_mapping)) {
  stop("Background protein ID mapping failed")
}

bg_mapping <- bg_mapping %>%
  filter(!is.na(gene_symbol) & gene_symbol != "")

background_genes <- unique(clean_gene(bg_mapping$gene_symbol))
background_genes <- background_genes[!is.na(background_genes) & background_genes != ""]

cat("Successfully mapped background genes:", length(background_genes), "\n")

cat("\nBuilding marker sets from Allen Human Brain MTG...\n")
cat("  broad class top_n:", allen_class_top_n, "\n")
cat("  subclass top_n:", allen_subclass_top_n, "\n")

celltype_anno <- build_allen_markers(
  class_top_n = allen_class_top_n,
  subclass_top_n = allen_subclass_top_n
)
subclass_neuron_map <- build_subclass_neuron_map()

# Restrict markers to the measured background genes.
celltype_anno <- celltype_anno %>%
  filter(gene %in% background_genes)

cat("Allen marker count after background filtering:", nrow(celltype_anno), "\n")
cat(
  "  Broad cell-class count:",
  n_distinct(celltype_anno$Celltype[celltype_anno$Level == "Allen broad cell class"]),
  "\n"
)
cat(
  "  Cell-subclass count:",
  n_distinct(celltype_anno$Celltype[celltype_anno$Level == "Allen cell subclass"]),
  "\n"
)
if (allen_merge_neuron_subclass) {
  cat(
    "  Neuronal subclasses will be merged into Glutamatergic / GABAergic after enrichment; non-neuronal subclasses remain separate\n"
  )
}

write.csv(celltype_anno, "Allen_marker_sets_used.csv", row.names = FALSE)

# Hypergeometric over-representation test within the measured background.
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

  return(list(
    overlap = k,
    module_size = n,
    celltype_size = M,
    background_size = N,
    expected = expected,
    fold_enrichment = fold_enrichment,
    pvalue = pval
  ))
}

# Test each module against each marker set.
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

enrichment_subclass_detail <- do.call(rbind, results_list)

if (allen_merge_neuron_subclass) {
  enrichment_results <- merge_neuron_subclass_enrichment(
    enrichment_subclass_detail,
    subclass_neuron_map
  )
} else {
  enrichment_results <- enrichment_subclass_detail
}

# Apply BH adjustment separately to merged results and subclass details.
enrichment_results$FDR <- p.adjust(enrichment_results$Pvalue, method = "BH")
enrichment_subclass_detail$FDR <- p.adjust(enrichment_subclass_detail$Pvalue, method = "BH")

enrichment_results$Significance <- ifelse(enrichment_results$FDR < 0.001, "***",
                                   ifelse(enrichment_results$FDR < 0.01, "**",
                                   ifelse(enrichment_results$FDR < 0.05, "*", "")))

enrichment_subclass_detail$Significance <- ifelse(enrichment_subclass_detail$FDR < 0.001, "***",
                                            ifelse(enrichment_subclass_detail$FDR < 0.01, "**",
                                            ifelse(enrichment_subclass_detail$FDR < 0.05, "*", "")))

enrichment_results <- enrichment_results %>%
  arrange(Module, Level, Pvalue)

enrichment_subclass_detail <- enrichment_subclass_detail %>%
  arrange(Module, Level, Pvalue)

cat("\n========================================\n")
cat("Enrichment analysis complete!\n")
cat("Total tests after merging:", nrow(enrichment_results), "\n")
cat("Detailed subclass tests:", nrow(enrichment_subclass_detail), "\n")
cat("Significant enrichment (FDR < 0.05):", sum(enrichment_results$FDR < 0.05), "\n")

# Export enrichment results and analysis settings.
write.xlsx(
  list(
    README = tibble::tribble(
      ~Field, ~Value,
      "Reference", "Allen Human Brain MTG single-nucleus atlas (Hodge 2019 / hodge2019data)",
      "Broad class", paste0("metadata class; top ", allen_class_top_n, " markers per class"),
      "Subclass markers", paste0("each subclass; top ", allen_subclass_top_n, " markers"),
      "Neuron subclass merge", ifelse(
        allen_merge_neuron_subclass,
        "After ORA: glutamatergic subclasses -> Glutamatergic; GABAergic subclasses -> GABAergic; take min Pvalue per module",
        "disabled; use subclass-level enrichment only"
      ),
      "Non-neuronal subclass", "kept as individual subclasses after enrichment",
      "Marker score", "log2((mean expression in cell group + 0.1) / (mean expression outside group + 0.1))",
      "Enrichment test", "Hypergeometric over-representation (ORA)",
      "FDR correction", "Benjamini-Hochberg across merged module x cell-type tests"
    ),
    Subclass_Neuron_Map = subclass_neuron_map,
    Allen_Marker_Sets_Used = celltype_anno,
    Enrichment_Subclass_Detail = enrichment_subclass_detail,
    Enrichment_All = enrichment_results,
    Enrichment_FDR_0_05 = enrichment_results %>% filter(FDR < 0.05, Overlap > 0)
  ),
  "MEGENA_Allen_Brain_Cell_Enrichment.xlsx",
  rowNames = FALSE
)

write.csv(enrichment_subclass_detail, "MEGENA_Allen_Brain_Cell_Enrichment_subclass_detail.csv", row.names = FALSE)

write.csv(enrichment_results, "MEGENA_Allen_Brain_Cell_Enrichment.csv", row.names = FALSE)

library(ggplot2)
library(MEGENA)
library(RColorBrewer)

# Embedded Sunburst utility: repair missing, orphan, and self-referencing parents.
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

# Load the module hierarchy for the Sunburst plots.
module_file <- "MEGENA_module_table.txt"
if (!file.exists(module_file)) {
  stop("Module hierarchy file not found: ", module_file, call. = FALSE)
}
module.table <- read.delim(module_file, header = TRUE, stringsAsFactors = FALSE)

# Color Sunburst sectors by raw Pvalue < 0.05, as in the original script.
sunburst_sig_cutoff <- 0.05

allen_celltype_level_tag <- function(level) {
  dplyr::case_when(
    level == "Allen broad cell class" ~ "class",
    level == "Allen neuron class" ~ "neuron",
    grepl("subclass", level, ignore.case = TRUE) ~ "subclass",
    TRUE ~ "other"
  )
}

# Select the most significant cell-type annotation for each module.
module_summary <- enrichment_results %>%
  mutate(
    Celltype_Label = paste0("[", allen_celltype_level_tag(Level), "] ", Celltype),
    Rank_For_Top = Pvalue
  ) %>%
  group_by(Module) %>%
  slice_min(Rank_For_Top, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(
    Is_Significant = Pvalue < sunburst_sig_cutoff,
    Is_Significant_FDR = FDR < sunburst_sig_cutoff,
    Top_Celltype = ifelse(Is_Significant, Celltype_Label, "Not_Significant"),
    FE_plot = ifelse(Is_Significant, Fold_Enrichment, 0)
  ) %>%
  dplyr::select(
    Module, Level, Celltype, Celltype_Label, Top_Celltype, Is_Significant, Is_Significant_FDR,
    FE_plot, Fold_Enrichment, Pvalue, FDR, Rank_For_Top
  )

# Join annotations to the hierarchy.
mdf <- module.table %>%
  left_join(module_summary, by = c("module.id" = "Module"))

mdf$Top_Celltype[is.na(mdf$Top_Celltype)] <- "Not_Significant"
mdf$FE_plot[is.na(mdf$FE_plot)] <- 0
mdf$Is_Significant[is.na(mdf$Is_Significant)] <- FALSE
mdf$Top_Celltype <- as.factor(mdf$Top_Celltype)

if (exists("prepare_module_df_for_sunburst", mode = "function")) {
  mdf <- prepare_module_df_for_sunburst(mdf, id.col = "module.id", parent.col = "module.parent")
} else {
  warning("Sunburst hierarchy helper is unavailable; missing module.parent values may prevent plotting.")
}

# Assign discrete cell-type colors; nonsignificant sectors remain white.
celltypes <- levels(mdf$Top_Celltype)
n_ct <- length(celltypes)

if (n_ct <= 8) {
  colors <- brewer.pal(max(3, n_ct), "Set2")[seq_len(n_ct)]
} else {
  colors <- colorRampPalette(brewer.pal(8, "Set2"))(n_ct)
}
names(colors) <- celltypes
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
  ggsave("MEGENA_Sunburst_Allen_Celltype.pdf", sbobj, width = 10, height = 10)
  ggsave("MEGENA_Sunburst_Allen_Celltype.png", sbobj, width = 10, height = 10, dpi = 300)
  cat("\nAllen cell-type Sunburst saved: MEGENA_Sunburst_Allen_Celltype.pdf/png\n")
}, error = function(e) {
  cat("Error plotting categorical Sunburst:", conditionMessage(e), "\n")
})

# Draw the continuous fold-enrichment Sunburst.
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
      name = "Fold Enrichment\n(P < 0.05)",
      na.value = "white"
    ),
    id.col = "module.id",
    parent.col = "module.parent",
    theme.adjust = theme(panel.background = element_blank())
  )
  print(sbobj_fe)
  ggsave("MEGENA_Sunburst_Allen_Celltype_FE.pdf", sbobj_fe, width = 10, height = 10)
  ggsave("MEGENA_Sunburst_Allen_Celltype_FE.png", sbobj_fe, width = 10, height = 10, dpi = 300)
  cat("Fold-enrichment Sunburst saved: MEGENA_Sunburst_Allen_Celltype_FE.pdf/png\n")
}, error = function(e) {
  cat("Error plotting continuous Sunburst:", conditionMessage(e), "\n")
})

write.csv(mdf, "MEGENA_Sunburst_Allen_Celltype_merged.csv", row.names = FALSE)

cat("\nAllen brain cell-type enrichment analysis complete!\n")
