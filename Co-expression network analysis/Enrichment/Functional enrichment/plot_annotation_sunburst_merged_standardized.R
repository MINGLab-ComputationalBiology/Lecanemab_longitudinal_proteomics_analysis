#!/usr/bin/env Rscript
# Plot GO enrichment annotations on the MEGENA module hierarchy.
# Sunburst hierarchy utilities are embedded; no external utility script is required.
# Run from the same working directory as Enrich_by_msigdb_v2_GOslim_standardized.R.
# Input: GO_enrichment_results_GOslim/goslim/all_modules_GOSlim_BP.csv
# Input: MEGENA_module_table.txt
# Output: Module_Pathway_Sunburst_clustered.pdf and the original annotation CSV files.
# All paths are relative to the working directory; edit enrich_file for another input.
# Clustering, annotation selection, plotting settings, and console messages are preserved.

library(dplyr)
library(RColorBrewer)

# Embedded helper: remove invalid or duplicate IDs and repair invalid parent links.
prepare_module_df_for_sunburst <- function(mdf,
                                           id.col = "module.id",
                                           parent.col = "module.parent") {
  mdf <- as.data.frame(mdf, stringsAsFactors = FALSE)
  if (!all(c(id.col, parent.col) %in% colnames(mdf))) {
    stop("Module table is missing ", paste(c(id.col, parent.col), collapse = " / "), call. = FALSE)
  }

  mdf[[id.col]] <- as.character(mdf[[id.col]])
  mdf[[parent.col]] <- as.character(mdf[[parent.col]])

  bad_id <- is.na(mdf[[id.col]]) | mdf[[id.col]] == ""
  if (any(bad_id, na.rm = TRUE)) {
    message(sprintf("Sunburst hierarchy repair: removed %d rows with missing module.id", sum(bad_id, na.rm = TRUE)))
    mdf <- mdf[!bad_id, , drop = FALSE]
  }

  if (any(duplicated(mdf[[id.col]]), na.rm = TRUE)) {
    n_dup <- sum(duplicated(mdf[[id.col]]), na.rm = TRUE)
    message(sprintf("Sunburst hierarchy repair: found %d duplicate module.id rows; retaining the first", n_dup))
    mdf <- mdf[!duplicated(mdf[[id.col]]), , drop = FALSE]
  }

  virtual_root <- ".__MEGENA_ROOT__"
  valid_ids <- mdf[[id.col]]

  invalid_parent <- is.na(mdf[[parent.col]]) |
    mdf[[parent.col]] == "" |
    toupper(mdf[[parent.col]]) == "NA"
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

  na_parent <- is.na(mdf[[parent.col]])
  na_id <- is.na(mdf[[id.col]])
  if (any(na_parent, na.rm = TRUE) || any(na_id, na.rm = TRUE)) {
    bad_rows <- which(na_parent | na_id)
    stop(
      "Sunburst hierarchy still contains NA (module.id=", sum(na_id, na.rm = TRUE),
      ", module.parent=", sum(na_parent, na.rm = TRUE), "）。",
      "Affected row indices: ", paste(head(bad_rows, 10), collapse = ", "),
      call. = FALSE
    )
  }

  mdf[mdf[[id.col]] != virtual_root, , drop = FALSE]
}

# GO clustering configuration; retain original defaults and fallback methods.
go_cluster_enabled <- TRUE
go_cluster_n <- 8
go_cluster_min_terms <- 2
go_cluster_max_k <- 10
go_cluster_sim_cutoff <- 0.55

# GO term preparation, similarity, and clustering helpers.
normalize_desc <- function(x) {
  trimws(as.character(x))
}

compute_go_term_meta <- function(enrich_df, pathway_ids) {
  enrich_df %>%
    mutate(
      ID = normalize_go_id(ID),
      Description = normalize_desc(Description)
    ) %>%
    filter(ID %in% normalize_go_id(pathway_ids)) %>%
    group_by(ID) %>%
    summarise(
      Description = dplyr::first(Description),
      best_padj = min(p.adjust, na.rm = TRUE),
      module_hits = dplyr::n_distinct(Module),
      GeneRatio = dplyr::first(GeneRatio),
      BgRatio = dplyr::first(BgRatio),
      pvalue = min(pvalue, na.rm = TRUE),
      p.adjust = min(p.adjust, na.rm = TRUE),
      qvalue = if ("qvalue" %in% names(enrich_df)) min(qvalue, na.rm = TRUE) else min(p.adjust, na.rm = TRUE),
      geneID = dplyr::first(geneID),
      Count = max(Count, na.rm = TRUE),
      .groups = "drop"
    )
}

estimate_cluster_k <- function(n_terms, n_clusters = NULL, max_k = 10) {
  if (!is.null(n_clusters)) {
    return(min(as.integer(n_clusters), n_terms))
  }
  min(max_k, max(3L, floor(n_terms / 4)))
}

build_cluster_labels <- function(term_df, cluster_vec) {
  term_df %>%
    mutate(GO_Cluster = as.integer(cluster_vec[ID])) %>%
    group_by(GO_Cluster) %>%
    mutate(
      Cluster_Representative = Description[which.max(module_hits * 1000 - best_padj)][1],
      Cluster_Label = Cluster_Representative,
      Cluster_Size = dplyr::n()
    ) %>%
    ungroup() %>%
    distinct(ID, .keep_all = TRUE)
}

cluster_by_similarity_matrix <- function(term_meta, sim_mat, n_clusters, cluster_method) {
  aligned <- align_sim_matrix(sim_mat, term_meta$ID)
  if (is.null(aligned) || length(aligned$ids) < 2) {
    return(NULL)
  }

  sim_mat <- aligned$sim
  ids <- aligned$ids
  term_use <- term_meta %>% filter(ID %in% ids)
  hc <- stats::hclust(stats::as.dist(1 - sim_mat), method = "average")

  k <- estimate_cluster_k(length(ids), n_clusters = n_clusters, max_k = go_cluster_max_k)
  cl <- stats::cutree(hc, k = k)
  names(cl) <- names(cl)

  clustered <- build_cluster_labels(term_use, cl)
  singletons <- term_meta %>%
    filter(!ID %in% ids) %>%
    mutate(
      GO_Cluster = seq(max(clustered$GO_Cluster, na.rm = TRUE) + 1L,
                       by = 1L, length.out = dplyr::n()),
      Cluster_Representative = Description,
      Cluster_Label = Description,
      Cluster_Size = 1L
    )

  bind_rows(clustered, singletons) %>%
    mutate(Cluster_Method = cluster_method)
}

cluster_by_description_text <- function(term_meta, n_clusters) {
  desc <- term_meta$Description
  if (length(desc) < 2) {
    return(NULL)
  }

  if (requireNamespace("stringdist", quietly = TRUE)) {
    dist_mat <- stringdist::stringdistmatrix(desc, desc, method = "jw")
  } else {
    tokens <- strsplit(tolower(desc), "[^a-z0-9]+")
    dist_mat <- matrix(0, nrow = length(desc), ncol = length(desc))
    for (i in seq_along(desc)) {
      for (j in seq_along(desc)) {
        if (i == j) next
        inter <- length(intersect(tokens[[i]], tokens[[j]]))
        union <- length(union(tokens[[i]], tokens[[j]]))
        sim <- if (union == 0) 0 else inter / union
        dist_mat[i, j] <- 1 - sim
      }
    }
  }

  hc <- stats::hclust(stats::as.dist(dist_mat), method = "average")
  k <- estimate_cluster_k(nrow(term_meta), n_clusters = n_clusters, max_k = go_cluster_max_k)
  cl <- stats::cutree(hc, k = k)
  names(cl) <- term_meta$ID

  build_cluster_labels(term_meta, cl) %>%
    mutate(
      Cluster_Method = if (requireNamespace("stringdist", quietly = TRUE)) {
        "Description string distance"
      } else {
        "Description token Jaccard"
      },
      Cluster_Size = dplyr::n()
    )
}

normalize_go_id <- function(x) {
  x <- trimws(as.character(x))
  ifelse(grepl("^GO:", x, ignore.case = TRUE), x, paste0("GO:", x))
}

align_sim_matrix <- function(sim_mat, ids) {
  sim_mat <- as.matrix(sim_mat)
  ids <- unique(normalize_go_id(ids))

  mat_ids <- intersect(
    normalize_go_id(rownames(sim_mat)),
    normalize_go_id(colnames(sim_mat))
  )
  if (length(mat_ids) > 0) {
    rownames(sim_mat) <- normalize_go_id(rownames(sim_mat))
    colnames(sim_mat) <- normalize_go_id(colnames(sim_mat))
  } else if (nrow(sim_mat) == length(ids) && ncol(sim_mat) == length(ids)) {
    rownames(sim_mat) <- ids
    colnames(sim_mat) <- ids
    mat_ids <- ids
  } else {
    return(NULL)
  }

  common_ids <- intersect(ids, mat_ids)
  if (length(common_ids) < 2) {
    return(NULL)
  }

  sim_aligned <- sim_mat[common_ids, common_ids, drop = FALSE]
  sim_aligned[!is.finite(sim_aligned)] <- 0
  diag(sim_aligned) <- pmax(diag(sim_aligned), 1)

  list(sim = sim_aligned, ids = common_ids)
}

build_enrich_result_for_clustering <- function(term_df) {
  if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
    return(NULL)
  }

  result <- data.frame(
    ID = term_df$ID,
    Description = term_df$Description,
    GeneRatio = term_df$GeneRatio,
    BgRatio = term_df$BgRatio,
    pvalue = term_df$pvalue,
    p.adjust = term_df$p.adjust,
    qvalue = if ("qvalue" %in% names(term_df)) term_df$qvalue else term_df$p.adjust,
    geneID = term_df$geneID,
    Count = term_df$Count,
    row.names = term_df$ID,
    stringsAsFactors = FALSE
  )

  gene_sets <- stats::setNames(strsplit(result$geneID, "/", fixed = TRUE), result$ID)
  all_genes <- unique(unlist(gene_sets))

  methods::new(
    "enrichResult",
    result = result,
    pvalueCutoff = 1,
    pAdjustMethod = "BH",
    qvalueCutoff = 1,
    organism = "hsa",
    ontology = "BP",
    gene = all_genes,
    keytype = "SYMBOL",
    universe = all_genes,
    geneSets = gene_sets,
    readable = FALSE
  )
}

cluster_go_terms_semantic <- function(enrich_df,
                                      pathway_ids,
                                      n_clusters = go_cluster_n,
                                      max_k = go_cluster_max_k) {
  pathway_ids <- unique(pathway_ids[!is.na(pathway_ids) & pathway_ids != ""])
  if (length(pathway_ids) == 0) {
    return(tibble())
  }

  term_meta <- compute_go_term_meta(enrich_df, pathway_ids)

  if (nrow(term_meta) == 1) {
    return(term_meta %>%
      transmute(
        ID, Description,
        GO_Cluster = 1L,
        Cluster_Label = Description,
        Cluster_Representative = Description,
        Cluster_Size = 1L,
        Cluster_Method = "single term"
      ))
  }

  clustered <- NULL

  if (requireNamespace("GOSemSim", quietly = TRUE)) {
    sem_data <- tryCatch(
      GOSemSim::godata("org.Hs.eg.db", ont = "BP"),
      error = function(e) NULL
    )
    if (!is.null(sem_data)) {
      sim_mat <- GOSemSim::mgoSim(
        term_meta$ID, term_meta$ID,
        semData = sem_data, measure = "Wang", combine = "BMA"
      )
      clustered <- cluster_by_similarity_matrix(
        term_meta, sim_mat, n_clusters,
        cluster_method = "GOSemSim Wang similarity"
      )
    }
  }

  if (is.null(clustered) && requireNamespace("enrichplot", quietly = TRUE)) {
    er <- build_enrich_result_for_clustering(term_meta)
    if (!is.null(er)) {
      ego_sim <- tryCatch(enrichplot::pairwise_termsim(er), error = function(e) NULL)
      if (!is.null(ego_sim) && !is.null(ego_sim@termsim)) {
        clustered <- cluster_by_similarity_matrix(
          term_meta, ego_sim@termsim, n_clusters,
          cluster_method = "clusterProfiler pairwise_termsim (Wang)"
        )
      }
    }
  }

  if (is.null(clustered)) {
    clustered <- cluster_by_description_text(term_meta, n_clusters)
  }

  if (is.null(clustered)) {
    warning("GO clustering failed; treating each pathway as a separate cluster.")
    return(term_meta %>%
      mutate(
        GO_Cluster = dplyr::row_number(),
        Cluster_Label = Description,
        Cluster_Representative = Description,
        Cluster_Size = 1L,
        Cluster_Method = "fallback singleton"
      ))
  }

  reduction_ratio <- n_distinct(clustered$Cluster_Label) / nrow(clustered)
  if (reduction_ratio > 0.75) {
    cat(sprintf(
      "Semantic clustering merged few pathways (%d pathways -> %d clusters); using description-based clustering...\n",
      nrow(clustered), n_distinct(clustered$Cluster_Label)
    ))
    text_clustered <- cluster_by_description_text(term_meta, n_clusters)
    if (!is.null(text_clustered) &&
        n_distinct(text_clustered$Cluster_Label) < n_distinct(clustered$Cluster_Label)) {
      clustered <- text_clustered
    }
  }

  clustered %>%
    dplyr::select(ID, Description, GO_Cluster, Cluster_Label,
                  Cluster_Representative, Cluster_Size, Cluster_Method)
}

map_pathways_to_clusters <- function(module_summary, pathway_cluster_map) {
  if (nrow(pathway_cluster_map) == 0) {
    return(module_summary %>%
      mutate(
        Top_Pathway_Original = Top_Pathway,
        Top_Pathway_ID = Top_Pathway_ID,
        Top_GO_Cluster = Top_Pathway
      ))
  }

  id_map <- pathway_cluster_map %>%
    distinct(ID, Cluster_Label, GO_Cluster, Cluster_Representative, Cluster_Size)

  module_summary %>%
    mutate(Top_Pathway_ID = normalize_go_id(Top_Pathway_ID)) %>%
    left_join(id_map, by = c("Top_Pathway_ID" = "ID")) %>%
    mutate(
      Top_Pathway_Original = Top_Pathway,
      Top_GO_Cluster = dplyr::case_when(
        is.na(Top_Pathway) ~ NA_character_,
        Top_Pathway == "NA" ~ "NA",
        !is.na(Cluster_Label) ~ Cluster_Label,
        TRUE ~ Top_Pathway
      )
    )
}

# Read the GO Slim output produced by the companion enrichment script.
enrich_file <- "GO_enrichment_results_GOslim/goslim/all_modules_GOSlim_BP.csv"

if (!file.exists(enrich_file)) {
  stop(sprintf("Error: enrichment result file not found: '%s'", enrich_file))
}

enrich_df <- read.csv(enrich_file, stringsAsFactors = FALSE, check.names = FALSE)

required_enrich_cols <- c("ID", "Description", "p.adjust", "Module")
if (!all(required_enrich_cols %in% colnames(enrich_df))) {
  stop(sprintf("Enrichment results are missing columns: %s",
               paste(setdiff(required_enrich_cols, colnames(enrich_df)), collapse = ", ")))
}

cat(sprintf("Enrichment results: %d rows across %d modules\n",
            nrow(enrich_df), length(unique(enrich_df$Module))))

# Retain pathways with adjusted P < 0.05.
sig_enrich <- enrich_df %>%
  filter(p.adjust < 0.05)

cat(sprintf("Significant entries (p.adjust < 0.05): %d rows\n", nrow(sig_enrich)))

pathway_freq <- sig_enrich %>%
  group_by(ID, Description) %>%
  summarise(
    n_modules  = n_distinct(Module),
    mean_padj  = mean(p.adjust),
    .groups    = "drop"
  ) %>%
  arrange(desc(n_modules), mean_padj)

cat("\nMost frequent pathways across modules (top 20):\n")
print(head(pathway_freq, 20))

# Initial shared-pathway assignment; the hierarchy-based assignment below supersedes it.
min_shared_modules <- 2

shared_pathways <- pathway_freq %>%
  filter(n_modules >= min_shared_modules)

module_summary_shared <- sig_enrich %>%
  filter(ID %in% shared_pathways$ID) %>%
  left_join(shared_pathways %>% dplyr::select(ID, n_modules), by = "ID") %>%
  group_by(Module) %>%
  arrange(desc(n_modules), p.adjust, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  dplyr::select(Module, Top_Pathway = Description)

module_summary_fallback <- sig_enrich %>%
  filter(!Module %in% module_summary_shared$Module) %>%
  group_by(Module) %>%
  arrange(p.adjust, .by_group = TRUE) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(n_modules = 1L) %>%
  dplyr::select(Module, Top_Pathway = Description)

module_summary <- bind_rows(module_summary_shared, module_summary_fallback)

cat(sprintf("\nModule-pathway assignments (%d modules, %d unique pathways):\n",
            nrow(module_summary), n_distinct(module_summary$Top_Pathway)))
print(module_summary)

cat("\nModules covered by each pathway:\n")
module_summary %>%
  count(Top_Pathway, sort = TRUE) %>%
  print()

# Read the MEGENA hierarchy and assign pathways in parent-before-child order.
module_file <- "MEGENA_module_table.txt"

if(!file.exists(module_file)) {
  stop(sprintf("Error: file not found: '%s'!\nEnsure that the file exists.", module_file))
}

module.table <- read.table(module_file, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
module.table$module.id <- trimws(as.character(module.table$module.id))
module.table$module.parent <- trimws(as.character(module.table$module.parent))

hierarchy <- module.table %>%
  dplyr::select(module.id, module.parent) %>%
  filter(module.id != "M1")

get_bfs_order <- function(hier) {
  result  <- character(0)
  current <- hier$module.id[hier$module.parent == "M1"]
  while (length(current) > 0) {
    result  <- c(result, current)
    current <- hier$module.id[hier$module.parent %in% current]
  }
  return(result)
}

bfs_order <- get_bfs_order(hierarchy)
cat(sprintf("BFS hierarchy order: %d modules\n", length(bfs_order)))

assigned <- list()

for (mod in bfs_order) {
  parent  <- hierarchy$module.parent[hierarchy$module.id == mod]
  mod_sig <- sig_enrich %>%
    mutate(
      ID = normalize_go_id(ID),
      Description = normalize_desc(Description)
    ) %>%
    filter(Module == mod) %>%
    arrange(p.adjust)

  if (nrow(mod_sig) == 0) {
    assigned[[mod]] <- list(id = NA_character_, description = NA_character_)
    next
  }

  pick_row <- function(df) {
    list(id = df$ID[1], description = df$Description[1])
  }

  if (parent == "M1") {
    assigned[[mod]] <- pick_row(mod_sig)
  } else {
    parent_pathway <- assigned[[parent]]$description

    if (!is.null(parent_pathway) && !is.na(parent_pathway)) {
      shared <- mod_sig %>% filter(Description == parent_pathway)
      assigned[[mod]] <- if (nrow(shared) > 0) pick_row(shared) else pick_row(mod_sig)
    } else {
      assigned[[mod]] <- pick_row(mod_sig)
    }
  }
}

module_summary <- tibble(
  Module = names(assigned),
  Top_Pathway_ID = vapply(assigned, function(x) x$id, character(1)),
  Top_Pathway = vapply(assigned, function(x) x$description, character(1))
)

cat(sprintf("\nModule-pathway assignments (%d modules, %d unique pathways):\n",
            nrow(module_summary),
            n_distinct(na.omit(module_summary$Top_Pathway))))
print(module_summary)

cat("\nModules covered by each pathway:\n")
module_summary %>%
  filter(!is.na(Top_Pathway)) %>%
  count(Top_Pathway, sort = TRUE) %>%
  print()

# Cluster the selected GO terms and construct category labels.
used_pathway_ids <- module_summary %>%
  filter(!is.na(Top_Pathway_ID), Top_Pathway_ID != "") %>%
  pull(Top_Pathway_ID) %>%
  unique()

pathway_cluster_map <- tibble()
if (go_cluster_enabled && length(used_pathway_ids) >= go_cluster_min_terms) {
  cat(sprintf("\nPerforming semantic clustering of %d GO pathways...\n", length(used_pathway_ids)))
  pathway_cluster_map <- cluster_go_terms_semantic(
    enrich_df = sig_enrich,
    pathway_ids = used_pathway_ids,
    n_clusters = go_cluster_n,
    max_k = go_cluster_max_k
  )
  cat(sprintf(
    "Clustering complete: %d pathways -> %d clusters\n",
    nrow(pathway_cluster_map),
    n_distinct(pathway_cluster_map$Cluster_Label)
  ))
  print(
    pathway_cluster_map %>%
      count(Cluster_Label, GO_Cluster, Cluster_Size, name = "n_terms") %>%
      arrange(desc(n_terms), GO_Cluster)
  )
  write.csv(pathway_cluster_map, "go_pathway_cluster_map.csv", row.names = FALSE)
} else if (go_cluster_enabled) {
  cat("\nToo few significant pathways; skipping GO semantic clustering.\n")
}

module_summary <- map_pathways_to_clusters(module_summary, pathway_cluster_map)

cat(sprintf(
  "\nSunburst will use %d GO clusters (originally %d pathways)\n",
  n_distinct(na.omit(module_summary$Top_GO_Cluster)),
  n_distinct(na.omit(module_summary$Top_Pathway_Original))
))

cat("\nModules covered by each cluster:\n")
module_summary %>%
  filter(!is.na(Top_GO_Cluster), Top_GO_Cluster != "NA") %>%
  count(Top_GO_Cluster, sort = TRUE) %>%
  print()

mdf <- module.table %>%
  left_join(
    module_summary %>%
      dplyr::select(Module, Top_Pathway_Original, Top_GO_Cluster, GO_Cluster, Cluster_Representative),
    by = c("module.id" = "Module")
  )

mdf$Top_Category <- ifelse(
  is.na(mdf$Top_GO_Cluster) | mdf$Top_GO_Cluster == "",
  ifelse(is.na(mdf$Top_Pathway_Original), "NA", mdf$Top_Pathway_Original),
  mdf$Top_GO_Cluster
)
mdf$Top_Category[is.na(mdf$Top_Category)] <- "NA"
mdf$Top_Category <- as.factor(mdf$Top_Category)

mdf <- prepare_module_df_for_sunburst(mdf, id.col = "module.id", parent.col = "module.parent")

hier_check <- mdf[, c("module.parent", "module.id")]
if (any(is.na(hier_check))) {
  bad <- which(is.na(hier_check$module.parent) | is.na(hier_check$module.id))
  stop(
    "Hierarchy columns still contain NA; cannot plot. Affected module.id values: ",
    paste(mdf$module.id[bad], collapse = ", "),
    call. = FALSE
  )
}

cat("Preview of mdf:\n")
print(head(mdf, 10))
cat(sprintf("\nTotal: %d rows\n\n", nrow(mdf)))

pathway_distribution <- mdf %>%
  group_by(Top_Category) %>%
  summarise(n_modules = n(), .groups = "drop") %>%
  arrange(desc(n_modules))

cat("Module distribution across pathways:\n")
print(pathway_distribution)
cat("\n")

library(dplyr)
library(MEGENA)
library(RColorBrewer)
library(ggplot2)

# Assign colors to the resulting GO categories.
pathways <- levels(mdf$Top_Category)
n_pathways <- length(pathways)

cat(sprintf("Total GO clusters after clustering: %d\n", n_pathways))

if (n_pathways <= 8) {
  colors <- brewer.pal(max(3, n_pathways), "Set2")[1:n_pathways]
} else if (n_pathways <= 12) {
  colors <- brewer.pal(n_pathways, "Set3")
} else {
  colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_pathways)
}

names(colors) <- pathways

if ("NA" %in% names(colors)) {
  colors["NA"] <- "white"
}

cat("\nColor assignments:\n")
print(colors)
cat("\n")

cat("Drawing Sunburst plot...\n")

mdf <- prepare_module_df_for_sunburst(mdf, id.col = "module.id", parent.col = "module.parent")

# Draw and export the Sunburst using the original plot settings.
sbobj <- draw_sunburst_wt_fill(
  module.df = mdf,
  feat.col = "Top_Category",
  fill.type = "discrete",
  fill.scale = scale_fill_manual(values = colors, na.value = "white"),
  id.col = "module.id",
  parent.col = "module.parent",
  theme.adjust = theme(
    panel.background = element_blank(),
    plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
    legend.position = "right",
    legend.text = element_text(size = 10)
  )
) +
  labs(
    title = "Module GO Pathway Enrichment (Semantic Clusters)",
    fill = "GO cluster"
  )

print(sbobj)

ggsave("Module_Pathway_Sunburst_clustered.pdf", sbobj, width = 16, height = 10)
cat("\nSunburst plot saved to: Module_Pathway_Sunburst_clustered.pdf\n")

write.csv(mdf, "mdf_with_pathway_clusters.csv", row.names = FALSE)
cat("mdf data saved to: mdf_with_pathway_clusters.csv\n")

write.csv(module_summary, "module_pathway_cluster_summary.csv", row.names = FALSE)
cat("Module-pathway mapping saved to: module_pathway_cluster_summary.csv\n")
