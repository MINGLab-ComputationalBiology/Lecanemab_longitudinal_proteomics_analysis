#!/usr/bin/env Rscript
# GO BP and GO Slim over-representation analysis of MEGENA modules.
# Run from the folder containing MEGENA_module.tsv and background_proteins.txt.
# All local input and output paths are relative to the working directory.
# Outputs retain their original names under GO_enrichment_results_GOslim/.
# GO Slim annotations are retrieved online from Ensembl BioMart.
# IMPORTANT: GO Slim BP filtering is disabled in the original implementation.
# Results may include BP, MF, and CC despite the historical BP filenames.
# Statistical settings, plotting calls, data labels, and console messages are preserved.

library(clusterProfiler)
library(org.Hs.eg.db)
library(dplyr)
library(writexl)
library(ggtree)
library(biomaRt)
library(ggplot2)
library(enrichplot)
library(GO.db)

# Read module membership and the measured protein background.
gene_module <- read.table("MEGENA_module.tsv", header = TRUE, sep = "\t", stringsAsFactors = FALSE)

bg <- read.delim(
  "background_proteins.txt",
  header = FALSE,
  stringsAsFactors = FALSE
)[,1]

bg <- unique(bg)
bg <- bg[!is.na(bg) & bg != ""]

cat("Original protein count:", length(unique(gene_module$id)), "\n")

# Identifier conversion helpers; preserve the original fallback order.
convert_protein_to_gene <- function(protein_ids) {
  ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")

  tryCatch({
    conversion <- getBM(
      attributes = c('uniprotswissprot', 'hgnc_symbol', 'entrezgene_id'),
      filters = 'uniprotswissprot',
      values = protein_ids,
      mart = ensembl
    )
    return(conversion)
  }, error = function(e) {
    cat("UniProt mapping failed; trying alternative methods\n")
    return(NULL)
  })
}

convert_with_orgdb <- function(protein_ids) {
  id_types <- c("SYMBOL", "ALIAS", "UNIPROT", "REFSEQ", "ENSEMBL")

  for (id_type in id_types) {
    tryCatch({
      conversion <- mapIds(
        org.Hs.eg.db,
        keys = protein_ids,
        column = "SYMBOL",
        keytype = id_type,
        multiVals = "first"
      )

      valid_conversions <- sum(!is.na(conversion))
      if (valid_conversions > 0) {
        cat("Using", id_type, "successfully mapped", valid_conversions, "IDs\n")
        return(data.frame(
          protein_id = names(conversion),
          gene_symbol = as.character(conversion),
          stringsAsFactors = FALSE
        ))
      }
    }, error = function(e) {
      NULL
    })
  }
  return(NULL)
}

cat("\nStarting ID mapping...\n")
# Convert module protein identifiers.
protein_ids <- unique(gene_module$id)

id_mapping <- convert_with_orgdb(protein_ids)

if (is.null(id_mapping) || sum(!is.na(id_mapping$gene_symbol)) < length(protein_ids) * 0.5) {
  cat("Attempting mapping with biomaRt...\n")
  biomart_result <- convert_protein_to_gene(protein_ids)

  if (!is.null(biomart_result) && nrow(biomart_result) > 0) {
    id_mapping <- data.frame(
      protein_id = biomart_result$uniprotswissprot,
      gene_symbol = biomart_result$hgnc_symbol,
      stringsAsFactors = FALSE
    )
  }
}

if (!is.null(id_mapping)) {
  id_mapping <- id_mapping[!is.na(id_mapping$gene_symbol) & id_mapping$gene_symbol != "", ]

  gene_module_converted <- gene_module %>%
    left_join(id_mapping, by = c("id" = "protein_id")) %>%
    filter(!is.na(gene_symbol))

  cat("\nMapping statistics:\n")
  cat("Original protein ID count:", length(protein_ids), "\n")
  cat("Successfully mapped IDs:", nrow(id_mapping), "\n")
  cat("Mapping rate:", round(nrow(id_mapping) / length(protein_ids) * 100, 2), "%\n")

  write.csv(id_mapping, "id_mapping_result.csv", row.names = FALSE)

  write.table(gene_module_converted,
              "gene_module_converted.txt",
              sep = "\t",
              row.names = FALSE,
              quote = FALSE)

} else {
  cat("Warning: ID mapping failed; check the protein identifier format\n")
  stop("ID mapping failed")
}

cat("\nMapping background protein IDs to gene symbols for GO Slim...\n")

# Convert background identifiers for the GO Slim analysis.
bg_id_mapping <- convert_with_orgdb(bg)

if (is.null(bg_id_mapping) || sum(!is.na(bg_id_mapping$gene_symbol)) < length(bg) * 0.3) {
  cat("Attempting background gene mapping with biomaRt...\n")
  bg_biomart <- tryCatch({
    ensembl_bg <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
    getBM(
      attributes = c('uniprotswissprot', 'hgnc_symbol'),
      filters    = 'uniprotswissprot',
      values     = bg,
      mart       = ensembl_bg
    )
  }, error = function(e) {
    cat("Background gene mapping with biomaRt failed:", e$message, "\n")
    return(NULL)
  })

  if (!is.null(bg_biomart) && nrow(bg_biomart) > 0) {
    bg_id_mapping <- data.frame(
      protein_id  = bg_biomart$uniprotswissprot,
      gene_symbol = bg_biomart$hgnc_symbol,
      stringsAsFactors = FALSE
    )
  }
}

if (!is.null(bg_id_mapping)) {
  bg_genes <- unique(bg_id_mapping$gene_symbol[
    !is.na(bg_id_mapping$gene_symbol) & bg_id_mapping$gene_symbol != ""
  ])
  cat("Background gene mapping complete:", length(bg_genes), "gene symbols\n")
} else {

  bg_genes <- bg
  cat("Warning: background mapping failed; using original identifiers as background\n")
}

# Retrieve GO Slim GOA annotations from Ensembl BioMart.
build_goslim_bp_database <- function(all_genes) {
  cat("\nRetrieving GO Slim GOA annotations from biomaRt...\n")

  mart <- tryCatch(
    useMart("ensembl", dataset = "hsapiens_gene_ensembl"),
    error = function(e) {
      cat("biomaRt connection failed:", e$message, "\n")
      return(NULL)
    }
  )
  if (is.null(mart)) return(NULL)

  slim_annot <- tryCatch({
    getBM(
      attributes = c("hgnc_symbol",
                     "goslim_goa_accession",
                     "goslim_goa_description"),
      filters    = "hgnc_symbol",
      values     = all_genes,
      mart       = mart
    )
  }, error = function(e) {
    cat("GO Slim annotation retrieval failed:", e$message, "\n")
    return(NULL)
  })

  if (is.null(slim_annot) || nrow(slim_annot) == 0) {
    cat("Warning: unable to retrieve GO Slim annotations\n")
    return(NULL)
  }

  slim_annot <- slim_annot[
    !is.na(slim_annot$hgnc_symbol)          & slim_annot$hgnc_symbol != ""          &
    !is.na(slim_annot$goslim_goa_accession) & slim_annot$goslim_goa_accession != "",
  ]

  go_ont <- AnnotationDbi::select(
  GO.db,
  keys    = unique(slim_annot$goslim_goa_accession),
  columns = "ONTOLOGY",
  keytype = "GOID"
  )

# IMPORTANT: retain all retrieved ontologies, as in the original code; no BP-only filter is applied.
  slim_annot_bp <- slim_annot
  if (nrow(slim_annot_bp) == 0) {
    cat("Warning: no GO Slim annotations remain; check the gene identifier format\n")
    return(NULL)
  }

  term2gene <- unique(slim_annot_bp[, c("goslim_goa_accession", "hgnc_symbol")])
  colnames(term2gene) <- c("term", "gene")

  term2name <- unique(slim_annot_bp[, c("goslim_goa_accession", "goslim_goa_description")])
  colnames(term2name) <- c("term", "name")

  cat("GO Slim database construction complete:\n")
  cat("  GO Slim term count:", nrow(term2name), "\n")
  cat("  Genes covered:", length(unique(term2gene$gene)), "\n")

  return(list(term2gene = term2gene, term2name = term2name))
}

all_genes_for_slim <- unique(c(gene_module_converted$gene_symbol, bg_genes))

goslim_db <- build_goslim_bp_database(all_genes_for_slim)

if (!dir.exists("GO_enrichment_results_GOslim")) {
  dir.create("GO_enrichment_results_GOslim")
}
if (!dir.exists("GO_enrichment_results_GOslim/goslim")) {
  dir.create("GO_enrichment_results_GOslim/goslim")
}

if (!is.null(goslim_db)) {

  write.csv(goslim_db$term2name,
            "GO_enrichment_results_GOslim/goslim/goslim_bp_term_list.csv",
            row.names = FALSE)
  cat("GO Slim term list saved\n")
} else {
  cat("Warning: GO Slim database construction failed; skipping GO Slim analysis\n")
}

# Run over-representation analysis with the custom GO Slim term-to-gene mapping.
enrich_goslim <- function(gene_list, term2gene, term2name, universe = NULL,
                          pvalueCutoff  = 0.05,
                          pAdjustMethod = "BH",
                          qvalueCutoff  = 0.2,
                          minGSSize     = 5,
                          maxGSSize     = 500) {
  tryCatch({
    result <- enricher(
      gene          = gene_list,
      TERM2GENE     = term2gene,
      TERM2NAME     = term2name,
      universe      = universe,
      pvalueCutoff  = pvalueCutoff,
      pAdjustMethod = pAdjustMethod,
      qvalueCutoff  = qvalueCutoff,
      minGSSize     = minGSSize,
      maxGSSize     = maxGSSize
    )
    return(result)
  }, error = function(e) {
    cat("  GO Slim enrichment error:", e$message, "\n")
    return(NULL)
  })
}

# Analyze each module using the original GO BP and GO Slim settings.
modules <- unique(gene_module_converted$module)

enrichment_results        <- list()
goslim_enrichment_results <- list()

for (module_name in modules) {
  cat("\nAnalyzing module:", module_name, "\n")

  module_genes <- gene_module_converted$gene_symbol[gene_module_converted$module == module_name]
  module_genes <- unique(module_genes)

  cat("  Genes in module:", length(module_genes), "\n")

  if (length(module_genes) < 3) {
    cat("  Module", module_name, "Too few genes; skipping\n")
    next
  }

  tryCatch({
    ego <- enrichGO(
      gene          = module_genes,
      OrgDb         = org.Hs.eg.db,
      keyType       = "SYMBOL",
      ont           = "BP",
      pvalueCutoff  = 0.05,
      universe      = bg,
      pAdjustMethod = "BH",
      qvalueCutoff  = 0.2,
      minGSSize     = 10,
      maxGSSize     = 500,
      readable      = TRUE
    )

    if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
      enrichment_results[[module_name]] <- ego

      result_df <- as.data.frame(ego)
      write.csv(result_df,
                file = paste0("GO_enrichment_results_GOslim/", module_name, "_GO_BP.csv"),
                row.names = FALSE)

      cat("  Module", module_name, "found", nrow(result_df), "significantly enriched GO BP pathways\n")

      if (nrow(result_df) >= 2) {
        ego_simplified <- simplify(ego, cutoff = 0.7, by = "p.adjust", select_fun = min)
        ego_pairwise   <- pairwise_termsim(ego_simplified)

        p_emap <- emapplot(ego_pairwise,
                           showCategory        = 30,
                           cex_label_category  = 0.6,
                           layout              = "nicely") +
          ggtitle(paste("GO BP Enrichment Network -", module_name))

        p_emap_group <- emapplot(ego_pairwise, node_label = "group") +
          ggtitle(paste("GO BP Enrichment Network -", module_name))

        p_tree <- treeplot(ego_pairwise,
                           cladelab_offset    = 8,
                           tiplab_offset      = .3,
                           fontsize_cladelab  = 5) +
          hexpand(.2) +
          ggtitle(paste("GO BP Enrichment Network -", module_name))

        ggsave(paste0("GO_enrichment_results_GOslim/", module_name, "_emapplot.pdf"),
               plot = p_emap, width = 12, height = 10)
        ggsave(paste0("GO_enrichment_results_GOslim/", module_name, "_emapplot_group.pdf"),
               plot = p_emap_group, width = 12, height = 10)
        ggsave(paste0("GO_enrichment_results_GOslim/", module_name, "_treeplot.pdf"),
               plot = p_tree, width = 12, height = 10)

        cat("  Saved", module_name, "emapplot\n")
      }

      p_dot <- dotplot(ego, showCategory = 20) +
        ggtitle(paste("GO BP Enrichment -", module_name))
      ggsave(paste0("GO_enrichment_results_GOslim/", module_name, "_dotplot.pdf"),
             plot = p_dot, width = 10, height = 8)

    } else {
      cat("  Module", module_name, "No significantly enriched GO BP pathways found\n")
    }

  }, error = function(e) {
    cat("  Module", module_name, "GO BP analysis error:", e$message, "\n")
  })

  if (!is.null(goslim_db)) {
    cat("  Running GO Slim enrichment analysis...\n")

    slim_result <- enrich_goslim(
      gene_list     = module_genes,
      term2gene     = goslim_db$term2gene,
      term2name     = goslim_db$term2name,
      universe      = bg_genes,
      pvalueCutoff  = 0.05,
      qvalueCutoff  = 0.2,
      minGSSize     = 5
    )

    if (!is.null(slim_result) && nrow(as.data.frame(slim_result)) > 0) {
      goslim_enrichment_results[[module_name]] <- slim_result
      slim_df <- as.data.frame(slim_result)

      write.csv(slim_df,
                file = paste0("GO_enrichment_results_GOslim/goslim/", module_name, "_GOSlim_BP.csv"),
                row.names = FALSE)

      cat("  Found", nrow(slim_df), "significant GO Slim pathways:\n")
      for (i in seq_len(min(5, nrow(slim_df)))) {
        cat("    -", slim_df$Description[i],
            "(padj =", round(slim_df$p.adjust[i], 4), ")\n")
      }

      p_slim_dot <- dotplot(slim_result, showCategory = 20) +
        ggtitle(paste("GO Slim BP Enrichment -", module_name)) +
        theme(axis.text.y = element_text(size = 10))
      ggsave(paste0("GO_enrichment_results_GOslim/goslim/", module_name, "_GOSlim_dotplot.pdf"),
             plot = p_slim_dot, width = 10, height = 8)

      if (nrow(slim_df) >= 2) {
        p_slim_bar <- barplot(slim_result, showCategory = 20) +
          ggtitle(paste("GO Slim BP Enrichment -", module_name)) +
          theme(axis.text.y = element_text(size = 10))
        ggsave(paste0("GO_enrichment_results_GOslim/goslim/", module_name, "_GOSlim_barplot.pdf"),
               plot = p_slim_bar, width = 10, height = 8)
      }

    } else {
      cat("  Module", module_name, "No significant GO Slim pathways found\n")
    }
  }
}

# Export combined GO BP results.
if (length(enrichment_results) > 0) {
  all_results <- lapply(names(enrichment_results), function(module_name) {
    df <- as.data.frame(enrichment_results[[module_name]])
    df$Module <- module_name
    return(df)
  })

  combined_results <- do.call(rbind, all_results)

  write.csv(combined_results,
            file = "GO_enrichment_results_GOslim/all_modules_GO_BP.csv",
            row.names = FALSE)

  write_xlsx(
    setNames(
      lapply(names(enrichment_results), function(x) as.data.frame(enrichment_results[[x]])),
      names(enrichment_results)
    ),
    path = "GO_enrichment_results_GOslim/all_modules_GO_BP.xlsx"
  )

  cat("\nAll GO BP results saved to GO_enrichment_results_GOslim\n")
  cat("Analyzed", length(modules), "modules, of which", length(enrichment_results), "modules have significant GO BP results\n")
} else {
  cat("\nNo significant GO BP enrichment found in any module\n")
}

# Export combined GO Slim results; historical BP filenames are preserved.
if (length(goslim_enrichment_results) > 0) {
  all_slim_results <- lapply(names(goslim_enrichment_results), function(module_name) {
    df <- as.data.frame(goslim_enrichment_results[[module_name]])
    df$Module <- module_name
    return(df)
  })

  combined_slim_results <- do.call(rbind, all_slim_results)

  write.csv(combined_slim_results,
            file = "GO_enrichment_results_GOslim/goslim/all_modules_GOSlim_BP.csv",
            row.names = FALSE)

  write_xlsx(
    setNames(
      lapply(names(goslim_enrichment_results), function(x) as.data.frame(goslim_enrichment_results[[x]])),
      names(goslim_enrichment_results)
    ),
    path = "GO_enrichment_results_GOslim/goslim/all_modules_GOSlim_BP.xlsx"
  )

  cat("\nAll GO Slim results saved to GO_enrichment_results_GOslim/goslim\n")

} else {
  cat("\nNo significant GO Slim enrichment found in any module\n")
}

cat("\n=== Final analysis summary ===\n")
cat("Original protein ID count:", length(unique(gene_module$id)), "\n")
cat("Successfully mapped genes:", length(unique(gene_module_converted$gene_symbol)), "\n")
cat("Total modules:", length(modules), "\n")
cat("Modules with GO BP enrichment results:", length(enrichment_results), "\n")
cat("Modules with GO Slim enrichment results:", length(goslim_enrichment_results), "\n\n")

for (module_name in names(enrichment_results)) {
  n_bp   <- nrow(as.data.frame(enrichment_results[[module_name]]))
  n_slim <- if (module_name %in% names(goslim_enrichment_results))
               nrow(as.data.frame(goslim_enrichment_results[[module_name]]))
             else 0
  cat(module_name, ": GO BP =", n_bp, "pathways | GO Slim =", n_slim, "pathways\n")
}

cat("\nAnalysis complete! Results saved to:\n")
cat("  Detailed GO BP results: GO_enrichment_results_GOslim/\n")
cat("  GO Slim results: GO_enrichment_results_GOslim/goslim/\n")
cat("    - Per-module CSV files and plots\n")
cat("    - all_modules_GOSlim_BP.xlsx (combined results)\n")
