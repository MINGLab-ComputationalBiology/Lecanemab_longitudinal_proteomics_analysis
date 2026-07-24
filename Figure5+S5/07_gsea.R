#!/usr/bin/env Rscript
## V4 GSEA (fgsea) on MSigDB: Hallmark, Reactome, WikiPathways, Immunologic, Cell-Type
suppressPackageStartupMessages({
  library(msigdbr); library(fgsea); library(ggplot2)
  library(data.table); library(dplyr); library(stringr)
})


set.seed(42)
args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))
V4 <- file.path(script_dir, "..", "output")
cat(sprintf("V4: %s\n", V4))
out_dir <- file.path(V4, "figures_final", "enrichment", "gsea")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

models <- c("baselineCL", "deltaCL", "baselineMMSE", "deltaMMSE")

collections <- list(
  Hallmark          = list(col = "H",   name = "Hallmark"),
  Reactome          = list(col = "C2",  sub = "CP:REACTOME",       name = "Reactome"),
  WikiPathways      = list(col = "C2",  sub = "CP:WIKIPATHWAYS",   name = "WikiPathways"),
  Immunologic       = list(col = "C7",  name = "Immunologic Signatures"),
  CellType          = list(col = "C8",  name = "Cell-Type Signatures")
)

gs_all <- list()
for (cn in names(collections)) {
  ci <- collections[[cn]]
  args <- list(species = "Homo sapiens", collection = ci$col)
  if (!is.null(ci$sub)) args$subcollection <- ci$sub
  gs_all[[cn]] <- do.call(msigdbr, args)
  cat(sprintf("  %s: %d gene sets\n", ci$name, length(unique(gs_all[[cn]]$gs_name))))
}

for (model_name in models) {
  cat(sprintf("\n=== %s ===\n", model_name))
  ranking <- read.csv(file.path(V4, model_name, "final_protein_ranking.csv"), stringsAsFactors = FALSE)
  rnk_vec <- setNames(ranking$screening_score, ranking$protein)
  rnk_vec <- rnk_vec[is.finite(rnk_vec)]
  rnk_vec <- sort(rnk_vec, decreasing = TRUE)
  
  mdir <- file.path(out_dir, model_name)
  dir.create(mdir, showWarnings = FALSE, recursive = TRUE)
  
  for (cn in names(collections)) {
    gs <- gs_all[[cn]]
    gs_list <- split(gs$gene_symbol, gs$gs_name)
    gs_list <- gs_list[sapply(gs_list, function(g) sum(g %in% names(rnk_vec))) >= 5]
    if (length(gs_list) == 0) { cat(sprintf("  %s: 0 valid sets\n", cn)); next }
    
    fgsea_res <- suppressMessages(suppressWarnings(
      fgsea(pathways = gs_list, stats = rnk_vec, minSize = 5, maxSize = 500,
            nPermSimple = 10000, eps = 0)
    ))
    
    n_sig <- sum(fgsea_res$padj < 0.05, na.rm = TRUE)
    n_up  <- sum(fgsea_res$padj < 0.05 & fgsea_res$NES > 0, na.rm = TRUE)
    n_dn  <- sum(fgsea_res$padj < 0.05 & fgsea_res$NES < 0, na.rm = TRUE)
    cat(sprintf("  %s: %d tested, %d sig (↑%d ↓%d)\n",
                collections[[cn]]$name, nrow(fgsea_res), n_sig, n_up, n_dn))
    
    fwrite(fgsea_res, file.path(mdir, paste0(cn, "_fgsea_full.csv")))
    
    sig <- fgsea_res[padj < 0.05, ]
    if (nrow(sig) >= 2) {
      fwrite(sig, file.path(mdir, paste0(cn, "_fgsea_sig.csv")))
      
      df <- sig[order(padj)][1:min(5, nrow(sig))]
      df$pathway_clean <- gsub("^(HALLMARK_|REACTOME_|WP_|GSE[0-9]+_|DESCARTES_|TRAVAGLINI_|GAUCHER_|ZAK_|COULOUARN_|GUNDERSEN_|PBMC_)", "", df$pathway)
      df$pathway_clean <- gsub("_", " ", df$pathway_clean)
      df$pathway_clean <- str_to_title(str_wrap(df$pathway_clean, width = 50))
      df$pathway_clean <- factor(df$pathway_clean, levels = rev(unique(df$pathway_clean)))
      
      p <- ggplot(df, aes(NES, pathway_clean, size = size, color = -log10(padj))) +
        geom_point(stroke = 0.3) +
        scale_color_gradientn(colors = c("#2C7BB6", "#D7191C"),
                              name = expression(-log[10](p[adj]))) +
        scale_size_continuous(range = c(3, 8), name = "Gene\nCount") +
        labs(x = "Normalized Enrichment Score", y = NULL) +
        theme_classic(base_size = 11) +
        theme(axis.line = element_line(color = "black", linewidth = 0.4),
              axis.ticks = element_line(color = "black", linewidth = 0.4),
              axis.text = element_text(color = "black", size = 10),
              axis.title.x = element_text(color = "black", size = 11),
              legend.text = element_text(color = "black", size = 8),
              legend.title = element_text(color = "black", size = 8),
              legend.key.size = unit(0.35, "cm"),
              legend.key.width = unit(0.35, "cm"),
              legend.margin = margin(0, 0, 0, 0),
              plot.margin = margin(6, 4, 6, 4)) +
        guides(color = guide_colorbar(barwidth = 0.4, barheight = 2.5),
               size  = guide_legend(order = 2))
      
      ggsave(file.path(mdir, paste0(cn, "_gsea_dotplot.pdf")), p,
             width = 7, height = max(3, nrow(df) * 0.45), device = "pdf")
      ggsave(file.path(mdir, paste0(cn, "_gsea_dotplot.png")), p,
             width = 7, height = max(3, nrow(df) * 0.45), dpi = 300)
    }
  }
}

cat("\nDone:", out_dir, "\n")
