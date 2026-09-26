# go functions extracted from the supplied analysis dependencies.
# Statistical definitions and reference marker sets are preserved.

# theme_nm
theme_nm <- function(base_size = 8) {
    theme_classic(base_size = base_size, base_family = "Helvetica") + theme(axis.line = element_line(linewidth = 0.35, 
        colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(colour = "black"), 
        axis.title = element_text(face = "bold"), legend.title = element_text(size = base_size - 0.4), 
        legend.text = element_text(size = base_size - 0.7), legend.key.size = unit(3.5, "mm"), panel.grid.major.x = element_line(linewidth = 0.25, 
            colour = "#E7E7E7"), panel.grid.major.y = element_blank(), plot.title = element_text(face = "bold", 
            size = base_size + 3, hjust = 0), plot.subtitle = element_text(size = base_size, colour = "#4B4B4B", 
            hjust = 0), plot.caption = element_text(size = base_size - 1.4, colour = "#555555", hjust = 0))
}

# save_pub
save_pub <- function(plot, basename, width_mm, height_mm, dpi = 600) {
    w <- width_mm/25.4
    h <- height_mm/25.4
    svglite::svglite(paste0(basename, ".svg"), width = w, height = h)
    print(plot)
    dev.off()
    grDevices::pdf(paste0(basename, ".pdf"), width = w, height = h, family = "Helvetica", useDingbats = FALSE)
    print(plot)
    dev.off()
    ragg::agg_png(paste0(basename, ".png"), width = w, height = h, units = "in", res = 300, background = "white")
    print(plot)
    dev.off()
    ragg::agg_tiff(paste0(basename, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw", 
        background = "white")
    print(plot)
    dev.off()
}

# build_go_bp_db
build_go_bp_db <- function() {
    all_entrez <- AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENTREZID")
    anno <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = all_entrez, columns = c("GOALL", 
        "ONTOLOGYALL"), keytype = "ENTREZID")) %>% as_tibble() %>% transmute(ENTREZID = as.character(ENTREZID), 
        GO = as.character(GOALL), ONTOLOGY = as.character(ONTOLOGYALL)) %>% filter(!is.na(ENTREZID), 
        !is.na(GO), ONTOLOGY == "BP") %>% distinct()
    terms <- AnnotationDbi::Term(GO.db::GOTERM[unique(anno$GO)])
    term_names <- tibble(term = names(terms), name = as.character(terms)) %>% filter(!is.na(name))
    list(TERM2GENE = anno %>% transmute(term = GO, gene = ENTREZID) %>% distinct(), TERM2NAME = term_names %>% 
        distinct(term, .keep_all = TRUE))
}

# map_to_entrez
map_to_entrez <- function(dep) {
    mapped <- suppressMessages(clusterProfiler::bitr(dep$Gene, fromType = "SYMBOL", toType = "ENTREZID", 
        OrgDb = org.Hs.eg.db))
    as_tibble(mapped) %>% transmute(Gene = SYMBOL, ENTREZID = as.character(ENTREZID)) %>% distinct()
}

# run_enrich
run_enrich <- function(sig_symbols, universe_symbols, dep_set, gene_map, go_db) {
    sig <- gene_map %>% filter(Gene %in% sig_symbols) %>% pull(ENTREZID) %>% unique()
    universe <- gene_map %>% filter(Gene %in% universe_symbols) %>% pull(ENTREZID) %>% unique()
    if (length(sig) < 3 || length(universe) < 20) 
        return(tibble())
    res <- tryCatch(clusterProfiler::enricher(sig, universe = universe, TERM2GENE = go_db$TERM2GENE, 
        TERM2NAME = go_db$TERM2NAME, minGSSize = 3, maxGSSize = 500, pAdjustMethod = "BH", pvalueCutoff = 1), 
        error = function(e) NULL)
    if (is.null(res)) 
        return(tibble())
    as_tibble(as.data.frame(res)) %>% mutate(DEP_Set = dep_set, FDR = as.numeric(p.adjust), neglogFDR = -log10(pmax(FDR, 
        9.99999999999999e-301)), GeneRatio_N = as.numeric(str_extract(GeneRatio, "^[0-9]+")), GeneRatio_Denom = as.numeric(str_extract(GeneRatio, 
        "(?<=/)[0-9]+")), BgRatio_N = as.numeric(str_extract(BgRatio, "^[0-9]+")), BgRatio_Denom = as.numeric(str_extract(BgRatio, 
        "(?<=/)[0-9]+")), Fold_Enrichment = (GeneRatio_N/GeneRatio_Denom)/(BgRatio_N/BgRatio_Denom), 
        Overlap_Genes_Symbol = vapply(strsplit(geneID, "/"), function(ids) {
            syms <- gene_map %>% filter(ENTREZID %in% ids) %>% pull(Gene) %>% unique() %>% sort()
            paste(syms, collapse = "; ")
        }, character(1))) %>% arrange(FDR, desc(Count), desc(Fold_Enrichment))
}

# wrap_term
wrap_term <- function(x, width = 34) {
    str_wrap(str_to_sentence(x), width = width)
}

# plot_bar
plot_bar <- function(go_res, out_base, n_top = 8) {
    pdat <- go_res %>% filter(DEP_Set == "All DEP", !is.na(FDR)) %>% arrange(FDR, desc(Count), desc(Fold_Enrichment)) %>% 
        slice_head(n = n_top) %>% mutate(Description_wrapped = fct_reorder(wrap_term(Description, 34), 
        neglogFDR), Count = as.numeric(Count))
    p <- ggplot(pdat, aes(x = neglogFDR, y = Description_wrapped, fill = Count)) + geom_col(width = 0.72, 
        colour = "black", linewidth = 0.18) + scale_fill_gradient(low = "#90AFC5", high = "#B3262E", 
        name = "Overlap") + scale_x_continuous(expand = expansion(mult = c(0.02, 0.06)), breaks = pretty_breaks(5)) + 
        theme_nm(8) + theme(axis.text.y = element_text(size = 7.2), legend.position = "right") + labs(title = "GO biological process enrichment", 
        subtitle = "Anti-amyloid therapy post vs pre-treatment | Olink DEP", x = expression(-log[10] * 
            "(FDR)"), y = NULL)
    save_pub(p, out_base, 128, 86)
    p
}

# treemap_layout
treemap_layout <- function(df, x0 = 0, y0 = 0, x1 = 1, y1 = 1, horizontal = TRUE) {
    if (nrow(df) == 0) 
        return(tibble())
    if (nrow(df) == 1) {
        return(df %>% mutate(xmin = x0, xmax = x1, ymin = y0, ymax = y1))
    }
    df <- df %>% arrange(desc(weight))
    total <- sum(df$weight)
    target <- total/2
    cum <- cumsum(df$weight)
    split_idx <- which.min(abs(cum - target))
    split_idx <- max(1, min(split_idx, nrow(df) - 1))
    a <- df[seq_len(split_idx), , drop = FALSE]
    b <- df[(split_idx + 1):nrow(df), , drop = FALSE]
    frac <- sum(a$weight)/total
    if (horizontal) {
        xm <- x0 + (x1 - x0) * frac
        bind_rows(treemap_layout(a, x0, y0, xm, y1, !horizontal), treemap_layout(b, xm, y0, x1, y1, !horizontal))
    }
    else {
        ym <- y0 + (y1 - y0) * frac
        bind_rows(treemap_layout(a, x0, y0, x1, ym, !horizontal), treemap_layout(b, x0, ym, x1, y1, !horizontal))
    }
}

# plot_treemap
plot_treemap <- function(go_res, out_base, n_top = 12) {
    pdat0 <- go_res %>% filter(DEP_Set == "All DEP", !is.na(FDR)) %>% arrange(FDR, desc(Count), desc(Fold_Enrichment)) %>% 
        slice_head(n = n_top) %>% mutate(weight = pmax(neglogFDR, 0.01), Count = as.numeric(Count))
    pdat <- treemap_layout(pdat0, horizontal = TRUE) %>% mutate(area = (xmax - xmin) * (ymax - ymin), 
        wrap_width = pmax(9, floor((xmax - xmin) * 42)), Term_Label = if_else(area >= 0.055, mapply(function(label, 
            width) str_wrap(label, width = width), Description, wrap_width, USE.NAMES = FALSE), ""), 
        label_size = pmax(2.2, pmin(3.6, 1.4 + 4.4 * sqrt(area))))
    p <- ggplot(pdat) + geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = neglogFDR), 
        colour = "black", linewidth = 0.35) + geom_text(aes(x = xmin + 0.012, y = ymax - 0.012, label = Term_Label, 
        size = label_size), hjust = 0, vjust = 1, lineheight = 0.88, fontface = "bold", colour = "black") + 
        scale_size_identity() + scale_fill_gradient(low = "#D8DEE4", high = "#8DAFC2", name = expression(-log[10]("FDR"))) + 
        coord_equal(expand = FALSE, clip = "off") + theme_void(base_family = "Helvetica") + theme(legend.position = "bottom", 
        legend.title = element_text(size = 8), legend.text = element_text(size = 7), plot.title = element_text(face = "bold", 
            size = 11, hjust = 0), plot.subtitle = element_text(size = 8, colour = "#4B4B4B", hjust = 0), 
        plot.margin = margin(8, 8, 8, 8)) + labs(title = "GO biological process enrichment", subtitle = "Anti-amyloid therapy post vs pre-treatment | Olink DEP")
    save_pub(p, out_base, 150, 115)
    p
}

