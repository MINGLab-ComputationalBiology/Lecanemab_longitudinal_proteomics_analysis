# cell functions extracted from the supplied analysis dependencies.
# Statistical definitions and reference marker sets are preserved.

# clean_gene
clean_gene <- function(x) {
    x <- toupper(trimws(as.character(x)))
    x <- str_replace(x, "_NPQ$", "")
    x <- str_replace_all(x, "\316\221|\316\261", "A")
    x <- str_replace_all(x, "\316\222|\316\262", "B")
    x[x == "" | is.na(x)] <- NA
    x
}

# theme_nm
theme_nm <- function(base_size = 7) {
    theme_classic(base_size = base_size, base_family = "Arial") + theme(axis.line = element_line(linewidth = 0.35, 
        colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(colour = "black"), 
        legend.title = element_text(size = base_size - 0.2), legend.text = element_text(size = base_size - 
            0.4), legend.key.size = unit(3.4, "mm"), strip.background = element_blank(), strip.text = element_text(face = "bold", 
            size = base_size), panel.grid.major.x = element_line(linewidth = 0.25, colour = "#E7E7E7"), 
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", 
            size = base_size + 2, hjust = 0), plot.subtitle = element_text(size = base_size, colour = "#4B4B4B", 
            hjust = 0), plot.caption = element_text(size = base_size - 1, colour = "#555555", hjust = 0))
}

# save_pub
save_pub <- function(plot, basename, width_mm, height_mm, dpi = 600) {
    w <- width_mm/25.4
    h <- height_mm/25.4
    svglite::svglite(paste0(basename, ".svg"), width = w, height = h)
    print(plot)
    dev.off()
    grDevices::cairo_pdf(paste0(basename, ".pdf"), width = w, height = h, family = "Arial")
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

# download_if_missing
download_if_missing <- function(url, dest) {
    if (!file.exists(dest) || file.info(dest)$size == 0) {
        download.file(url, destfile = dest, mode = "wb", quiet = TRUE)
    }
    dest
}

# make_markers_from_matrix
make_markers_from_matrix <- function(counts, meta, group_col, atlas, level, top_n = 120) {
    mat <- as.matrix(counts)
    rownames(mat) <- clean_gene(rownames(mat))
    groups <- as.character(meta[[group_col]])
    groups[is.na(groups) | groups == ""] <- "Unannotated"
    groups <- factor(groups)
    bind_rows(lapply(levels(groups), function(g) {
        idx <- groups == g
        if (sum(idx) < 5) 
            return(NULL)
        mean_in <- rowMeans(mat[, idx, drop = FALSE], na.rm = TRUE)
        mean_out <- rowMeans(mat[, !idx, drop = FALSE], na.rm = TRUE)
        logFC <- log2((mean_in + 0.1)/(mean_out + 0.1))
        tibble(Reference_Group = "Cell atlas", Reference = atlas, Level = level, Cell_Type = g, Gene = rownames(mat), 
            Score = logFC) %>% filter(!is.na(Gene), Gene != "", !is.na(Score), Score > 0, mean_in > 0) %>% 
            arrange(desc(Score)) %>% slice_head(n = top_n)
    }))
}

# build_references
build_references <- function() {
    message("Building cell and microglia references...")
    allen_class <- make_markers_from_matrix(data_Hodge2019, metadata_Hodge2019, "class", "Allen Human Brain MTG single-nucleus", 
        "Allen broad cell class", 160)
    allen_subclass <- make_markers_from_matrix(data_Hodge2019, metadata_Hodge2019, "subclass", "Allen Human Brain MTG single-nucleus", 
        "Allen cell subclass", 100)
    micro2025_file <- file.path(cache_dir, "SunVictor2025_ROSMAP_microglia_clusterDEGs.txt")
    download_if_missing("https://personal.broadinstitute.org/cboix/sun_victor_et_al_data/ROSMAP.Microglia.6regions.seurat.harmony.selected.clusterDEGs.txt?dl=1", 
        micro2025_file)
    micro_raw <- fread(micro2025_file, showProgress = FALSE)
    if (ncol(micro_raw) == 8) {
        setnames(micro_raw, c("Row_Gene", "p_val", "avg_log2FC", "pct.1", "pct.2", "p_val_adj", "cluster", 
            "gene"))
    }
    rosmap <- micro_raw %>% transmute(Reference_Group = "ROSMAP microglia", Reference = "ROSMAP multi-region microglia atlas", 
        Level = "ROSMAP microglia cluster", Cell_Type = paste0("ROSMAP cluster ", cluster), Gene = clean_gene(gene), 
        Score = suppressWarnings(as.numeric(avg_log2FC)), P = suppressWarnings(as.numeric(p_val_adj))) %>% 
        filter(!is.na(Gene), Gene != "", !is.na(Score), Score > 0) %>% group_by(Reference_Group, Reference, 
        Level, Cell_Type) %>% arrange(P, desc(Score), .by_group = TRUE) %>% distinct(Gene, .keep_all = TRUE) %>% 
        slice_head(n = 80) %>% ungroup()
    olah_file <- file.path(cache_dir, "Olah2018_HuMi_Aged_SuppData1.xlsx")
    download_if_missing("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-018-02926-5/MediaObjects/41467_2018_2926_MOESM3_ESM.xlsx", 
        olah_file)
    olah <- read.xlsx(olah_file, sheet = 1, startRow = 2)
    humi <- olah %>% transmute(Reference_Group = "HuMi aged microglia", Reference = "Olah 2018 aged human microglia-enriched genes", 
        Level = "HuMi_Aged microglia-enriched", Cell_Type = "HuMi_Aged microglia-enriched", Gene = clean_gene(Gene.symbol), 
        Score = suppressWarnings(as.numeric(Fold.Change)), P = suppressWarnings(as.numeric(P.Value))) %>% 
        filter(!is.na(Gene), Gene != "", !is.na(Score), Score > 0) %>% arrange(P, desc(Score)) %>% distinct(Gene, 
        .keep_all = TRUE)
    curated <- tibble::tribble(~Cell_Type, ~Markers, "Homeostatic/surveillant microglia", "P2RY12; CX3CR1; TMEM119; SALL1; GPR34; HEXB; CSF1R; SELPLG; P2RY13; OLFML3", 
        "DAM / disease-associated microglia", "APOE; TREM2; LPL; CST7; GPNMB; AXL; TYROBP; ITGAX; CLEC7A; SPP1; LGALS3; CD9; CTSD; CTSB; CTSS", 
        "Lipid/phagocytic microglia", "GPNMB; LPL; APOE; TREM2; AXL; CD68; MSR1; MERTK; LGMN; CTSB; CTSD; CTSS; CD163; LGALS3", 
        "Interferon-responsive microglia", "IFI44L; MX1; MX2; IFIT1; IFIT2; IFIT3; OAS1; OAS2; OAS3; STAT1; ISG15; IFI44; XAF1; DDX60; HERC5; HERC6; RSAD2; IFI6; EPSTI1; PARP14", 
        "Inflammatory/NF-kappaB microglia", "IL1B; CCL3; CCL4; NFKB1; TNFAIP3; RELB; IRAK2; CD83; NAMPT; NLRP3; CXCL10; TNF", 
        "Stress/heat-shock microglia", "HSPA1A; HSPA1B; HSPB1; HSPD1; DNAJB1; HSP90AA1; HSPH1; HSPA6; HSPA8", 
        "Cycling/proliferating microglia", "MKI67; TOP2A; CENPF; CENPA; CENPE; CENPP; PCNA; MCM2; MCM5; TYMS; EZH2; BRIP1; DIAPH3; ATAD2; HELLS; RFC3; CLSPN", 
        "Complement-associated microglia", "C1QA; C1QB; C1QC; C3; C3AR1; C4A; C4B; VSIG4; CR1; ITGAM") %>% 
        separate_rows(Markers, sep = ";\\s*") %>% transmute(Reference_Group = "Curated microglia state", 
        Reference = "Curated microglia-state marker sets", Level = "Curated microglia state", Cell_Type, 
        Gene = clean_gene(Markers), Score = 1) %>% filter(!is.na(Gene), Gene != "")
    green <- read_excel(green_file, sheet = "DEGs", guess_max = 20000) %>% transmute(Reference_Group = "Green Mic states", 
        Reference = "Green et al. Nature 2024 Mic.1-Mic.16", Level = "Green Mic state", Cell_Type = as.character(state), 
        Gene = clean_gene(gene), Score = suppressWarnings(as.numeric(avg_log2FC)), P = suppressWarnings(as.numeric(p_val_adj)), 
        Cell_Class = cell.type) %>% filter(Cell_Class == "microglia", str_detect(Cell_Type, "^Mic\\.[0-9]+$"), 
        !is.na(Gene), Gene != "", !is.na(Score), Score > 0, P < 0.05) %>% arrange(Cell_Type, P, desc(Score)) %>% 
        distinct(Cell_Type, Gene, .keep_all = TRUE) %>% dplyr::select(-Cell_Class)
    bind_rows(allen_class, allen_subclass, humi, rosmap, curated, green) %>% mutate(Cell_Type = as.character(Cell_Type)) %>% 
        distinct(Reference_Group, Level, Cell_Type, Gene, .keep_all = TRUE)
}

# ora_one
ora_one <- function(sig_genes, geneset, universe) {
    sig <- intersect(unique(sig_genes), universe)
    set <- intersect(unique(geneset), universe)
    overlap <- intersect(sig, set)
    expected <- length(sig) * length(set)/length(universe)
    p <- if (length(sig) > 0 && length(set) > 0) {
        phyper(length(overlap) - 1, length(set), length(universe) - length(set), length(sig), lower.tail = FALSE)
    }
    else NA
    tibble(Sig_Set_Size = length(sig), Set_Size_in_Background = length(set), Overlap_N = length(overlap), 
        Expected_N = expected, Fold_Enrichment = ifelse(expected > 0, length(overlap)/expected, NA), 
        P_value = p, Overlap_Genes = ifelse(length(overlap) > 0, paste(sort(overlap), collapse = "; "), 
            NA))
}

# run_cell_ora
run_cell_ora <- function(dep, markers) {
    universe <- unique(dep$Gene)
    bind_rows(lapply(c("All DEP", "Up", "Down"), function(dir) {
        sig <- if (dir == "All DEP") 
            dep %>% filter(Direction %in% c("Up", "Down")) %>% pull(Gene)
        else dep %>% filter(Direction == dir) %>% pull(Gene)
        bind_rows(lapply(split(markers, interaction(markers$Reference_Group, markers$Cell_Type, drop = TRUE)), 
            function(m) {
                bind_cols(tibble(DEP_Set = dir, Reference_Group = m$Reference_Group[1], Reference = m$Reference[1], 
                  Level = m$Level[1], Cell_Type = m$Cell_Type[1]), ora_one(sig, m$Gene, universe))
            }))
    })) %>% group_by(DEP_Set, Reference_Group) %>% mutate(FDR = p.adjust(P_value, method = "BH")) %>% 
        ungroup() %>% arrange(DEP_Set, Reference_Group, FDR, desc(Fold_Enrichment))
}

# run_cell_gsea
run_cell_gsea <- function(dep, markers) {
    ranks <- dep$Rank_Statistic
    names(ranks) <- dep$Gene
    ranks <- sort(ranks[!is.na(ranks) & is.finite(ranks) & !duplicated(names(ranks))], decreasing = TRUE)
    paths <- split(markers$Gene, paste(markers$Reference_Group, markers$Cell_Type, sep = "||"))
    paths <- lapply(paths, unique)
    paths <- paths[lengths(paths) >= 3]
    if (length(paths) == 0 || length(ranks) < 20) 
        return(tibble())
    fgseaMultilevel(pathways = paths, stats = ranks, minSize = 3, maxSize = 500) %>% as_tibble() %>% 
        separate(pathway, into = c("Reference_Group", "Cell_Type"), sep = "\\|\\|", remove = TRUE) %>% 
        transmute(Reference_Group, Cell_Type, Set_Size = size, NES, P_value = pval, FDR = padj, Leading_Edge = vapply(leadingEdge, 
            function(x) paste(x, collapse = "; "), character(1))) %>% arrange(FDR, desc(abs(NES)))
}

# plot_ora_lollipop
plot_ora_lollipop <- function(df, dataset_label, out_base, groups = NULL, n_top = 10) {
    pdat <- df %>% filter(DEP_Set %in% c("Up", "Down"), Overlap_N > 0, Set_Size_in_Background > 0) %>% 
        {
            if (!is.null(groups)) 
                filter(., Reference_Group %in% groups)
            else .
        } %>% group_by(Reference_Group, DEP_Set) %>% arrange(FDR, desc(Fold_Enrichment), .by_group = TRUE) %>% 
        slice_head(n = n_top) %>% ungroup() %>% mutate(Reference_Group = recode(Reference_Group, `Curated microglia state` = "Curated\nmicroglia", 
        `HuMi aged microglia` = "HuMi_Aged", `ROSMAP microglia` = "ROSMAP\nmicroglia", `Green Mic states` = "Green\nMic states", 
        `Cell atlas` = "Cell atlas"), Item = str_wrap(Cell_Type, 30), Item = fct_reorder(Item, Fold_Enrichment), 
        Significant = FDR < 0.05, DEP_Set = factor(DEP_Set, levels = c("Up", "Down"), labels = c("Upregulated DEP", 
            "Downregulated DEP")))
    if (nrow(pdat) == 0) 
        return(NULL)
    p <- ggplot(pdat, aes(x = Fold_Enrichment, y = Item)) + geom_vline(xintercept = 1, linetype = "dashed", 
        linewidth = 0.3, colour = "#7A7A7A") + geom_segment(aes(x = 1, xend = Fold_Enrichment, yend = Item), 
        colour = "#B8B8B8", linewidth = 0.35) + geom_point(aes(size = pmax(Overlap_N, 1), fill = Significant), 
        shape = 21, colour = "black", stroke = 0.3) + facet_grid(Reference_Group ~ DEP_Set, scales = "free_y", 
        space = "free_y", switch = "y") + scale_fill_manual(values = c(`TRUE` = "#B3262E", `FALSE` = "#D8DEE6"), 
        labels = c("No", "Yes"), name = "FDR < 0.05") + scale_size_continuous(range = c(1.8, 5.5), name = "Overlap") + 
        theme_nm(7) + theme(legend.position = "right", axis.text.y = element_text(size = 6), strip.placement = "outside", 
        strip.text.y.left = element_text(angle = 0, hjust = 1, lineheight = 0.9)) + labs(title = "Cell and microglia enrichment", 
        subtitle = dataset_label, x = "Fold enrichment in DEP", y = NULL)
    save_pub(p, out_base, 183, 130)
    p
}

# plot_gsea_heatmap
plot_gsea_heatmap <- function(df, dataset_label, out_base, groups = NULL, n_top = 8) {
    pdat <- df %>% {
        if (!is.null(groups)) 
            filter(., Reference_Group %in% groups)
        else .
    } %>% group_by(Reference_Group) %>% arrange(FDR, desc(abs(NES)), .by_group = TRUE) %>% slice_head(n = n_top) %>% 
        ungroup() %>% mutate(Reference_Group = recode(Reference_Group, `Curated microglia state` = "Curated\nmicroglia", 
        `HuMi aged microglia` = "HuMi_Aged", `ROSMAP microglia` = "ROSMAP\nmicroglia", `Green Mic states` = "Green\nMic states", 
        `Cell atlas` = "Cell atlas"), Item = str_wrap(Cell_Type, 28), Item = fct_reorder(Item, NES), 
        Significant = FDR < 0.25)
    if (nrow(pdat) == 0) 
        return(NULL)
    p <- ggplot(pdat, aes(x = NES, y = Item)) + geom_vline(xintercept = 0, linewidth = 0.35, colour = "#555555") + 
        geom_segment(aes(x = 0, xend = NES, yend = Item), colour = "#B8B8B8", linewidth = 0.35) + geom_point(aes(size = Set_Size, 
        fill = Significant), shape = 21, colour = "black", stroke = 0.3) + facet_grid(Reference_Group ~ 
        ., scales = "free_y", space = "free_y", switch = "y") + scale_fill_manual(values = c(`TRUE` = "#B3262E", 
        `FALSE` = "#D8DEE6"), labels = c("No", "Yes"), name = "FDR < 0.25") + scale_size_continuous(range = c(1.8, 
        5.5), name = "Set size") + theme_nm(7) + theme(legend.position = "right", axis.text.y = element_text(size = 6), 
        strip.placement = "outside", strip.text.y.left = element_text(angle = 0, hjust = 1, lineheight = 0.9)) + 
        labs(title = "Ranked cell and microglia enrichment", subtitle = dataset_label, x = "Normalized enrichment score", 
            y = NULL)
    save_pub(p, out_base, 165, 130)
    p
}

# plot_single_reference_overview
plot_single_reference_overview <- function(cell_ora, dataset_label, out_base, reference_group, title, 
    label_fun = identity, width_mm = 150, height_mm = 95, fdr_cut = 0.05) {
    pdat <- cell_ora %>% filter(DEP_Set == "Up", Reference_Group == reference_group) %>% mutate(Plot_Label = label_fun(Cell_Type), 
        Plot_Label = factor(Plot_Label, levels = unique(Plot_Label)), neglogFDR = -log10(pmax(FDR, 9.99999999999999e-301)), 
        Significant = FDR < fdr_cut, Text_Label = if_else(Significant, paste0("FDR=", scientific(FDR, 
            digits = 2), "\nOverlap=", Overlap_N), ""))
    if (nrow(pdat) == 0) 
        return(NULL)
    p <- ggplot(pdat, aes(x = Plot_Label, y = neglogFDR)) + geom_hline(yintercept = -log10(fdr_cut), 
        linetype = "dashed", linewidth = 0.35, colour = "#7A7A7A") + geom_segment(aes(xend = Plot_Label, 
        y = 0, yend = neglogFDR), linewidth = 0.42, colour = "#BFBFBF") + geom_point(aes(size = pmax(Overlap_N, 
        1), fill = Significant), shape = 21, colour = "black", stroke = 0.35, alpha = 0.95) + geom_text(aes(label = Text_Label), 
        nudge_y = 0.38, size = 2, lineheight = 0.85, colour = "black") + scale_fill_manual(values = c(`FALSE` = "#D9DEE4", 
        `TRUE` = "#B3262E"), breaks = c("FALSE", "TRUE"), labels = c("No", "Yes"), name = "FDR < 0.05", 
        drop = FALSE) + scale_size_continuous(range = c(2, 6.2), name = "Overlap") + scale_y_continuous(expand = expansion(mult = c(0.02, 
        0.2)), breaks = pretty_breaks(5)) + theme_nm(base_size = 7) + theme(legend.position = "right", 
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6.2), panel.grid.major.x = element_blank()) + 
        labs(title = title, subtitle = paste0(str_replace_all(dataset_label, "\n", " "), " | Upregulated DEP"), 
            x = NULL, y = expression(-log[10]("FDR")))
    save_pub(p, out_base, width_mm, height_mm)
    p
}

# plot_allen_overview
plot_allen_overview <- function(cell_ora, dataset_label, out_base) {
    pdat <- cell_ora %>% filter(DEP_Set == "Up", Reference_Group == "Cell atlas", Level %in% c("Allen broad cell class", 
        "Allen cell subclass")) %>% filter(Cell_Type %in% c("Non-neuronal", "GABAergic", "Glutamatergic", 
        "Astrocyte", "Endothelial", "Microglia", "Oligo", "OPC")) %>% mutate(Cell_Label = case_when(Cell_Type == 
        "Non-neuronal" ~ "Non-neuronal", Cell_Type == "Oligo" ~ "Oligodendrocyte", Cell_Type == "GABAergic" ~ 
        "GABAergic\nneuron", Cell_Type == "Glutamatergic" ~ "Glutamatergic\nneuron", TRUE ~ Cell_Type), 
        Panel = if_else(Level == "Allen broad cell class", "Broad class", "Glial/vascular subclass"), 
        Cell_Label = factor(Cell_Label, levels = c("Non-neuronal", "GABAergic\nneuron", "Glutamatergic\nneuron", 
            "Astrocyte", "Endothelial", "Microglia", "Oligodendrocyte", "OPC")), Panel = factor(Panel, 
            levels = c("Broad class", "Glial/vascular subclass")), neglogFDR = -log10(pmax(FDR, 9.99999999999999e-301)), 
        Significant = FDR < 0.05, Text_Label = if_else(Significant, paste0("FDR=", scientific(FDR, digits = 2), 
            "\nOverlap=", Overlap_N), "")) %>% arrange(Panel, Cell_Label)
    if (nrow(pdat) == 0) 
        return(NULL)
    p <- ggplot(pdat, aes(x = Cell_Label, y = neglogFDR)) + geom_hline(yintercept = -log10(0.05), linetype = "dashed", 
        linewidth = 0.35, colour = "#7A7A7A") + geom_segment(aes(xend = Cell_Label, y = 0, yend = neglogFDR), 
        linewidth = 0.42, colour = "#BFBFBF") + geom_point(aes(size = pmax(Overlap_N, 1), fill = Significant), 
        shape = 21, colour = "black", stroke = 0.35, alpha = 0.95) + geom_text(aes(label = Text_Label), 
        nudge_y = 0.42, size = 2.1, lineheight = 0.85, colour = "black") + facet_grid(. ~ Panel, scales = "free_x", 
        space = "free_x") + scale_fill_manual(values = c(`FALSE` = "#D9DEE4", `TRUE` = "#B3262E"), breaks = c("FALSE", 
        "TRUE"), labels = c("No", "Yes"), name = "FDR < 0.05", drop = FALSE) + scale_size_continuous(range = c(2.2, 
        6.2), name = "Overlap") + scale_y_continuous(expand = expansion(mult = c(0.02, 0.18)), breaks = pretty_breaks(5)) + 
        theme_nm(base_size = 7) + theme(legend.position = "right", axis.text.x = element_text(angle = 45, 
        hjust = 1, vjust = 1, size = 6.4), panel.grid.major.x = element_blank(), strip.text.x = element_text(face = "bold", 
        size = 8), panel.spacing.x = unit(6, "mm")) + labs(title = "Allen MTG cell-class overview", subtitle = paste0(str_replace_all(dataset_label, 
        "\n", " "), " | Upregulated DEP"), x = NULL, y = expression(-log[10]("FDR")))
    save_pub(p, out_base, 150, 95)
    p
}

# plot_final_single_cell_panels
plot_final_single_cell_panels <- function(cell_ora, dataset_label, out_dir) {
    plot_allen_overview(cell_ora, dataset_label, file.path(out_dir, "Allen_MTG_CellClass_Overview_NatureMed"))
    plot_single_reference_overview(cell_ora, dataset_label, file.path(out_dir, "HuMi_Aged_Microglia_Overview_NatureMed"), 
        "HuMi aged microglia", "Aged human microglia HuMi_Aged", label_fun = function(x) str_replace_all(x, 
            "HuMi_Aged microglia-enriched", "HuMi_Aged\nmicroglia-enriched"), width_mm = 92, height_mm = 80)
    plot_single_reference_overview(cell_ora, dataset_label, file.path(out_dir, "ROSMAP_Microglia_Cluster_Overview_NatureMed"), 
        "ROSMAP microglia", "ROSMAP microglia cluster overview", label_fun = function(x) str_replace(x, 
            "ROSMAP cluster ", "Cluster "), width_mm = 140, height_mm = 92)
    plot_single_reference_overview(cell_ora, dataset_label, file.path(out_dir, "Curated_Microglia_State_Overview_NatureMed"), 
        "Curated microglia state", "Curated microglia-state enrichment", label_fun = function(x) str_wrap(x, 
            18), width_mm = 130, height_mm = 95)
    plot_single_reference_overview(cell_ora, dataset_label, file.path(out_dir, "Green_Mic_State_Overview_NatureMed"), 
        "Green Mic states", "Green et al. Mic-state overview", label_fun = identity, width_mm = 140, 
        height_mm = 92)
}

