# anti_amyloid functions extracted from the supplied analysis dependencies.
# Statistical definitions and reference marker sets are preserved.

# clean_gene
clean_gene <- function(x) {
    x <- toupper(trimws(as.character(x)))
    x <- sub("\\.[0-9]+$", "", x)
    x[x == "" | is.na(x)] <- NA
    x
}

# clean_label
clean_label <- function(x) {
    x <- str_replace_all(x, "^Lecanemab_Figure4a_microglia_DE__Source_Positive$", "Lecanemab-induced amyloid-clearing microglial program (positive)")
    x <- str_replace_all(x, "^Lecanemab_Figure4a_microglia_DE__Source_Negative$", "Lecanemab-induced amyloid-clearing microglial program (negative)")
    x <- str_replace_all(x, "^Lecanemab_Figure4a_microglia_DE$", "Lecanemab-induced amyloid-clearing microglial program")
    x <- str_replace_all(x, "^Lecanemab_induced_amyloid_clearing_microglial_program__Source_Positive$", 
        "Lecanemab-induced amyloid-clearing microglial program (positive)")
    x <- str_replace_all(x, "^Lecanemab_induced_amyloid_clearing_microglial_program__Source_Negative$", 
        "Lecanemab-induced amyloid-clearing microglial program (negative)")
    x <- str_replace_all(x, "^Lecanemab_induced_amyloid_clearing_microglial_program$", "Lecanemab-induced amyloid-clearing microglial program")
    x <- str_replace_all(x, "__Source_Positive$", " (positive)")
    x <- str_replace_all(x, "__Source_Negative$", " (negative)")
    x <- str_replace_all(x, "^amyloid_rna_", "Amyloid RNA ")
    x <- str_replace_all(x, "^amyloid_protein_", "Amyloid protein ")
    x <- str_replace_all(x, "^amyloid_", "Amyloid ")
    x <- str_replace_all(x, "_iAD_nAD$", " iAD vs nAD")
    x <- str_replace_all(x, "_lim_nAD$", " limited vs nAD")
    x <- str_replace_all(x, "_ext_nAD$", " extensive vs nAD")
    x <- str_replace_all(x, "^Mg_", "Microglia ")
    x <- str_replace_all(x, "^Mac_", "Myeloid/macrophage ")
    x <- str_replace_all(x, "_all_regions$", " all regions")
    x <- str_replace_all(x, "_FCX$", " FCX")
    x <- str_replace_all(x, "_TCX$", " TCX")
    x <- str_replace_all(x, "_PCX$", " PCX")
    x <- str_replace_all(x, "_HIPP$", " hippocampus")
    x <- str_replace_all(x, "_", " ")
    x <- str_replace_all(x, "\\blim nAD\\b", "limited vs nAD")
    x <- str_replace_all(x, "\\bext nAD\\b", "extensive vs nAD")
    x <- str_replace_all(x, "\\biAD nAD\\b", "iAD vs nAD")
    str_squish(x)
}

# is_plot_signature
is_plot_signature <- function(x) {
    !str_detect(x, "^Lecanemab_module_") & !str_detect(x, "^l56_iAD_nAD")
}

# theme_nm
theme_nm <- function(base_size = 7) {
    theme_classic(base_size = base_size, base_family = "Helvetica") + theme(axis.line = element_line(linewidth = 0.35, 
        colour = "black"), axis.ticks = element_line(linewidth = 0.3, colour = "black"), axis.text = element_text(colour = "black"), 
        plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0), plot.subtitle = element_text(size = base_size, 
            colour = "#4B4B4B", hjust = 0), legend.title = element_text(size = base_size - 0.6), legend.text = element_text(size = base_size - 
            0.8), legend.key.size = unit(3.2, "mm"), panel.grid.major.x = element_line(linewidth = 0.25, 
            colour = "#E7E7E7"), panel.grid.major.y = element_blank(), plot.margin = margin(4, 6, 4, 
            4))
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

# extract_standard
extract_standard <- function(file, sheet, study, signature_prefix = sheet) {
    if (!file.exists(file)) 
        return(tibble())
    x <- tryCatch(read.xlsx(file, sheet = sheet), error = function(e) NULL)
    if (is.null(x) || nrow(x) == 0) 
        return(tibble())
    nms <- names(x)
    gene_col <- intersect(c("gene", "Gene", "antibody", "X1"), nms)[1]
    if (is.na(gene_col)) 
        return(tibble())
    logfc_col <- intersect(c("avg_log2FC", "log2FoldChange", "logFC", "X4"), nms)[1]
    fdr_col <- intersect(c("BH", "padj", "p_val_adj", "p.adjust", "X3"), nms)[1]
    de_col <- intersect(c("DE", "X5"), nms)[1]
    tibble(Study = study, Source_Sheet = sheet, Signature = signature_prefix, Gene = clean_gene(x[[gene_col]]), 
        Source_logFC = if (!is.na(logfc_col)) 
            suppressWarnings(as.numeric(x[[logfc_col]]))
        else NA, Source_FDR = if (!is.na(fdr_col)) 
            suppressWarnings(as.numeric(x[[fdr_col]]))
        else NA, Source_DE = if (!is.na(de_col)) 
            as.character(x[[de_col]])
        else NA) %>% filter(!is.na(Gene)) %>% mutate(Source_Direction = case_when(str_detect(Source_DE, 
        regex("Up", ignore_case = TRUE)) ~ "Source_Up", str_detect(Source_DE, regex("Down", ignore_case = TRUE)) ~ 
        "Source_Down", is.na(Source_DE) & !is.na(Source_logFC) & Source_logFC > 0 ~ "Source_Positive", 
        is.na(Source_DE) & !is.na(Source_logFC) & Source_logFC < 0 ~ "Source_Negative", TRUE ~ "Source_Set"), 
        Signature_Directional = paste(Signature, Source_Direction, sep = "__")) %>% distinct(Study, Source_Sheet, 
        Signature, Signature_Directional, Gene, .keep_all = TRUE)
}

# extract_mast_block
extract_mast_block <- function(file, sheet, study, signature_prefix = sheet) {
    if (!file.exists(file)) 
        return(tibble())
    x <- tryCatch(read.xlsx(file, sheet = sheet), error = function(e) NULL)
    if (is.null(x) || nrow(x) < 2) 
        return(tibble())
    if (!all(c("MAST", "X2", "X3", "X4", "X5") %in% names(x))) 
        return(tibble())
    y <- x[-1, c("MAST", "X2", "X3", "X4", "X5")]
    names(y) <- c("gene", "p_val", "BH", "avg_log2FC", "DE")
    y %>% transmute(Study = study, Source_Sheet = sheet, Signature = signature_prefix, Gene = clean_gene(gene), 
        Source_logFC = suppressWarnings(as.numeric(avg_log2FC)), Source_FDR = suppressWarnings(as.numeric(BH)), 
        Source_DE = as.character(DE)) %>% filter(!is.na(Gene)) %>% mutate(Source_Direction = case_when(str_detect(Source_DE, 
        regex("Up", ignore_case = TRUE)) ~ "Source_Up", str_detect(Source_DE, regex("Down", ignore_case = TRUE)) ~ 
        "Source_Down", !is.na(Source_logFC) & Source_logFC > 0 ~ "Source_Positive", !is.na(Source_logFC) & 
        Source_logFC < 0 ~ "Source_Negative", TRUE ~ "Source_Set"), Signature_Directional = paste(Signature, 
        Source_Direction, sep = "__")) %>% distinct(Study, Source_Sheet, Signature, Signature_Directional, 
        Gene, .keep_all = TRUE)
}

# module_signatures
module_signatures <- function(file) {
    if (!file.exists(file)) 
        return(tibble())
    x <- read.xlsx(file, sheet = 1)
    bind_rows(lapply(names(x), function(mod) {
        tibble(Study = "Lecanemab microglial program, Nat Neurosci 2025", Source_Sheet = "Supplementary Table 1 WGCNA modules", 
            Signature = paste0("Lecanemab_module_", mod), Gene = clean_gene(x[[mod]]), Source_logFC = NA, 
            Source_FDR = NA, Source_DE = "Module")
    })) %>% filter(!is.na(Gene)) %>% mutate(Source_Direction = "Source_Set", Signature_Directional = paste(Signature, 
        Source_Direction, sep = "__")) %>% distinct(Study, Source_Sheet, Signature, Signature_Directional, 
        Gene, .keep_all = TRUE)
}

# atm_pam_signatures
atm_pam_signatures <- function(file) {
    if (!file.exists(file)) 
        return(tibble())
    x <- read.xlsx(file)
    if (!all(c("Set", "Overlap") %in% names(x))) 
        return(tibble())
    x %>% dplyr::select(Set, Overlap) %>% separate_rows(Overlap, sep = ",\\s*") %>% transmute(Study = "Lecanemab microglial program, Nat Neurosci 2025", 
        Source_Sheet = "Supplementary Table 3 ATM/PAM overlap", Signature = paste0("Lecanemab_", Set), 
        Gene = clean_gene(Overlap), Source_logFC = NA, Source_FDR = NA, Source_DE = "Curated overlap") %>% 
        filter(!is.na(Gene)) %>% mutate(Source_Direction = "Source_Set", Signature_Directional = paste(Signature, 
        Source_Direction, sep = "__")) %>% distinct(Study, Source_Sheet, Signature, Signature_Directional, 
        Gene, .keep_all = TRUE)
}

# build_signatures
build_signatures <- function() {
    sig <- bind_rows(bind_rows(lapply(c("amyloid_rna_FCX", "amyloid_rna_TCX", "amyloid_rna_PCX", "amyloid_rna_HIPP", 
        "amyloid_rna_all_regions", "amyloid_protein_FCX", "amyloid_protein_TCX", "amyloid_protein_PCX", 
        "amyloid_protein_HIPP"), function(s) extract_standard(files$natmed_fig4, s, "Anti-amyloid immunization brain data, Nat Med 2025", 
        s))), bind_rows(lapply(c("A\316\262-6_markers", "Mg_all_regions", "Mac_all_regions", "Mg_FCX", 
        "Mg_TCX", "Mg_PCX", "Mg_HIPP"), function(s) extract_standard(files$natmed_fig5, s, "Anti-amyloid immunization brain data, Nat Med 2025", 
        s))), bind_rows(lapply(c("A\316\262-6_iAD_nAD", "A\316\262-6_LCMB_nAD", "Mg_2_lim_nAD", "Mg_4_lim_nAD", 
        "Mg_2_LCMB_nAD", "Mg_4_LCMB_nAD", "HD_myeloid_LCMB_nAD"), function(s) extract_mast_block(files$natmed_fig5, 
        s, "Anti-amyloid immunization brain data, Nat Med 2025", s))), bind_rows(lapply(c("l1_iAD_nAD", 
        "l2_iAD_nAD", "l3_iAD_nAD", "l4_iAD_nAD", "l56_iAD_nAD", "white_iAD_nAD", "amyloid_iAD_nAD", 
        "amyloid_lim_nAD", "amyloid_ext_nAD"), function(s) extract_standard(files$immunization_moesm2, 
        s, "Anti-amyloid immunization brain data, Nat Med 2025", s))), bind_rows(lapply(c("Mg_all_regions", 
        "Mac_all_regions", "Mg_FCX", "Mg_TCX", "Mg_PCX", "Mg_HIPP"), function(s) extract_standard(files$immunization_moesm4, 
        s, "Anti-amyloid immunization brain data, Nat Med 2025", s))), extract_standard(files$natneuro_fig4, 
        "Figure 4a", "Lecanemab-induced amyloid-clearing microglial program, Nat Neurosci 2025", "Lecanemab_induced_amyloid_clearing_microglial_program"), 
        extract_standard(files$lecanemab_fcgr, "Table 4", "Lecanemab microglial program, Nat Neurosci 2025", 
            "Lecanemab_Fc_receptor_related_DE"), module_signatures(files$lecanemab_modules), atm_pam_signatures(files$lecanemab_atm_pam)) %>% 
        mutate(Directional_Set = case_when(Source_Direction %in% c("Source_Up", "Source_Positive") ~ 
            "Source_Positive", Source_Direction %in% c("Source_Down", "Source_Negative") ~ "Source_Negative", 
            TRUE ~ "Source_Set"))
    sig %>% filter(Directional_Set == "Source_Set" | (!is.na(Source_FDR) & Source_FDR < 0.05 & !is.na(Source_logFC))) %>% 
        mutate(Signature_Final = ifelse(Directional_Set == "Source_Set", Signature, paste(Signature, 
            Directional_Set, sep = "__"))) %>% distinct(Study, Source_Sheet, Signature, Signature_Final, 
        Directional_Set, Gene, .keep_all = TRUE)
}

# ora_one
ora_one <- function(marker_genes, plasma_genes, background) {
    genes <- intersect(unique(marker_genes), background)
    plasma <- intersect(unique(plasma_genes), background)
    a <- length(intersect(plasma, genes))
    expected <- length(plasma) * length(genes)/length(background)
    tibble(Set_Size_in_Background = length(genes), Plasma_Set_Size = length(plasma), Overlap_N = a, Expected_N = expected, 
        Fold_Enrichment = ifelse(expected > 0, a/expected, NA), ORA_P = ifelse(length(plasma) > 0 && 
            length(genes) > 0, phyper(a - 1, length(genes), length(background) - length(genes), length(plasma), 
            lower.tail = FALSE), NA), Overlap_Genes = paste(sort(intersect(plasma, genes)), collapse = "; "))
}

# rank_one
rank_one <- function(marker_genes, dep, background) {
    genes <- intersect(unique(marker_genes), background)
    in_set <- dep$Gene %in% genes
    if (sum(in_set) < 3 || sum(!in_set) < 3) {
        return(tibble(Matched_N = sum(in_set), Median_t_in_set = NA, Median_t_background = NA, Wilcox_P = NA, 
            Rank_Direction = NA))
    }
    wt <- wilcox.test(dep$t_value[in_set], dep$t_value[!in_set], exact = FALSE)
    med_in <- median(dep$t_value[in_set], na.rm = TRUE)
    med_bg <- median(dep$t_value[!in_set], na.rm = TRUE)
    tibble(Matched_N = sum(in_set), Median_t_in_set = med_in, Median_t_background = med_bg, Wilcox_P = wt$p.value, 
        Rank_Direction = ifelse(med_in >= med_bg, "Positive_shift", "Negative_shift"))
}

# cor_one
cor_one <- function(sig_df, dep) {
    joined <- sig_df %>% filter(!is.na(Source_logFC)) %>% dplyr::select(Gene, Source_logFC) %>% distinct() %>% 
        inner_join(dep %>% dplyr::select(Gene, Plasma_Beta, t_value, Plasma_Direction), by = "Gene")
    if (nrow(joined) < 5) {
        return(tibble(Correlation_N = nrow(joined), Spearman_SourceLogFC_vs_PlasmaBeta = NA, Spearman_P = NA, 
            Directionally_Concordant_N = NA_integer_, Directionally_Concordant_Fraction = NA))
    }
    ct <- suppressWarnings(cor.test(joined$Source_logFC, joined$Plasma_Beta, method = "spearman", exact = FALSE))
    concordant <- sum(sign(joined$Source_logFC) == sign(joined$Plasma_Beta), na.rm = TRUE)
    tibble(Correlation_N = nrow(joined), Spearman_SourceLogFC_vs_PlasmaBeta = unname(ct$estimate), Spearman_P = ct$p.value, 
        Directionally_Concordant_N = concordant, Directionally_Concordant_Fraction = concordant/nrow(joined))
}

# run_dataset
run_dataset <- function(dep, sig_sets) {
    background <- sort(unique(dep$Gene))
    up_genes <- dep %>% filter(Plasma_Direction == "Up") %>% pull(Gene)
    down_genes <- dep %>% filter(Plasma_Direction == "Down") %>% pull(Gene)
    split_sets <- sig_sets %>% group_by(Study, Source_Sheet, Signature_Final, Directional_Set) %>% group_split()
    comparison <- bind_rows(lapply(split_sets, function(sdf) {
        meta <- sdf[1, c("Study", "Source_Sheet", "Signature_Final", "Directional_Set")]
        bind_cols(meta, bind_rows(ora_one(sdf$Gene, up_genes, background) %>% mutate(Plasma_DEP_Set = "Plasma_Up"), 
            ora_one(sdf$Gene, down_genes, background) %>% mutate(Plasma_DEP_Set = "Plasma_Down")), rank_one(sdf$Gene, 
            dep, background)[rep(1, 2), , drop = FALSE], cor_one(sdf, dep)[rep(1, 2), , drop = FALSE])
    })) %>% mutate(Dataset = dep$Dataset[1], Row_Label = dep$Row_Label[1], .before = 1) %>% group_by(Dataset, 
        Plasma_DEP_Set) %>% mutate(ORA_FDR = p.adjust(ORA_P, method = "BH")) %>% ungroup() %>% group_by(Dataset) %>% 
        mutate(Spearman_FDR = p.adjust(Spearman_P, method = "BH")) %>% ungroup() %>% arrange(Dataset, 
        Plasma_DEP_Set, ORA_FDR, desc(Fold_Enrichment))
    annotation <- dep %>% filter(Plasma_Direction != "NS") %>% dplyr::select(Dataset, Row_Label, Gene, 
        Protein, Plasma_Beta, t_value, P, FDR, Plasma_Direction) %>% left_join(sig_sets %>% filter(Gene %in% 
        background) %>% group_by(Gene) %>% summarise(Matched_AntiAmyloid_Signatures = paste(sort(unique(paste(Study, 
        Signature_Final, sep = ": "))), collapse = " | "), .groups = "drop"), by = "Gene") %>% arrange(Plasma_Direction, 
        FDR)
    list(comparison = comparison, annotation = annotation)
}

# prepare_plot_df
prepare_plot_df <- function(comparison, dataset, max_n = 14) {
    base <- comparison %>% filter(Dataset == dataset, Overlap_N > 0, !is.na(Fold_Enrichment), is_plot_signature(Signature_Final)) %>% 
        mutate(Study_short = case_when(str_detect(Study, "Nat Med") ~ "Immunization brain signatures", 
            str_detect(Study, "Nat Neurosci") ~ "Lecanemab brain signatures", TRUE ~ Study), Plasma_Direction = ifelse(Plasma_DEP_Set == 
            "Plasma_Up", "Plasma up", "Plasma down"), signed_logFDR = ifelse(Plasma_DEP_Set == "Plasma_Up", 
            1, -1) * -log10(pmax(ORA_FDR, 9.99999999999999e-301)), label = clean_label(Signature_Final), 
            Directionality = case_when(is.na(Directionally_Concordant_Fraction) ~ "Not available", Directionally_Concordant_Fraction >= 
                0.55 ~ "Concordant", Directionally_Concordant_Fraction <= 0.45 ~ "Discordant", TRUE ~ 
                "Mixed"))
    selected <- base %>% filter(ORA_FDR < 0.05, Overlap_N >= 2) %>% arrange(ORA_FDR, desc(Overlap_N), 
        desc(Fold_Enrichment)) %>% slice_head(n = max_n)
    if (nrow(selected) < 4) {
        selected <- base %>% arrange(ORA_FDR, desc(Overlap_N), desc(Fold_Enrichment)) %>% slice_head(n = max_n)
    }
    selected %>% mutate(label = str_wrap(label, width = 34), label = fct_reorder(label, abs(signed_logFDR), 
        .desc = FALSE), Concordance_pct = 100 * Directionally_Concordant_Fraction, rho_label = ifelse(is.na(Spearman_SourceLogFC_vs_PlasmaBeta), 
        "", sprintf("rho %.2f", Spearman_SourceLogFC_vs_PlasmaBeta)))
}

# plot_barforest
plot_barforest <- function(plot_df, title, subtitle, out_base) {
    if (nrow(plot_df) == 0) 
        return(invisible(NULL))
    pal_dir <- c(`Plasma up` = "#B3262E", `Plasma down` = "#28659B")
    pal_conc <- c(Concordant = "#B3262E", Mixed = "#9099A1", Discordant = "#28659B", `Not available` = "#D2D7DD")
    p1 <- ggplot(plot_df, aes(y = label, x = signed_logFDR, fill = Plasma_Direction)) + geom_vline(xintercept = 0, 
        linewidth = 0.35, colour = "#4D4D4D") + geom_vline(xintercept = c(-log10(0.05), log10(0.05)), 
        linetype = "dashed", linewidth = 0.25, colour = "#9A9A9A") + geom_col(width = 0.68, colour = "black", 
        linewidth = 0.18) + scale_fill_manual(values = pal_dir, name = NULL) + scale_x_continuous(labels = function(x) abs(x), 
        breaks = pretty_breaks(5), expand = expansion(mult = c(0.08, 0.08))) + theme_nm(7) + theme(axis.text.y = element_text(size = 6.2), 
        legend.position = "top") + labs(x = expression(-log[10] * "(FDR)"), y = NULL)
    p2 <- ggplot(plot_df, aes(y = label, x = Concordance_pct, colour = Directionality)) + geom_vline(xintercept = 50, 
        linetype = "dashed", linewidth = 0.3, colour = "#777777") + geom_segment(aes(x = 50, xend = Concordance_pct, 
        yend = label), linewidth = 0.45, colour = "#B7B7B7", na.rm = TRUE) + geom_point(aes(size = Overlap_N), 
        na.rm = TRUE) + geom_text(aes(label = rho_label), x = 84, hjust = 0, size = 2.1, colour = "#333333") + 
        scale_colour_manual(values = pal_conc, name = NULL, drop = FALSE) + scale_size_continuous(range = c(1.8, 
        5), name = "Overlap") + scale_x_continuous(limits = c(35, 100), breaks = c(40, 50, 60, 70, 80), 
        expand = expansion(mult = c(0.02, 0.18))) + theme_nm(7) + theme(axis.text.y = element_blank(), 
        axis.ticks.y = element_blank(), axis.line.y = element_blank(), legend.position = "top") + labs(x = "Directional concordance (%)", 
        y = NULL)
    fig <- (p1 + p2 + plot_layout(widths = c(1.28, 1), guides = "collect")) + plot_annotation(title = title, 
        subtitle = subtitle, caption = "Signed enrichment: right = plasma-up DEP; left = plasma-down DEP. This is a signature-level comparison, not direct proof of central microglial causality.", 
        theme = theme(plot.title = element_text(family = "Helvetica", face = "bold", size = 11, hjust = 0), 
            plot.subtitle = element_text(family = "Helvetica", size = 7.5, colour = "#4B4B4B", hjust = 0), 
            plot.caption = element_text(family = "Helvetica", size = 5.8, colour = "#555555", hjust = 0))) & 
        theme(legend.position = "top")
    save_pub(fig, out_base, 183, 116)
    invisible(fig)
}

