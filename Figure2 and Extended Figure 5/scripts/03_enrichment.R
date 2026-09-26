#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(forcats)
  library(ggplot2)
  library(ggrepel)
  library(scales)
  library(patchwork)
  library(fgsea)
  library(hodge2019data)
  library(clusterProfiler)
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(GO.db)
  library(svglite)
  library(ragg)
})

source("config.R")
set.seed(config$seed)
project_root <- config$project_root
input_tsv <- config$enrichment_input
out_root <- file.path(config$output_root, "enrichment")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)


clean_gene_current <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x <- str_replace(x, "_NPQ$", "")
  x <- str_replace_all(x, "Α|α", "A")
  x <- str_replace_all(x, "Β|β", "B")
  x <- sub("\\.[0-9]+$", "", x)
  x[x == "" | is.na(x)] <- NA_character_
  x
}

read_current_dep <- function(path) {
  if (!file.exists(path)) stop("Run the Olink differential analysis first or set config$enrichment_input.")
  x <- read.delim(path, sep = "\t", header = TRUE, check.names = FALSE)
  required <- c("Protein", "Raw_Beta", "Std_Beta", "t_value", "P", "FDR")
  if (!all(required %in% names(x))) stop("Missing differential result columns.")
  x %>%
    mutate(
      Dataset = "Therapy_Olink",
      Row_Label = "Therapy",
      Contrast = "Treatment 0M vs 6M",
      Platform = "Olink",
      Source_File = basename(path),
      Source_Sheet = "all-protein differential analysis TSV",
      Gene = clean_gene_current(Protein),
      Raw_Beta = suppressWarnings(as.numeric(Raw_Beta)),
      Std_Beta = suppressWarnings(as.numeric(Std_Beta)),
      t_value = suppressWarnings(as.numeric(t_value)),
      P = suppressWarnings(as.numeric(P)),
      FDR = suppressWarnings(as.numeric(FDR)),
      Effect = Std_Beta,
      Direction = case_when(
        FDR < 0.05 & Std_Beta > 0 ~ "Up",
        FDR < 0.05 & Std_Beta < 0 ~ "Down",
        TRUE ~ "NS"
      ),
      Rank_Statistic = dplyr::coalesce(t_value, Effect)
    ) %>%
    filter(!is.na(Gene), Gene != "", !is.na(Rank_Statistic), is.finite(Rank_Statistic)) %>%
    arrange(Gene, desc(abs(Rank_Statistic))) %>%
    distinct(Gene, .keep_all = TRUE)
}

dep <- read_current_dep(input_tsv)

summary_dep <- tibble(
  Metric = c("Olink background proteins", "DAP FDR < 0.05", "Up DAP", "Down DAP"),
  Value = c(
    nrow(dep),
    sum(dep$Direction %in% c("Up", "Down")),
    sum(dep$Direction == "Up"),
    sum(dep$Direction == "Down")
  )
)

message("Olink results table: ", nrow(dep), " proteins; ",
        sum(dep$Direction %in% c("Up", "Down")), " DAP; ",
        sum(dep$Direction == "Up"), " up; ", sum(dep$Direction == "Down"), " down.")

###############################################################################
# 1. GO BP ORA, over-representation analysis
###############################################################################

message("Running GO BP ORA...")
source(file.path(project_root, "R/go_helpers.R"))

go_dir <- file.path(out_root, "therapy_dep_go_bp_ora")
dir.create(go_dir, recursive = TRUE, showWarnings = FALSE)

gene_map <- map_to_entrez(dep)
go_db <- build_go_bp_db()
universe <- unique(dep$Gene)
sig_all <- dep %>% filter(Direction %in% c("Up", "Down")) %>% pull(Gene)
sig_up <- dep %>% filter(Direction == "Up") %>% pull(Gene)
sig_down <- dep %>% filter(Direction == "Down") %>% pull(Gene)

go_all <- bind_rows(
  run_enrich(sig_all, universe, "All DEP", gene_map, go_db),
  run_enrich(sig_up, universe, "Up DEP", gene_map, go_db),
  run_enrich(sig_down, universe, "Down DEP", gene_map, go_db)
)

if (!nrow(go_all)) stop("No GO BP results were returned; inspect gene mapping and DAP counts.")
plot_bar(go_all, file.path(go_dir, "Therapy_DEP_GO_BP_ORA_Top8_Barplot_NatureMed"))
plot_treemap(go_all, file.path(go_dir, "Therapy_DEP_GO_BP_ORA_Treemap_NatureMed"))

write.xlsx(
  list(
    Summary = bind_rows(
      summary_dep,
      tibble(Metric = "Mapped background Entrez IDs", Value = n_distinct(gene_map$ENTREZID))
    ),
    DEP_All_Proteins = dep,
    GO_BP_ORA_All = go_all,
    GO_BP_ORA_FDR_0_05 = go_all %>% filter(FDR < 0.05),
    GO_BP_ORA_AllDEP_FDR_0_05 = go_all %>% filter(DEP_Set == "All DEP", FDR < 0.05),
    Barplot_Source_Top8 = go_all %>% filter(DEP_Set == "All DEP") %>% arrange(FDR, desc(Count), desc(Fold_Enrichment)) %>% slice_head(n = 8),
    Treemap_Source_Top12 = go_all %>% filter(DEP_Set == "All DEP") %>% arrange(FDR, desc(Count), desc(Fold_Enrichment)) %>% slice_head(n = 12)
  ),
  file.path(go_dir, "Therapy_DEP_GO_BP_ORA_Results.xlsx"),
  overwrite = TRUE
)

###############################################################################
# 2. Cell/microglia enrichment, reference-based analysis
###############################################################################

message("Running cell and microglia enrichment...")
cache_dir <- file.path(project_root, "references/cache")
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
green_file <- file.path(project_root, "references/41586_2024_7871_MOESM4_ESM.xlsx")
if (!file.exists(green_file)) stop("Missing Green reference workbook; see references/README.md.")
source(file.path(project_root, "R/cell_helpers.R"))

theme_nm <- function(base_size = 7) {
  theme_classic(base_size = base_size, base_family = "Helvetica") +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.3, colour = "black"),
      axis.text = element_text(colour = "black"),
      legend.title = element_text(size = base_size - 0.2),
      legend.text = element_text(size = base_size - 0.4),
      legend.key.size = unit(3.4, "mm"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size),
      panel.grid.major.x = element_line(linewidth = 0.25, colour = "#E7E7E7"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = base_size + 2, hjust = 0),
      plot.subtitle = element_text(size = base_size, colour = "#4B4B4B", hjust = 0),
      plot.caption = element_text(size = base_size - 1, colour = "#555555", hjust = 0)
    )
}

save_pub <- function(plot, basename, width_mm, height_mm, dpi = 600) {
  w <- width_mm / 25.4
  h <- height_mm / 25.4
  svglite::svglite(paste0(basename, ".svg"), width = w, height = h)
  print(plot); dev.off()
  grDevices::pdf(paste0(basename, ".pdf"), width = w, height = h, family = "Helvetica", useDingbats = FALSE)
  print(plot); dev.off()
  ragg::agg_png(paste0(basename, ".png"), width = w, height = h, units = "in", res = 300, background = "white")
  print(plot); dev.off()
  ragg::agg_tiff(paste0(basename, ".tiff"), width = w, height = h, units = "in", res = dpi, compression = "lzw", background = "white")
  print(plot); dev.off()
}

cell_dir <- file.path(out_root, "olink_group_cell_enrichment", "Therapy_Olink")
dir.create(cell_dir, recursive = TRUE, showWarnings = FALSE)
dataset_label <- "Therapy\nOlink"
markers <- build_references()

dep_cell <- dep %>%
  mutate(Dataset = "Therapy_Olink", Row_Label = "Therapy")

cell_ora <- run_cell_ora(dep_cell, markers) %>%
  mutate(Dataset = "Therapy_Olink", Row_Label = "Therapy", Contrast = "Treatment 0M vs 6M", Platform = "Olink", .before = 1)
cell_gsea <- run_cell_gsea(dep_cell, markers) %>%
  mutate(Dataset = "Therapy_Olink", Row_Label = "Therapy", Contrast = "Treatment 0M vs 6M", Platform = "Olink", .before = 1)

write.xlsx(
  list(
    Run_Info = tibble(
      Dataset = "Therapy_Olink",
      Row_Label = "Therapy",
      Contrast = "Treatment 0M vs 6M",
      Platform = "Olink",
      Source_File = basename(input_tsv),
      Output_Label = "Therapy_Olink",
      Source_Note = "Olink baseline-to-month-6 analysis results.",
      Total_Proteins = nrow(dep),
      DAP_FDR_0_05 = sum(dep$Direction %in% c("Up", "Down")),
      Up_DAP = sum(dep$Direction == "Up"),
      Down_DAP = sum(dep$Direction == "Down")
    ),
    DEP_All_Proteins = dep_cell,
    Cell_ORA_All = cell_ora,
    Cell_ORA_Significant = cell_ora %>% filter(FDR < 0.05, Overlap_N > 0),
    Cell_GSEA_All = cell_gsea,
    Cell_GSEA_FDR_0_25 = cell_gsea %>% filter(FDR < 0.25),
    Cell_Reference_Marker_Summary = markers %>%
      group_by(Reference_Group, Level, Cell_Type) %>%
      summarise(Marker_N = n_distinct(Gene), Markers = paste(sort(unique(Gene)), collapse = "; "), .groups = "drop")
  ),
  file.path(cell_dir, "Therapy_Olink_Cell_Enrichment.xlsx"),
  overwrite = TRUE
)

cell_groups <- c("Cell atlas", "HuMi aged microglia", "ROSMAP microglia", "Curated microglia state", "Green Mic states")
plot_ora_lollipop(cell_ora, dataset_label, file.path(cell_dir, "Cell_ORA_Overview_NatureMed"), groups = cell_groups, n_top = 6)
plot_gsea_heatmap(cell_gsea, dataset_label, file.path(cell_dir, "Cell_GSEA_Overview_NatureMed"), groups = cell_groups, n_top = 6)
plot_final_single_cell_panels(cell_ora, dataset_label, cell_dir)

###############################################################################
# 3. Anti-amyloid brain signature comparison, optional exploratory analysis
###############################################################################

message("Running anti-amyloid signature comparison...")
if (config$run_anti_amyloid) {
src_dir <- file.path(project_root, "references/anti_amyloid")
files <- list(
  natmed_fig4 = file.path(src_dir, "natmed_fig4.xlsx"),
  natmed_fig5 = file.path(src_dir, "natmed_fig5.xlsx"),
  natneuro_fig4 = file.path(src_dir, "natneuro_fig4.xlsx"),
  natneuro_fig5 = file.path(src_dir, "natneuro_fig5.xlsx"),
  lecanemab_modules = file.path(src_dir, "lecanemab_modules.xlsx"),
  lecanemab_atm_pam = file.path(src_dir, "lecanemab_atm_pam.xlsx"),
  lecanemab_fcgr = file.path(src_dir, "lecanemab_fcgr.xlsx"),
  immunization_moesm2 = file.path(src_dir, "immunization_moesm2.xlsx"),
  immunization_moesm4 = file.path(src_dir, "immunization_moesm4.xlsx")
)

source(file.path(project_root, "R/anti_amyloid_helpers.R"))

anti_dir <- file.path(out_root, "therapy_anti_amyloid_standalone")
dir.create(anti_dir, recursive = TRUE, showWarnings = FALSE)

dep_anti <- dep %>%
  mutate(
    Dataset = "Therapy_Olink",
    Row_Label = "Therapy",
    Plasma_Beta = Std_Beta,
    Plasma_Direction = Direction
  )

required_reference_files <- unlist(files[names(files) != "natneuro_fig5"])
if (!all(file.exists(required_reference_files))) stop("Missing optional anti-amyloid reference files; see references/README.md.")
sig_sets <- build_signatures()
if (!nrow(sig_sets)) stop("No anti-amyloid signatures could be extracted.")
anti_res <- run_dataset(dep_anti, sig_sets)
comparison <- anti_res$comparison
annotation <- anti_res$annotation
barforest_source <- prepare_plot_df(comparison, "Therapy_Olink")

plot_barforest(
  barforest_source,
  title = "Anti-amyloid antibody brain comparison",
  subtitle = "Therapy | Olink",
  out_base = file.path(anti_dir, "Therapy_DEP_vs_AntiAmyloid_Concordance_BarForest_NatureMed")
)

standalone_dotplot <- function(comparison, out_dir) {
  plot_df <- comparison %>%
    filter(
      Plasma_DEP_Set == "Plasma_Up",
      Overlap_N >= 2,
      !is.na(Fold_Enrichment),
      !str_detect(Signature_Final, "^Lecanemab_module_"),
      !str_detect(Signature_Final, "^l56_iAD_nAD")
    ) %>%
    mutate(
      ORA_FDR = suppressWarnings(as.numeric(ORA_FDR)),
      Score = -log10(pmax(ORA_FDR, 1e-300)),
      Label = clean_label(Signature_Final)
    ) %>%
    arrange(ORA_FDR, desc(Fold_Enrichment), desc(Overlap_N)) %>%
    slice_head(n = 14) %>%
    mutate(
      Label = str_wrap(Label, 34),
      Label = fct_reorder(Label, Fold_Enrichment)
    )

  p <- ggplot(plot_df, aes(x = Fold_Enrichment, y = Label)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey65", linewidth = 0.3) +
    geom_segment(aes(x = 1, xend = Fold_Enrichment, yend = Label), colour = "#B8B8B8", linewidth = 0.35) +
    geom_point(aes(size = Overlap_N, fill = Score), shape = 21, color = "black", stroke = 0.28) +
    scale_fill_gradient(low = "#fff8e6", high = "#B3262E", name = expression(-log[10]("FDR"))) +
    scale_size_continuous(range = c(2.2, 6.5), name = "Overlap") +
    theme_classic(base_size = 8, base_family = "Helvetica") +
    theme(
      axis.text = element_text(color = "black"),
      axis.text.y = element_text(size = 6.6),
      axis.title = element_text(size = 8, face = "bold"),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6.5),
      plot.title = element_text(face = "bold", size = 10, hjust = 0),
      plot.subtitle = element_text(size = 7.5, colour = "#4B4B4B", hjust = 0),
      panel.grid.major.x = element_line(linewidth = .25, colour = "#E7E7E7")
    ) +
    labs(
      x = "Fold enrichment among therapy-up plasma proteins",
      y = NULL,
      title = "Therapy DEP overlap with anti-amyloid brain signatures",
      subtitle = "Olink treatment 0M vs 6M | plasma-up DAP"
    )

  write.xlsx(
    list(
      Dotplot_Source = plot_df,
      Full_AntiAmyloid_Comparison = comparison
    ),
    file.path(out_dir, "Therapy_DEP_vs_AntiAmyloid_Dotplot_SourceData.xlsx"),
    overwrite = TRUE
  )

  save_pub(p, file.path(out_dir, "Therapy_DEP_vs_AntiAmyloid_Brain_Signatures_Dotplot"), 150, 102)
  plot_df
}

dotplot_source <- standalone_dotplot(comparison, anti_dir)

write.xlsx(
  list(
    Summary = summary_dep,
    AntiAmyloid_Comparison = comparison,
    Significant_ORA_FDR_0_05 = comparison %>% filter(ORA_FDR < 0.05, Overlap_N > 0),
    Significant_DEP_Annotation = annotation,
    BarForest_Source = barforest_source,
    Dotplot_Source = dotplot_source,
    Extracted_Signature_Genes = sig_sets,
    Notes = tibble(
      Item = c("Analysis", "DAP set", "Interpretation caution"),
      Description = c(
        "Comparison with published anti-amyloid brain and microglial signatures.",
        "The supplied Olink baseline-to-month-6 results; DAP defined as FDR < 0.05. Cohort selection is determined by the input data.",
        "This tests overlap/concordance with published brain signatures and should be described as supportive or exploratory."
      )
    )
  ),
  file.path(anti_dir, "Therapy_DEP_vs_AntiAmyloid_Brain_Signatures.xlsx"),
  overwrite = TRUE
)

}
writeLines(capture.output(sessionInfo()), file.path(out_root, "sessionInfo.txt"))
message("Enrichment completed.")
