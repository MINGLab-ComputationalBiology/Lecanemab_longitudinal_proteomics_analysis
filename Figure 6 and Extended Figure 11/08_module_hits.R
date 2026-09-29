#!/usr/bin/env Rscript
# Figure 6G: MEGENA module-level GSEA sunburst.

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
  library(ggraph)
  library(ggforce)
  library(MEGENA)
})


args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))
input_dir <- file.path(script_dir, "data", "figure6G")
gsea_csv <- file.path(input_dir, "gsea_module_results.csv")
module_table_file <- file.path(input_dir, "MEGENA_module_table.txt")
module_members_file <- file.path(input_dir, "MEGENA_module_members.txt")
out_dir <- file.path(script_dir, "figures_final", "Figure6G")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

sig_threshold <- 0.05


FONT_REGULAR <- "Arial"
FONT_BOLD    <- "Arial"

COL_BLUE  <- "#3498DB"
COL_RED   <- "#E74C3C"
COL_WHITE <- "white"

COL_TEXT   <- "#231815"
COL_MODULE <- "#555555"
COL_BORDER <- "#231815"
COL_TRACK  <- "#231815"

PT_BRANCH      <- 18.0
PT_BIOMARKER   <- 21.0
PT_TARGET_MOD  <- 16.0

PT_BORDER <- 1.00
PT_TRACK  <- 4.0

pt_to_mm <- function(x) x / ggplot2::.pt


prepare_module_df_for_sunburst <- function(
    mdf,
    id.col = "module.id",
    parent.col = "module.parent"
) {
  mdf <- as.data.frame(mdf, stringsAsFactors = FALSE)
  if (!all(c(id.col, parent.col) %in% colnames(mdf))) {
    stop("module table missing required columns: ",
         paste(c(id.col, parent.col), collapse = " / "), call. = FALSE)
  }
  mdf[[id.col]] <- as.character(mdf[[id.col]])
  mdf[[parent.col]] <- as.character(mdf[[parent.col]])
  virtual_root <- ".__MEGENA_ROOT__"
  valid_ids <- mdf[[id.col]]
  invalid_parent <- is.na(mdf[[parent.col]]) | mdf[[parent.col]] == "" | mdf[[parent.col]] == "NA"
  orphan_parent <- !invalid_parent & !(mdf[[parent.col]] %in% valid_ids)
  self_parent <- !invalid_parent & mdf[[parent.col]] == mdf[[id.col]]
  fix_idx <- invalid_parent | orphan_parent | self_parent
  if (any(fix_idx, na.rm = TRUE)) {
    mdf[[parent.col]][fix_idx] <- virtual_root
  }
  mdf[mdf[[id.col]] != virtual_root, , drop = FALSE]
}


gsea <- read.csv(gsea_csv, stringsAsFactors = FALSE, check.names = FALSE)
module_table <- read.delim(module_table_file, header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)
module_members <- fread(module_members_file, data.table = FALSE, header = TRUE)
colnames(module_members)[1:2] <- c("Protein", "Module")


required_gsea <- c("Module", "NES", "padj")
if (!all(required_gsea %in% colnames(gsea))) {
  stop("gsea_module_results.csv must contain: ", paste(required_gsea, collapse = ", "), call. = FALSE)
}
required_module_table <- c("module.id", "module.parent")
if (!all(required_module_table %in% colnames(module_table))) {
  stop("MEGENA_module_table.txt must contain: ", paste(required_module_table, collapse = ", "), call. = FALSE)
}


mdf <- prepare_module_df_for_sunburst(module_table, id.col = "module.id", parent.col = "module.parent")


idx <- match(mdf$module.id, gsea$Module)
mdf$NES <- ifelse(!is.na(idx), gsea$NES[idx], NA_real_)
mdf$padj <- ifelse(!is.na(idx), gsea$padj[idx], NA_real_)
mdf$NES_plot <- ifelse(!is.na(mdf$padj) & mdf$padj <= sig_threshold, mdf$NES, 0)


biomarker_map <- data.frame(
  Protein = c("MLN", "CBLIF", "GRN", "TNFSF10", "TCOF1", "THAP12", "FTO", "KLF4"),
  Target_Module = c("M209", "M195", "M192", "M56", "M61", "M61", "M173", "M173"),
  stringsAsFactors = FALSE
)


qc_membership <- biomarker_map %>%
  rowwise() %>%
  mutate(Found_in_target = any(module_members$Protein == Protein & module_members$Module == Target_Module)) %>%
  ungroup()

if (any(!qc_membership$Found_in_target)) {
  bad <- qc_membership %>% filter(!Found_in_target) %>% transmute(x = paste0(Protein, " -> ", Target_Module)) %>% pull(x)
  stop("Biomarker/module mapping mismatch: ", paste(bad, collapse = ", "), call. = FALSE)
}

target_sig_qc <- biomarker_map %>%
  distinct(Target_Module) %>%
  left_join(gsea %>% transmute(Target_Module = Module, NES = NES, padj = padj), by = "Target_Module")

if (any(is.na(target_sig_qc$padj) | target_sig_qc$padj > sig_threshold)) {
  bad <- target_sig_qc %>% filter(is.na(padj) | padj > sig_threshold) %>% pull(Target_Module)
  stop("Target biomarker module is not significant at FDR <= ", sig_threshold, ": ", paste(bad, collapse = ", "), call. = FALSE)
}

write.csv(qc_membership, file.path(out_dir, "Figure6G_biomarker_module_membership_QC.csv"), row.names = FALSE)
write.csv(target_sig_qc, file.path(out_dir, "Figure6G_biomarker_target_module_GSEA_QC.csv"), row.names = FALSE)


plot_map <- biomarker_map %>%
  group_by(Target_Module) %>%
  summarise(Biomarker = paste(Protein, collapse = " / "), .groups = "drop")


fill_scale <- scale_fill_gradient2(
  low = COL_BLUE, mid = COL_WHITE, high = COL_RED,
  midpoint = 0, name = "NES_plot", na.value = COL_WHITE
)


sb_args <- list(
  module.df = mdf, feat.col = "NES_plot", fill.type = "continuous",
  min.angle = 361, log.transform = FALSE, fill.scale = fill_scale,
  id.col = "module.id", parent.col = "module.parent",
  theme.adjust = theme(
    panel.background = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    plot.margin = margin(5, 5, 5, 5)
  )
)

me_fml <- names(formals(MEGENA::draw_sunburst_wt_fill))
if ("border.col" %in% me_fml) sb_args$border.col <- COL_BORDER
if ("border.width" %in% me_fml) sb_args$border.width <- pt_to_mm(PT_BORDER)

cat("Drawing MEGENA sunburst...\n")
sb <- do.call(MEGENA::draw_sunburst_wt_fill, sb_args)

node_df <- sb$data
node_df$name <- as.character(node_df$name)
max_r <- max(node_df$r, na.rm = TRUE)


branch_labels_keep <- c("M2", "M3", "M4")
branch_nodes <- node_df %>% filter(name %in% branch_labels_keep)

sb <- sb +
  geom_text(
    data = branch_nodes,
    aes(x = x, y = y, label = name),
    inherit.aes = FALSE,
    family = FONT_REGULAR, fontface = "plain",
    size = pt_to_mm(PT_BRANCH), colour = COL_TEXT
  )


target_nodes <- node_df %>% filter(name %in% plot_map$Target_Module)
missing_target <- setdiff(plot_map$Target_Module, target_nodes$name)
if (length(missing_target) > 0) {
  stop("Target module missing from plotted hierarchy: ", paste(missing_target, collapse = ", "), call. = FALSE)
}

track_df <- target_nodes %>% mutate(track_r = r + 0.005 * max_r)

sb <- sb +
  ggforce::geom_arc(
    data = track_df,
    aes(x0 = 0, y0 = 0, r = track_r, start = start, end = end),
    inherit.aes = FALSE,
    colour = COL_TRACK,
    linewidth = pt_to_mm(PT_TRACK),
    lineend = "round",
    show.legend = FALSE
  )


manual_label_layout <- data.frame(
  Target_Module = c("M209", "M195", "M192", "M56", "M173", "M61"),
  x_mult = c(-0.40, -1.00, -1.00, 1.00, 0.70, 0.70),
  y_gene_mult = c(1.10, -0.55, -0.72, -0.55, -1.10, -1.22),
  y_module_mult = c(1.055, -0.60, -0.765, -0.60, -1.145, -1.265),
  hjust = c(0.5, 1, 1, 0, 0, 0),
  stringsAsFactors = FALSE
)

label_df <- plot_map %>% left_join(manual_label_layout, by = "Target_Module")
if (any(is.na(label_df$x_mult))) stop("Manual label layout incomplete.", call. = FALSE)

label_df$x_text <- label_df$x_mult * max_r
label_df$y_gene <- label_df$y_gene_mult * max_r
label_df$y_mod  <- label_df$y_module_mult * max_r


sb <- sb +
  geom_text(
    data = label_df,
    aes(x = x_text, y = y_gene, label = Biomarker, hjust = hjust),
    inherit.aes = FALSE,
    family = FONT_BOLD, fontface = "bold",
    size = pt_to_mm(PT_BIOMARKER), colour = COL_TEXT
  ) +
  geom_text(
    data = label_df,
    aes(x = x_text, y = y_mod, label = Target_Module, hjust = hjust),
    inherit.aes = FALSE,
    family = FONT_REGULAR, fontface = "plain",
    size = pt_to_mm(PT_TARGET_MOD), colour = COL_MODULE
  )


plot_lim <- 1.15 * max_r

sb <- sb +
  coord_fixed(xlim = c(-plot_lim, plot_lim), ylim = c(-plot_lim, plot_lim), clip = "off") +
  theme(
    legend.position = c(0.50, 0.50),
    legend.justification = c(0.50, 0.50),
    legend.background = element_rect(fill = scales::alpha("white", 0.96), colour = NA),
    legend.title = element_text(family = FONT_REGULAR, face = "plain", size = 15.0, colour = COL_TEXT, hjust = 0.5),
    legend.text = element_text(family = FONT_REGULAR, face = "plain", size = 13.0, colour = COL_TEXT),
    plot.margin = margin(5, 5, 5, 5)
  )


pdf_out <- file.path(out_dir, "Figure6G_MEGANA_sunburst.pdf")
png_out <- file.path(out_dir, "Figure6G_MEGANA_sunburst.png")

ggsave(pdf_out, sb, width = 10, height = 10, units = "in", device = cairo_pdf, bg = "white")
ggsave(png_out, sb, width = 10, height = 10, units = "in", dpi = 600, bg = "white")

cat("\nFinished.\n")
cat("PDF: ", pdf_out, "\n", sep = "")
cat("PNG: ", png_out, "\n", sep = "")
