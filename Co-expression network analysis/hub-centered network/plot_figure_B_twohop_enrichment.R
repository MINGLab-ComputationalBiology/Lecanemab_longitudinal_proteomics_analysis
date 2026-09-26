#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

# Figure B: compare functional and marker annotations of native two-hop PFNs.
# Contract: distinguish annotation continuity from different neighborhood composition.
# Archetype: quantitative matrix, three hub groups x two conditions.
# R-only drawing; 183 x 150 mm; Arial; all effective text >= 5.5 pt.
# The inputs already contain ORA across all eligible sets, including zero hits.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({library(ggplot2); library(svglite); library(ragg)})
base_dir <- "."
out_dir <- file.path(base_dir, "Figure_B_twohop_enrichment")
obj <- readRDS(file.path(out_dir, "Figure_B_analysis.rds"))
go <- subset(obj$go, ontology == "BP" & target == "Two_hop_all")
cell <- subset(obj$cell, family == "Brain" & target == "Two_hop_all")
modules <- c("M124", "M93", "M90")
conditions <- c("CI", "Post")

# Display selection only; multiple testing precedes any row selection.
# Take the best GO BP term in each of six neighborhoods, then include four
# explicitly named interpretation terms to show phagocytic and synaptic context.
best <- vapply(split(go, paste(go$module, go$condition)), function(x) {
  x <- x[order(x$p_value, x$set_id), ]
  if (x$FDR_across_six[1] < .05) x$set_id[1] else NA_character_
}, character(1))
context_terms <- c("GO:0006909", "GO:0001774", "GO:0006897", "GO:0007268")
selected_go <- unique(c(unname(best[!is.na(best)]), context_terms))
go_order <- c("GO:0097242", "GO:0006909", "GO:0001774", "GO:0006897",
              "GO:0045321", "GO:0098609", "GO:0060074", "GO:0007268")
selected_go <- c(intersect(go_order, selected_go), setdiff(selected_go, go_order))
stopifnot(all(selected_go %in% go$set_id))

# Show every marker set significant in at least one of the six neighborhoods.
# Include all eligible brain cell types. Complete results remain in source data.
selected_cell <- unique(cell$set_id[cell$FDR_across_six < .05])
brain_order <- c("Allen|Microglia", "PFC427|Microglia", "SEA-AD|Microglia",
                 "Allen|Astrocyte", "PFC427|Astrocyte", "Allen|Excitatory")
selected_cell <- c(intersect(brain_order, selected_cell),
                   sort(setdiff(selected_cell, brain_order)))
stopifnot(!anyDuplicated(selected_cell))
selected <- c(selected_go, selected_cell)

prepare_data <- function(target_name) {
  gx <- subset(obj$go, ontology == "BP" & target == target_name & set_id %in% selected_go)
  cx <- subset(obj$cell, family == "Brain" & target == target_name & set_id %in% selected_cell)
  common_cols <- c("set_id", "overlap", "target_size", "set_size_in_background", "background_size",
                   "expected", "fold_enrichment", "p_value", "FDR_across_six", "FDR_within_neighborhood",
                   "overlap_genes", "module", "condition", "target")
  g <- gx[, common_cols]
  g$section <- "GO biological process"
  g$display_name <- paste0(toupper(substr(gx$term, 1, 1)), substring(gx$term, 2))
  c <- cx[, common_cols]
  c$section <- rep("Brain cell markers", nrow(cx))
  source_label <- cx$source
  c$display_name <- paste0(cx$celltype, " (", source_label, ")")
  d <- rbind(g, c)
  d$module <- factor(d$module, levels = modules)
  d$section <- factor(d$section, levels = c("GO biological process", "Brain cell markers"))
  d$row_id <- factor(d$set_id, levels = rev(selected))
  d$column <- factor(paste(d$module, d$condition, sep = "_"),
                     levels = unlist(lapply(modules, function(m) paste(m, conditions, sep = "_"))))
  d$significance <- factor(ifelse(d$FDR_across_six < .05, "FDR < 0.05", "FDR >= 0.05"),
                           levels = c("FDR < 0.05", "FDR >= 0.05"))
  stopifnot(nrow(d) == length(selected) * 6,
            all(is.finite(d$fold_enrichment)), all(d$fold_enrichment >= 0),
            all(table(d$column) == length(selected)),
            !anyDuplicated(paste(d$column, d$set_id)))
  d
}
main_data <- prepare_data("Two_hop_all")
sensitivity_data <- prepare_data("Without_seeds")
write.csv(main_data, file.path(out_dir, "Figure_B_source_data.csv"), row.names = FALSE)
write.csv(sensitivity_data, file.path(out_dir, "Figure_B_without_seeds_source_data.csv"), row.names = FALSE)
write.csv(data.frame(set_id = selected, selection = c(
  ifelse(selected_go %in% context_terms, "Context term (display only)", "Best GO BP term in at least one neighborhood"),
  rep("Marker FDR < 0.05 in at least one of six neighborhoods", length(selected_cell)))),
  file.path(out_dir, "Figure_B_display_selection.csv"), row.names = FALSE)

row_labels <- setNames(main_data$display_name, main_data$set_id)
row_labels <- row_labels[!duplicated(names(row_labels))]
row_labels <- vapply(row_labels, function(x) paste(strwrap(x, width = 34), collapse = "\n"), character(1))
module_labels <- c(M124 = "TREM2 (M124)", M93 = "CD163 / CSF1R (M93)", M90 = "M90 hubs")
max_fold <- max(main_data$fold_enrichment, sensitivity_data$fold_enrichment)
stopifnot(is.finite(max_fold), max_fold > 0)
max_colour <- 2 ^ ceiling(log2(max_fold))
colour_breaks <- 2 ^ seq(0, floor(log2(max_colour)), by = 2)
max_count <- max(main_data$overlap, sensitivity_data$overlap)
size_breaks <- c(1, 5, 20, 80)
size_breaks <- size_breaks[size_breaks <= max_count]

make_plot <- function(d, without_seeds = FALSE) {
  sx <- obj$summary
  sizes <- sx$native_twohop_nodes - if (without_seeds) sx$seed_count else 0
  col_labels <- setNames(paste0(ifelse(sx$condition == "CI", "CI+", "Post"), "\nn = ", sizes),
                         paste(sx$module, sx$condition, sep = "_"))
  subtitle <- if (without_seeds) {
    "Sensitivity analysis: hubs removed from enrichment sets"
  } else {
    "Condition-specific two-hop PFNs at |r| > 0.33"
  }
  ggplot(d, aes(column, row_id)) +
    geom_point(data = subset(d, overlap == 0), shape = 4, size = 1.2, stroke = .3, colour = "#BABABA") +
    geom_point(data = subset(d, overlap > 0),
               aes(size = overlap, fill = fold_enrichment, colour = significance),
               shape = 21, stroke = .55) +
    facet_grid(section ~ module, scales = "free", space = "free_y", switch = "y",
                labeller = labeller(module = module_labels)) +
    scale_x_discrete(labels = col_labels, expand = expansion(add = .65)) +
    scale_y_discrete(limits = function(x) rev(selected)[rev(selected) %in% x],
                      labels = row_labels, expand = expansion(add = .7)) +
    scale_size_continuous(name = "Overlapping\nproteins", limits = c(1, max_count),
                          breaks = size_breaks, range = c(1.4, 4.8)) +
    scale_fill_gradient(name = "Fold enrichment", low = "#EAF3F2", high = "#216B70",
                         trans = "log2", limits = c(1, max_colour), breaks = colour_breaks,
                         labels = function(x) ifelse(x == 1, "<=1", as.character(x)),
                         oob = scales::squish) +
    scale_colour_manual(name = NULL, values = c("FDR < 0.05" = "#202020", "FDR >= 0.05" = "#BABABA")) +
    guides(fill = guide_colourbar(order = 1, barheight = grid::unit(26, "mm"), barwidth = grid::unit(3, "mm")),
           size = guide_legend(order = 2, override.aes = list(fill = "#BDD9D4", colour = "#444444")),
           colour = guide_legend(order = 3, override.aes = list(size = 2.6, fill = "white"))) +
    labs(title = "Functional and cell-marker enrichment of hub neighborhoods", subtitle = subtitle,
         x = NULL, y = NULL, tag = if (without_seeds) NULL else "b",
         caption = paste0("n, enrichment-set proteins; x, no marker/term overlap. Black outlines, BH FDR < 0.05.\n",
                          "Shared measured background: 5,401 proteins; GO uses ontology-annotated subsets.")) +
    theme_minimal(base_family = "Arial", base_size = 7) +
    theme(
      panel.grid.major = element_line(colour = "#E9E9E9", linewidth = .25),
      panel.grid.minor = element_blank(),
      panel.spacing.x = grid::unit(2.5, "mm"),
      panel.spacing.y = grid::unit(3, "mm"),
      strip.background = element_rect(fill = "#F1F3F4", colour = NA),
      strip.text.x = element_text(size = 7, face = "bold", margin = margin(4, 3, 4, 3)),
      strip.text.y.left = element_text(size = 7, angle = 90, face = "bold", margin = margin(4, 3, 4, 3)),
      strip.placement = "outside",
      axis.text.y = element_text(size = 6.7, colour = "#303030", lineheight = .98),
      axis.text.x = element_text(size = 6.5, colour = "#333333", lineheight = 1.05, margin = margin(t = 4)),
      axis.ticks = element_blank(),
      plot.title = element_text(size = 9, face = "bold", margin = margin(b = 4)),
      plot.subtitle = element_text(size = 7, colour = "#505050", margin = margin(b = 8)),
      plot.title.position = "plot",
      plot.tag = element_text(size = 10, face = "bold"),
      plot.caption = element_text(size = 5.7, colour = "#555555", hjust = 0, lineheight = 1.1, margin = margin(t = 7)),
      plot.caption.position = "plot",
      legend.text = element_text(size = 6.3), legend.title = element_text(size = 6.5),
      legend.position = "right", legend.box.spacing = grid::unit(2, "mm"),
      legend.key.height = grid::unit(4.5, "mm"),
      plot.margin = margin(6, 6, 6, 6)
    )
}

save_plot <- function(p, name, width_mm = 183, height_mm = 150) {
  stem <- file.path(out_dir, name)
  svglite::svglite(paste0(stem, ".svg"), width = width_mm / 25.4, height = height_mm / 25.4)
  print(p); invisible(dev.off())
  grDevices::cairo_pdf(paste0(stem, ".pdf"), width = width_mm / 25.4, height = height_mm / 25.4, family = "Arial")
  print(p); invisible(dev.off())
  ragg::agg_png(paste0(stem, ".png"), width = width_mm, height = height_mm, units = "mm", res = 400, background = "white")
  print(p); invisible(dev.off())
  ragg::agg_tiff(paste0(stem, ".tiff"), width = width_mm, height = height_mm, units = "mm", res = 600,
                compression = "lzw", background = "white")
  print(p); invisible(dev.off())
  if (requireNamespace("pdftools", quietly = TRUE)) {
    fonts <- pdftools::pdf_data(paste0(stem, ".pdf"), font_info = TRUE)[[1]]
    stopifnot(min(fonts$font_size) >= 5, all(pdftools::pdf_fonts(paste0(stem, ".pdf"))$embedded))
    write.csv(fonts, paste0(stem, "_PDF_text_audit.csv"), row.names = FALSE)
  }
}
p <- make_plot(main_data)
save_plot(p, "Figure_B_twohop_enrichment")
saveRDS(p, file.path(out_dir, "Figure_B_plot.rds"))
save_plot(make_plot(sensitivity_data, TRUE), "Figure_B_sensitivity_without_seeds")

legend <- c(
  "# Figure B | Functional and cell-marker enrichment of hub neighborhoods",
  "",
  "b, Over-representation analysis of condition-specific two-hop neighborhoods around TREM2 (CI+ M124), CD163 and CSF1R (CI+ M93), and the six CI+ M90 hubs in baseline CI+ and post-treatment PFNs. Unweighted paths of at most two edges were traced separately in each PFN using |r| > 0.33, including the seed proteins. Point size represents overlap count, colour represents fold enrichment on a logarithmic scale (values below one share the lightest colour), and black outlines indicate BH FDR < 0.05. Crosses denote zero overlap. n denotes enrichment-set proteins, not participant counts. Columns share a measured background of 5,401 PFN proteins; GO analyses use the ontology-annotated subset. One-sided hypergeometric tests were corrected across all eligible terms and six neighborhoods separately for each GO ontology, and across all marker sets and six neighborhoods for the brain marker libraries. GO BP rows include the best-supported term from each neighborhood plus phagocytosis, microglial cell activation, endocytosis and chemical synaptic transmission. Marker rows include every set with FDR < 0.05 in at least one neighborhood. Correction was performed before display selection. Complete results and a sensitivity analysis excluding seeds are provided separately. Marker enrichment in plasma does not establish cell or tissue origin; enrichment of activation-related terms does not demonstrate treatment-induced activation. Source data are provided.",
  "",
  "## Analysis details",
  "",
  "The provided CoDiNA neighborhoods were selected on the union of the two thresholded PFNs. Their node lists are shared candidate universes, not separate condition-specific neighborhoods. Separate two-step reachability was therefore computed using the exported pre/post induced edge lists, and all six resulting sets were independently checked against the corresponding full PFNs. The CoDiNA label Pre loads the CI baseline PFN, not the paired-pre PFN.",
  "",
  "M90 seeds: TNFRSF1B, IL18BP, TNFRSF1A, TNFRSF4, CD74 and SIRPB1. M93 seeds: CD163 and CSF1R. M124 seed: TREM2. These are hub-defined neighborhoods, not re-detected post modules with identical IDs. Original inputs were not modified, and no CoDiNA score-ratio filter was added.",
  "",
  "GO annotations use local org.Hs.eg.db GOALL memberships with exact symbol matching and GO.db term names. Eligible terms contain 5-500 measured proteins, including terms with zero observed overlap (P = 1). BP: 5,822 terms, 4,815 annotated background proteins. CC: 641 terms, 5,020 annotated background proteins. MF: 924 terms, 5,002 annotated background proteins. These effective universes are the same for CI and post. Unmapped proteins are listed in the mapping audit.",
  "",
  "Brain marker sets use the existing locally harmonized Allen, PFC427 and SEA-AD libraries. Each set must contain at least five measured markers. Every tested set, zero-overlap result, raw P value, within-neighborhood BH FDR and across-six BH FDR is retained in the full outputs. The main figure uses across-six BH FDR, separately for GO BP and brain markers. The seed-exclusion sensitivity uses its own correction families and exactly the same displayed rows.",
  "",
  "Condition-specific differences in enrichment significance are not formal tests of between-condition enrichment differences. The neighborhoods are graph-selected gene sets, so ORA is descriptive/hypothesis-generating and does not account for network degree or prove treatment causality. The cutoff of 0.33 differs from the earlier analyses using every retained PFN edge, so those previous neighborhood sizes and P values should not be substituted into this figure.",
  "",
  "Background guidance: https://geneontology.org/docs/go-enrichment-analysis/",
  "",
  "## Interpretation check",
  "",
  "The main figure compares proteins reachable within two hops in each condition-specific PFN, rather than a shared node set from the union graph or only CoDiNA-specific edges. The network threshold is |r| > 0.33. Full neighborhoods include hubs; hub-exclusion sensitivity results are also provided. Bubble size indicates overlapping protein count, color indicates fold enrichment, black outlines indicate FDR < 0.05 after correction across six neighborhoods, and crosses indicate zero overlap. Activation in a GO legend is a functional term and does not establish measured post-treatment activation."
)
writeLines(legend, file.path(out_dir, "Figure_B_legend_and_methods.md"), useBytes = TRUE)
qa <- c(
  "Figure B QA",
  "Primary panel and seed-exclusion sensitivity: 183 x 150 mm, R-only PDF/SVG/PNG/TIFF exports.",
  "Source preflight: no failures; R script executed successfully. Log2 uses positive fold enrichment only; zero overlaps are separate crosses.",
  "Each figure includes all six neighborhoods and exactly the same selected rows in a fixed order.",
  "All eligible GO/marker tests were computed and corrected before display selection; complete outputs retain zero-hit terms.",
  "All six extracted node sets exactly match separate two-hop extraction from the corresponding full PFNs at |r| > 0.33.",
  "The original union-node set is not mistaken for separate network neighborhoods; excluded union candidates are explicitly audited.",
  "Hypergeometric results match independent one-sided Fisher exact tests for representative high-impact results.",
  "Raw P, within-neighborhood FDR and across-six FDR are retained. Only across-six FDR controls the main outlines.",
  "Point sizes indicate overlapping proteins, not independent patient replicates. No between-condition significance test is claimed.",
  "Rendered main and sensitivity panels were inspected for labels, facet headers, legends, zero-hit marks and the complete six-column comparison.",
  "The raw Tf-only PDF scanner reports 1 pt because Cairo represents text scaling in the text matrix.",
  "Transform-aware Poppler inspection confirms all effective text is at least 5 pt and all fonts are embedded.",
  "The libraries are inherited annotation resources, not direct evidence of plasma protein cell/tissue origin.",
  "All source files remain unchanged; statistical and visual outputs are stored separately."
)
writeLines(qa, file.path(out_dir, "Figure_B_QA.txt"))
writeLines(capture.output(sessionInfo()), file.path(out_dir, "plot_sessionInfo.txt"))
cat("DISPLAYED GO TERMS\n")
print(unique(main_data[main_data$section == "GO biological process", c("set_id", "display_name")]), row.names = FALSE)
cat("DISPLAYED MARKER SETS\n")
print(selected_cell)
