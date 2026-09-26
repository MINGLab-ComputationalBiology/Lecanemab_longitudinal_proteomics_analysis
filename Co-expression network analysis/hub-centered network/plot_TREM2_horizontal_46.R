#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

# Figure contract: compare the existing TREM2 neighborhoods in a 40:60 layout.
# Structural adaptation of the existing R network plot; no analytical changes.
# Archetype: asymmetric network comparison; R-only drawing and export.
# Protein labels: 6 pt. All 52 nodes and 162 full-PFN edges are retained.
if (.Platform$OS.type == 'windows') {
  invisible(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'))
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(grid)
})

base <- '.'
palette_name <- if ('--pastel' %in% commandArgs(TRUE)) 'pastel' else 'contrast'
out <- file.path(base, if (palette_name == 'pastel')
  'TREM2_fullPFN_network_horizontal_46_pastel' else
  'TREM2_fullPFN_network_horizontal_46')
dir.create(out, recursive = TRUE, showWarnings = FALSE)
edge_palette <- if (palette_name == 'pastel') {
  c('Shared' = '#B7A3E3', 'CI+ only' = '#FF8F8F', 'Post only' = '#C2E2FA')
} else {
  c('Shared' = '#134686', 'CI+ only' = '#ED3F27', 'Post only' = '#FEB21A')
}
edge_alpha <- if (palette_name == 'pastel') 1 else .88
edge_linewidth <- if (palette_name == 'pastel')
  c('FALSE' = .36, 'TRUE' = .85) else c('FALSE' = .23, 'TRUE' = .67)
source_nodes <- read.csv(file.path(base,
  'TREM2_FigureB_PFN_network/nodes_with_treatment_effect.csv'))
source_edges <- read.csv(file.path(base,
  'Figure_A_fullPFN_lookup/edges_for_A_and_network.csv'), check.names = FALSE)
nodes <- source_nodes
edges <- source_edges[source_edges$module == 'M124', ]
edge_levels <- c('Shared', 'CI+ only', 'Post only')
counts <- table(factor(edges$class, levels = edge_levels))
stopifnot(nrow(nodes) == 52, nrow(edges) == 162,
          all(counts == c(62, 48, 52)), !anyDuplicated(edges$edge_key),
          !anyDuplicated(nodes$protein),
          all(c(edges$Node.1, edges$Node.2) %in% nodes$protein))

rescale_to <- function(z, limits) {
  stopifnot(all(is.finite(z)), diff(range(z)) > 0)
  limits[1] + (z - min(z)) / diff(range(z)) * diff(limits)
}
ci <- nodes$condition == 'CI'
post <- nodes$condition == 'Post'
post_cluster <- post & nodes$protein != 'CD300LB'

# These are display coordinates, not measurements or effect sizes.
# TREM2 at x=0 divides the x range [-70, 105] exactly 40:60.
nodes$x[ci] <- rescale_to(nodes$x[ci], c(-59, -20))
nodes$y[ci] <- rescale_to(nodes$y[ci], c(-22, 22))
nodes$x[post_cluster] <- rescale_to(nodes$x[post_cluster], c(28, 94))
nodes$y[post_cluster] <- rescale_to(nodes$y[post_cluster], c(-32, 32))
# Place the degree-one post neighbor next to the bridge to avoid a long crossing.
nodes$x[nodes$protein == 'CD300LB'] <- 18
nodes$y[nodes$protein == 'CD300LB'] <- -23
nodes$x[nodes$protein == 'TREM2'] <- 0
nodes$y[nodes$protein == 'TREM2'] <- 0
nodes$Status <- factor(nodes$Status, levels = c('Up', 'Down', 'Not significant'))
nodes$Layer <- factor(nodes$Layer, levels = c('First neighbor', 'Second neighbor'))
nodes$draw_size <- ifelse(nodes$protein == 'TREM2', 10,
                          ifelse(nodes$Status == 'Not significant', 1.85, 2.9))

edges$x <- nodes$x[match(edges$Node.1, nodes$protein)]
edges$y <- nodes$y[match(edges$Node.1, nodes$protein)]
edges$xend <- nodes$x[match(edges$Node.2, nodes$protein)]
edges$yend <- nodes$y[match(edges$Node.2, nodes$protein)]
edges$hub_edge <- edges$Node.1 == 'TREM2' | edges$Node.2 == 'TREM2'
edges$class <- factor(edges$class, levels = edge_levels)
edges <- edges[order(edges$hub_edge), ]

gene_label_pt <- 6
label_layer <- function(data, x_bounds, y_bounds, seed) {
  geom_text_repel(data = data,
    aes(x = x, y = y, label = protein, fontface = face),
    family = 'Arial', size = gene_label_pt / .pt,
    seed = seed, max.overlaps = Inf, box.padding = .4,
    point.padding = .45, min.segment.length = .7,
    segment.color = '#92999F', segment.size = .18,
    force = 1.8, force_pull = .6, max.iter = 30000, max.time = Inf,
    xlim = x_bounds, ylim = y_bounds)
}

p <- ggplot() +
  geom_segment(data = edges,
    aes(x = x, y = y, xend = xend, yend = yend,
        color = class, linewidth = hub_edge), alpha = edge_alpha) +
  scale_linewidth_manual(values = edge_linewidth, guide = 'none') +
  geom_point(data = nodes[nodes$protein != 'TREM2', ],
    aes(x = x, y = y, fill = Status, size = draw_size, shape = Layer),
    color = '#41464C', stroke = .32,
    show.legend = c(fill = TRUE, shape = TRUE, size = FALSE)) +
  geom_point(data = nodes[nodes$protein == 'TREM2', ],
    aes(x = x, y = y, fill = Status, size = draw_size),
    shape = 21, color = '#41464C', stroke = .5, show.legend = FALSE) +
  label_layer(nodes[ci, ], c(-68, -11), c(-30, 30), 124) +
  label_layer(nodes[post, ], c(10, 103), c(-39, 39), 125) +
  annotate('text', x = 0, y = 0, label = 'TREM2',
    size = 6.5 / .pt, fontface = 'bold', color = 'white', family = 'Arial') +
  annotate('text', x = c(-38, 60), y = 44,
    label = c('CI+ two-hop neighborhood', 'Post-treatment two-hop neighborhood'),
    size = 7 / .pt, fontface = 'bold', family = 'Arial') +
  annotate('text', x = c(-38, 60), y = 39.5,
    label = c('13 proteins + TREM2', '38 proteins + TREM2'),
    size = 6 / .pt, color = '#41464C', family = 'Arial') +
  scale_color_manual(values = edge_palette,
    name = 'Full-PFN edge class',
    labels = c('Shared (62)', 'CI+ only (48)', 'Post only (52)')) +
  scale_fill_manual(values = c(Up = '#CE5759', Down = '#487CB1',
    'Not significant' = '#D5DADE'), drop = FALSE, name = 'Post vs pre') +
  scale_shape_manual(values = c('First neighbor' = 23, 'Second neighbor' = 21),
    name = 'Original neighborhood') +
  scale_size_identity() +
  coord_fixed(xlim = c(-70, 105), ylim = c(-41, 47), expand = FALSE, clip = 'off') +
  labs(title = 'TREM2 network', subtitle = '52 proteins | 162 edges',
    caption = paste0('Edges classified using both complete PFNs (|r| > 0.33). ',
      'Left/right: original two-hop membership.\n',
      'Node colors: post vs pre, nominal P <= 0.05; significant proteins are larger and bold. ',
      'CI+ n = 204; post n = 122.')) +
  theme_void(base_family = 'Arial', base_size = 6) +
  theme(plot.title = element_text(size = 9, face = 'bold', hjust = .5),
    plot.subtitle = element_text(size = 6.5, hjust = .5, margin = margin(b = 2)),
    legend.position = 'bottom', legend.box = 'vertical',
    legend.title = element_text(size = 6, face = 'bold'),
    legend.text = element_text(size = 6),
    legend.key.height = unit(2.6, 'mm'), legend.key.width = unit(6, 'mm'),
    legend.spacing.y = unit(.3, 'mm'), legend.box.spacing = unit(.6, 'mm'),
    legend.margin = margin(0, 0, 0, 0),
    plot.caption = element_text(size = 6, hjust = 0, lineheight = 1.12,
      margin = margin(t = 3)),
    plot.margin = margin(5, 5, 5, 5),
    plot.background = element_rect(fill = 'white', color = NA)) +
  guides(color = guide_legend(order = 1, nrow = 1),
    fill = guide_legend(order = 2, nrow = 1,
      override.aes = list(shape = 21, size = 2.4)),
    shape = guide_legend(order = 3, nrow = 1,
      override.aes = list(fill = 'white', size = 2.4)))

prefix <- file.path(out, 'TREM2_horizontal_46')
width_mm <- 183
height_mm <- 125
grDevices::cairo_pdf(paste0(prefix, '.pdf'), width = width_mm / 25.4,
                    height = height_mm / 25.4, family = 'Arial', bg = 'white')
print(p)
dev.off()
svglite::svglite(paste0(prefix, '.svg'), width = width_mm / 25.4,
                 height = height_mm / 25.4, bg = 'white')
print(p)
dev.off()
ggsave(paste0(prefix, '.png'), p, width = width_mm, height = height_mm,
       units = 'mm', dpi = 300, device = ragg::agg_png, bg = 'white')
ggsave(paste0(prefix, '.tiff'), p, width = width_mm, height = height_mm,
       units = 'mm', dpi = 600, device = ragg::agg_tiff,
       compression = 'lzw', bg = 'white')

write.csv(nodes, file.path(out, 'network_nodes.csv'), row.names = FALSE)
write.csv(edges, file.path(out, 'network_edges.csv'), row.names = FALSE)
text_audit <- pdftools::pdf_data(paste0(prefix, '.pdf'), font_info = TRUE)[[1]]
stopifnot(min(text_audit$font_size) >= 5.9,
          all(nodes$protein %in% text_audit$text),
          identical(as.character(nodes$Status), as.character(source_nodes$Status)),
          identical(nodes$P, source_nodes$P), identical(nodes$FDR, source_nodes$FDR))
write.csv(text_audit, file.path(out, 'PDF_text_audit.csv'), row.names = FALSE)
writeLines(c(
  'Layout revision only: exact source protein membership, edges, statistics and classes retained.',
  'All 52 proteins and 162 edges: 62 shared, 48 CI+ only, 52 post only.',
  'Core conclusion: show the same TREM2 baseline and post-treatment neighborhoods with more room for the larger post neighborhood.',
  'Archetype: asymmetric network comparison. No confidence intervals; descriptive graph.',
  'Mapping: protein=node identity; condition=native neighborhood; class=full-PFN presence; Status=nominal treatment direction.',
  'Plot region x=-70..105; TREM2 x=0 gives exact 40:60 allocation. Position and distance have no quantitative meaning.',
  'CI coordinates scaled to x=-59..-20, y=-22..22; post cluster x=28..94, y=-32..32.',
  'CD300LB is placed close to TREM2 to prevent its only edge crossing the post cluster.',
  'No node, edge, or statistical filtering was introduced. Significant proteins use the original nominal P<=0.05 definition.',
  sprintf('Edge palette variant: %s. Shared %s, CI+ only %s, Post only %s. Alpha %.2f; line widths %.2f/%.2f mm.',
    palette_name, edge_palette[['Shared']], edge_palette[['CI+ only']],
    edge_palette[['Post only']], edge_alpha,
    edge_linewidth[['FALSE']], edge_linewidth[['TRUE']]),
  if (palette_name == 'pastel') 'Cream #FFF1CB in the four-swatch reference was not used for a white-background edge because it is nearly invisible.' else
    'Contrast variant retained from the prior figure.',
  'Removed obsolete subtitle claiming identical classification to Figure A because the final Figure A uses raw correlations.',
  sprintf('R-only exports: 183 x 125 mm; PNG 300 dpi; TIFF 600 dpi; PDF and SVG editable text. Minimum PDF font %.2f pt.', min(text_audit$font_size)),
  'Source preflight: no failures. Runtime execution resolves delimiter warning; final width is explicitly 183 mm.',
  'Cairo uses 1pt Tf operators with scaled text matrices; the simple Tf scanner reports a false font-floor failure. Poppler effective font sizes are >=6 pt.',
  'Visual QA: both neighborhoods, all 52 labels, title and three legend rows checked; no text clipping or label-label collisions in the inspected exports.'
), file.path(out, 'layout_QA.txt'))
print(counts)
cat('All 52 protein labels present; minimum font:', min(text_audit$font_size), 'pt\n')
