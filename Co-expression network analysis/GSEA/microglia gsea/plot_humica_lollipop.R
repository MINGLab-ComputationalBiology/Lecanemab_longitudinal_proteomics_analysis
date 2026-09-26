#!/usr/bin/env Rscript
# Portable GSEA workflow; see the package README.md for inputs and execution order.
# Run from this script directory. Data and output paths are relative to the working directory.
# Statistical settings, ranking rules, NES conventions, plot styles, and output names are preserved.
# Existing console messages and data labels are retained.

suppressPackageStartupMessages({
  need <- c("ggplot2", "dplyr", "readr", "scales")
  inst <- rownames(installed.packages())
  miss <- setdiff(need, inst)
  if (length(miss)) install.packages(miss, repos = "https://cloud.r-project.org", quiet = TRUE)
  library(ggplot2); library(dplyr); library(readr); library(scales)
})

args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(sub("^--file=", "", file_arg)) else "."
source(file.path(script_dir, "config.R"))

out_dir <- file.path(out_sub, "HuMicA_lollipop")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

df0 <- read_csv(file.path(out_sub, "fgsea_HuMicA_compact.csv"), show_col_types = FALSE)

path_levels <- unname(pathway_lab[pathway_order])
path_y <- setNames(rev(seq_along(path_levels)), path_levels)
n_grp <- length(group_order_sub)
offs <- ((seq_len(n_grp) - (n_grp + 1) / 2) / n_grp) * 0.72
names(offs) <- unname(group_lab_sub[group_order_sub])

df <- df0 %>%
  filter(Term %in% pathway_order, sheet %in% group_order_sub) %>%
  mutate(
    NES = as.numeric(NES),
    padj = as.numeric(padj),
    pathway = factor(unname(pathway_lab[Term]), levels = rev(path_levels)),
    Group = factor(unname(group_lab_sub[sheet]), levels = unname(group_lab_sub[group_order_sub])),
    neg_logBH = pmin(-log10(pmax(padj, 1e-6)), 5),
    significant = !is.na(padj) & padj < 0.05,
    y_stem = unname(path_y[as.character(pathway)]),
    y_pt = y_stem + unname(offs[as.character(Group)])
  )

legend_df <- data.frame(
  Group = factor(unname(group_lab_sub[group_order_sub]), levels = unname(group_lab_sub[group_order_sub])),
  x = 0, y = -1e6, stringsAsFactors = FALSE
)

p <- ggplot() +
  annotate("rect", xmin = -0.5, xmax = 0, ymin = -Inf, ymax = Inf, fill = "#D6EAF8", alpha = 0.45) +
  annotate("rect", xmin = 0, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = "#FADBD8", alpha = 0.45) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#333333", linewidth = 0.45) +
  geom_segment(data = df, aes(x = 0, xend = NES, y = y_stem, yend = y_stem, color = Group),
               linewidth = 0.55, alpha = 0.7, lineend = "round", show.legend = FALSE) +
  geom_point(data = dplyr::filter(df, !significant), aes(x = NES, y = y_pt, color = Group, size = neg_logBH),
             shape = 21, fill = "white", stroke = 1.05, alpha = 0.7, show.legend = FALSE) +
  geom_point(data = dplyr::filter(df, significant), aes(x = NES, y = y_pt, fill = Group, color = Group, size = neg_logBH),
             shape = 21, stroke = 0.35, alpha = 0.7, show.legend = FALSE) +
  geom_point(data = legend_df, aes(x = x, y = y, fill = Group), shape = 21, size = 3.5, stroke = 0.25, color = "grey25") +
  geom_point(data = data.frame(x = c(0, 0), y = c(-1e6, -1e6),
                               Significance = factor(c("FDR < 0.05", "FDR \u2265 0.05"),
                                                     levels = c("FDR < 0.05", "FDR \u2265 0.05"))),
             aes(x = x, y = y, shape = Significance), size = 3) +
  geom_point(data = df, aes(x = NES, y = y_pt, size = neg_logBH), alpha = 0) +
  scale_color_manual(values = group_col_sub, breaks = names(group_col_sub), drop = FALSE, guide = "none") +
  scale_fill_manual(values = group_col_sub, name = "Group", breaks = names(group_col_sub), drop = FALSE) +
  scale_size_continuous(name = expression(-log[10](FDR)), range = c(2, 8), breaks = 1:5, limits = c(0, 5)) +
  scale_shape_manual(name = NULL, values = c("FDR < 0.05" = 16, "FDR \u2265 0.05" = 1), drop = FALSE) +
  scale_x_continuous(limits = c(-2.6, 2.8), breaks = seq(-2, 2, 1)) +
  scale_y_continuous(breaks = unname(path_y), labels = names(path_y), expand = expansion(add = 0.35),
                     limits = c(0.4, length(path_levels) + 0.6)) +
  labs(
    title = "HuMicA microglia subtypes across binary subgroups (143 samples)",
    subtitle = "Gene sets = HuMicA cluster markers (avg_log2FC>0.25 & padj<0.05). Preranked GSEA on t-statistic.",
    x = "NES", y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 8.5, color = "grey30"),
    axis.text.y = element_text(color = "black", size = 11, face = "bold"),
    legend.position = "bottom", legend.box = "vertical"
  ) +
  guides(
    size = guide_legend(order = 1, nrow = 1, override.aes = list(shape = 16, color = "black", alpha = 1)),
    fill = guide_legend(order = 2, nrow = 2, override.aes = list(shape = 21, size = 3.5, alpha = 0.7, stroke = 0.3, color = "grey25")),
    shape = guide_legend(order = 3, nrow = 1, override.aes = list(alpha = 1))
  )

ggsave(file.path(out_dir, "HuMicA_lollipop_all_groups.png"), p, width = 10.5, height = 8.2, dpi = 300, bg = "white")
tryCatch(
  ggsave(file.path(out_dir, "HuMicA_lollipop_all_groups.pdf"), p, width = 10.5, height = 8.2, device = cairo_pdf, bg = "white"),
  error = function(e) ggsave(file.path(out_dir, "HuMicA_lollipop_all_groups.pdf"), p, width = 10.5, height = 8.2, device = pdf, bg = "white")
)
write_csv(df, file.path(out_dir, "HuMicA_lollipop_plot_data.csv"))
message("Saved subgroup lollipop")
