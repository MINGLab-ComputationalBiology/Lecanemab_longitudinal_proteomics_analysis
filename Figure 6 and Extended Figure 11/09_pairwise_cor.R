#!/usr/bin/env Rscript
# Figure 6H: covariate-adjusted baseline abundance versus observed Delta-CL.


suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))

v4_dir <- file.path(script_dir, "v4_nested_dynamic_M")
data_dir <- file.path(script_dir, "data")
source_dir <- file.path(script_dir, "source_data")
out_dir <- file.path(script_dir, "figures_final", "Figure6H")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

prots <- c("TNFSF10", "FTO", "KLF4", "TCOF1", "THAP12", "GRN", "CBLIF", "MLN")
mods  <- c("M56", "M173", "M173", "M61", "M61", "M192", "M195", "M209")

oof <- read.csv(file.path(v4_dir, "baselineCL", "subject_averaged_oof_predictions.csv"),
                stringsAsFactors = FALSE)
ids <- oof$HSID

bl <- read.csv(file.path(data_dir, "baseline_noapoe_nopc1.csv"),
               stringsAsFactors = FALSE, check.names = FALSE)
missing_cols <- setdiff(prots, names(bl))
stopifnot(length(missing_cols) == 0)
bl <- bl[match(ids, bl$HSID), ]
stopifnot(nrow(bl) == length(ids), !any(is.na(bl$HSID)))

shap <- read.csv(file.path(source_dir, "Figure6B_baseline_SHAP.csv"),
                 stringsAsFactors = FALSE)

adj_df <- data.frame(HSID = bl$HSID, y = bl$CL_Change)
for (p in prots) {
  sub <- shap[shap$feature == p, c("Participant_id", "feature_value_used_for_color")]
  m <- merge(data.frame(HSID = bl$HSID), sub,
             by.x = "HSID", by.y = "Participant_id", all.x = TRUE)
  m <- m[match(bl$HSID, m$HSID), ]
  adj_df[[p]] <- m$feature_value_used_for_color
}

stopifnot(nrow(adj_df) == 60, sum(!is.na(adj_df$y)) == 60)
stopifnot(all(colSums(is.na(adj_df[prots])) == 0))

fmt_p <- function(v) {
  if (is.na(v)) return("P = NA")
  if (v < 0.001) return("P < 0.001")
  sprintf("P = %.3f", v)
}

spearman_annot <- function(x, y) {
  st <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
  sprintf("Spearman %s = %.2f, %s", "\u03C1", unname(st$estimate), fmt_p(st$p.value))
}

base_theme <- theme_classic(base_size = 6.5, base_family = "Arial") +
  theme(
    axis.line   = element_line(linewidth = 0.35, colour = "black"),
    axis.ticks  = element_line(linewidth = 0.35, colour = "black"),
    axis.title  = element_text(size = 6.2, colour = "black"),
    axis.text   = element_text(size = 5.6, colour = "black"),
    plot.title  = element_text(size = 6.8, face = "bold", hjust = 0.5),
    plot.margin = margin(2.5, 2.5, 2.5, 2.5),
    panel.grid  = element_blank()
  )

make_panel <- function(df, p, mod) {
  x <- df[[p]]
  y <- df$y
  ggplot(df, aes(x = .data[[p]], y = y)) +
    geom_smooth(method = "lm", se = TRUE, level = 0.95,
                linewidth = 0.4, colour = "black", fill = "grey75", alpha = 0.45) +
    geom_point(size = 0.75, colour = "#2C7BB6", alpha = 0.85) +
    annotate("text", x = -Inf, y = Inf, hjust = -0.07, vjust = 1.15,
             label = spearman_annot(x, y), size = 1.85, lineheight = 0.95,
             family = "Arial", colour = "black") +
    scale_x_continuous(limits = c(-3.8, 3.8), breaks = seq(-3, 3, by = 1),
                       expand = expansion(mult = 0.02)) +
    scale_y_continuous(limits = c(-82, 25), breaks = seq(-80, 20, by = 20),
                       expand = expansion(mult = 0.02)) +
    labs(title = sprintf("%s (%s)", p, mod), x = "Adjusted abundance (z-score)",
         y = "\u0394CL (follow-up \u2212 baseline)") +
    base_theme
}

panels <- Map(function(p, m) make_panel(adj_df, p, m), prots, mods)
plot_all <- wrap_plots(panels, ncol = 4)

w <- 183 / 25.4
h <- 108 / 25.4

grDevices::cairo_pdf(file.path(out_dir, "Figure6H_8protein_vs_deltaCL.pdf"),
                     width = w, height = h, onefile = FALSE, family = "Arial")
print(plot_all)
dev.off()

stats <- do.call(rbind, lapply(seq_along(prots), function(i) {
  p <- prots[i]
  st <- suppressWarnings(cor.test(adj_df[[p]], adj_df$y, method = "spearman", exact = FALSE))
  data.frame(
    Protein = p,
    Module = mods[i],
    n = sum(complete.cases(adj_df[[p]], adj_df$y)),
    Spearman_rho = unname(st$estimate),
    Spearman_P = st$p.value,
    stringsAsFactors = FALSE
  )
}))
write.csv(stats, file.path(source_dir, "Figure6H_correlation_stats.csv"), row.names = FALSE)
print(stats, row.names = FALSE)
