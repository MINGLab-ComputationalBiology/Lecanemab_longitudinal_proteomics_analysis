#!/usr/bin/env Rscript
## V4 MEGENA module hits: CL + MMSE, baseline vs delta
suppressPackageStartupMessages({library(dplyr); library(ggplot2)})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))
V4 <- file.path(script_dir, "..", "output")
cat(sprintf("V4: %s\n", V4))
module_file <- file.path(V4, "..", "data", "MEGENA_module_members.CIAb_205samples.20260701.txt")
out_dir <- file.path(V4, "figures_final", "enrichment", "MEGENA_module")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

members <- read.table(module_file, header=TRUE, sep="\t", quote="", stringsAsFactors=FALSE)
members$protein <- toupper(trimws(members$id))
mods <- sort(unique(members$module))

calc_hits <- function(genes) {
  targets <- unique(intersect(toupper(genes), members$protein))
  sapply(mods, function(m) sum(members$module[members$protein %in% targets] == m))
}
hit_val <- function(tbl, m) { v <- tbl[m]; ifelse(is.na(v), 0, v) }

models <- c("baselineCL","deltaCL","baselineMMSE","deltaMMSE")
all_markers <- list()
for (m in models) {
  sel <- read.csv(file.path(V4, m, "final_selected_markers.csv"), stringsAsFactors = FALSE)
  all_markers[[m]] <- toupper(trimws(sel$protein))
}

make_plot <- function(name, bl, dl) {
  total <- bl + dl
  top <- names(sort(total, decreasing=TRUE))[1:min(20, sum(total > 0))]
  if (length(top) == 0) return()
  df <- bind_rows(
    data.frame(module_id=top, set="Baseline", hits=sapply(top, function(m) hit_val(bl,m)), stringsAsFactors=FALSE),
    data.frame(module_id=top, set="Delta",   hits=sapply(top, function(m) hit_val(dl,m)), stringsAsFactors=FALSE)
  )
  df$set <- factor(df$set, levels=c("Baseline","Delta"))
  df$module_id <- factor(df$module_id, levels=rev(top))
  p <- ggplot(df, aes(x=set, y=module_id, color=hits)) + geom_point(size=5, alpha=0.9) +
    scale_color_gradient(low="#BFD3E6", high="#045A8D") + labs(x=NULL, y="Module", color="Hits") +
    theme_classic(base_size=11) +
    theme(axis.line=element_line(color="black",linewidth=0.4), axis.ticks=element_line(color="black",linewidth=0.4),
          axis.text=element_text(color="black",size=10), axis.title.y=element_text(color="black",size=11),
          legend.text=element_text(color="black",size=9), legend.title=element_text(color="black",size=9),
          legend.key.size=unit(0.4,"cm"), plot.margin=margin(8,8,8,8))
  n <- length(top)
  ggsave(file.path(out_dir, paste0(name, "_module_hits.pdf")), p, width=4.5, height=max(3.5, n*0.3), device="pdf")
  cat(sprintf("  %s: %d modules\n", name, n))
}

cl_bl <- calc_hits(all_markers[["baselineCL"]]); names(cl_bl) <- mods
cl_dl <- calc_hits(all_markers[["deltaCL"]]);    names(cl_dl) <- mods
make_plot("CL", cl_bl, cl_dl)

mmse_bl <- calc_hits(all_markers[["baselineMMSE"]]); names(mmse_bl) <- mods
mmse_dl <- calc_hits(all_markers[["deltaMMSE"]]);    names(mmse_dl) <- mods
make_plot("MMSE", mmse_bl, mmse_dl)

for (model in models) {
  h <- calc_hits(all_markers[[model]])
  df <- data.frame(module_id=mods, hits=as.integer(h), stringsAsFactors=FALSE)
  write.csv(df[df$hits > 0, ], file.path(out_dir, paste0(model, "_module_hits.csv")), row.names=FALSE)
}
cat("Done:", out_dir, "\n")
