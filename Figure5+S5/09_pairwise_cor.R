#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(dplyr); library(ggplot2); library(readxl); library(patchwork); library(ggvenn)})

args <- commandArgs(trailingOnly = FALSE)
script_path <- sub("^--file=", "", args[grep("^--file=", args)])
script_dir <- dirname(normalizePath(script_path))
V4 <- file.path(script_dir, "..", "output")
cat(sprintf("V4: %s\n", V4))
xlsx_file <- file.path(V4, "..", "data", "Figure5_table.xlsx")
module_file <- file.path(V4, "..", "data", "MEGENA_module_members.CIAb_205samples.20260701.txt")
megena_cor_file <- file.path(V4, "..", "data", "MEGENA_correlation_results.txt")
out_dir <- file.path(V4, "figures_final", "overlap")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1st BM markers (old 60)
fig <- read_excel(xlsx_file, sheet = "Fig3M_overlap")
names(fig) <- as.character(fig[1,]); fig <- fig[-1,]
legacy_markers <- toupper(trimws(na.omit(fig$BMdeltaCL)))

# 2nd BM markers (V4 baselineCL)
v4_sel <- read.csv(file.path(V4, "baselineCL", "final_selected_markers.csv"), stringsAsFactors = FALSE)
current_markers <- toupper(trimws(v4_sel$protein))
cat(sprintf("1st BM: %d  2nd BM (V4): %d  protein overlap: %d\n", length(legacy_markers), length(current_markers), length(intersect(legacy_markers,current_markers))))

members <- read.table(module_file, header=TRUE, sep="\t", quote="", stringsAsFactors=FALSE)
members$protein <- toupper(trimws(members$id))

old_mods <- unique(members$module[members$protein %in% legacy_markers])
cur_mods <- unique(members$module[members$protein %in% current_markers])
n_shared_mods <- length(intersect(old_mods, cur_mods))
N_total <- length(unique(members$module))
p_hyper <- phyper(q=n_shared_mods-1, m=length(old_mods), n=N_total-length(old_mods), k=length(cur_mods), lower.tail=FALSE)
cat(sprintf("Modules: old=%d cur=%d shared=%d hyper p=%.2e\n", length(old_mods), length(cur_mods), n_shared_mods, p_hyper))

library(ggvenn)
venn_list <- setNames(list(old_mods, cur_mods), c("1st BM", "2nd BM"))
pV <- ggvenn(venn_list, fill_color=c("#2C7BB6","#E41A1C"), stroke_size=0.3, set_name_size=5, text_size=4.5, show_percentage=FALSE) +
  annotate("text", x=0, y=-1.1, label=paste0("P = ", format(p_hyper, digits=2, scientific=TRUE)), size=4, color="black", fontface="italic") +
  theme(plot.margin=margin(10,10,40,10))

megena <- read.table(megena_cor_file, header=TRUE, sep="\t", quote="", stringsAsFactors=FALSE)
megena$key <- paste(pmin(megena$row, megena$col), pmax(megena$row, megena$col), sep="||")
rho_map <- setNames(megena$rho, megena$key)

pair_df <- expand.grid(old=legacy_markers, cur=current_markers, stringsAsFactors=FALSE)
pair_df$key <- paste(pmin(pair_df$old, pair_df$cur), pmax(pair_df$old, pair_df$cur), sep="||")
pair_df$megena_rho <- rho_map[pair_df$key]
valid <- pair_df[!is.na(pair_df$megena_rho),]; valid <- valid[order(valid$megena_rho),]; valid$rank <- 1:nrow(valid)
cat(sprintf("MEGENA rho: %d/%d pairs, mean=%.3f [%.3f, %.3f]\n", nrow(valid), nrow(pair_df), mean(valid$megena_rho), min(valid$megena_rho), max(valid$megena_rho)))

pS <- ggplot(valid, aes(x=rank, y=megena_rho)) + geom_point(alpha=0.7, color="#2C7BB6", size=2.5) +
  scale_y_continuous(limits=c(-1,1)) + labs(x="Protein pair rank", y=expression(MEGENA~rho),
    subtitle=paste0("n=",nrow(valid),"/",nrow(pair_df)," pairs  mean=",round(mean(valid$megena_rho),3),
                    "  [",round(min(valid$megena_rho),3),", ",round(max(valid$megena_rho),3),"]")) +
  theme_classic(base_size=11) +
  theme(axis.line=element_line(color="black",linewidth=0.4), axis.ticks=element_line(color="black",linewidth=0.4),
        axis.text=element_text(color="black",size=10), axis.title=element_text(color="black",size=11),
        plot.subtitle=element_text(size=9,color="grey40"), plot.margin=margin(10,10,10,10))

combined <- pV + pS + plot_layout(widths=c(0.45,0.55))
ggsave(file.path(out_dir,"Fig_1stBM_vs_2ndBM_venn_scatter.pdf"), combined, width=11, height=5, device="pdf")
ggsave(file.path(out_dir,"Fig_1stBM_vs_2ndBM_venn_scatter.png"), combined, width=11, height=5, dpi=300)
cat("Done:", out_dir, "\n")
