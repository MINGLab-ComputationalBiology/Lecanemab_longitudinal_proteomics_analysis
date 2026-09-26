#!/usr/bin/env Rscript
# Run from the standardized package directory; paths are relative to the working directory.
# See README.md for required inputs and the dependency-ordered workflow.
# Analysis parameters, random seeds, plot settings, and output filenames are preserved.

# Enrichment of condition-specific, seed-reachable two-hop PFN neighborhoods.
# Existing CoDiNA/MEGENA outputs are read only. No network is reconstructed.
if (.Platform$OS.type == "windows") invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
suppressPackageStartupMessages({
  library(igraph)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GO.db)
})
options(stringsAsFactors = FALSE)
base_dir <- "."
out_dir <- file.path(base_dir, "Figure_B_twohop_enrichment")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
modules <- c("M124", "M93", "M90")
folders <- c(M124 = "codina_TREM2_2hop", M93 = "codina_M93_2hop", M90 = "codina_M90_2hop")
seed_sets <- list(M124 = "TREM2", M93 = c("CD163", "CSF1R"),
                 M90 = c("TNFRSF1B", "IL18BP", "TNFRSF1A", "TNFRSF4", "CD74", "SIRPB1"))
conditions <- c("CI", "Post")
cutoff <- 0.33
input_paths <- c(file.path(base_dir, "CI", "MEGENA_Network.txt"),
                 file.path(base_dir, "therapy_paired_post", "MEGENA_Network.txt"))
full_edges <- lapply(input_paths, read.delim, check.names = FALSE)
names(full_edges) <- conditions
stopifnot(all(vapply(full_edges, function(z) all(c("row", "col", "weight") %in% names(z)), logical(1))))
endpoint_sets <- lapply(full_edges, function(z) sort(unique(c(z$row, z$col))))
background <- sort(Reduce(intersect, endpoint_sets))
stopifnot(length(background) > 0, !anyDuplicated(toupper(background)))
write.csv(data.frame(protein = background), file.path(out_dir, "background_proteins.csv"), row.names = FALSE)

make_graph <- function(edges, nodes, columns) {
  z <- edges[abs(edges[[columns[3]]]) > cutoff, columns, drop = FALSE]
  names(z) <- c("from", "to", "weight")
  z <- z[z$from %in% nodes & z$to %in% nodes, , drop = FALSE]
  graph_from_data_frame(z, directed = FALSE, vertices = nodes)
}
full_graphs <- lapply(full_edges, make_graph, nodes = background, columns = c("row", "col", "weight"))
node_records <- list()
summary_records <- list()
neighborhoods <- list()
induced_records <- list()
message("Measured shared background: ", length(background), " proteins")

for (m in modules) {
  f <- file.path(base_dir, folders[[m]], "pfn")
  paths <- file.path(f, c("neighborhood_nodes.csv", "summary.csv", "node_universe_audit.csv",
                          "neighborhood_pre_edges.csv.gz", "neighborhood_post_edges.csv.gz"))
  input_paths <- c(input_paths, paths)
  union_nodes <- read.csv(paths[1])
  run_summary <- read.csv(paths[2])
  universe_audit <- read.csv(paths[3])
  stopifnot(setequal(union_nodes$id[union_nodes$is_seed], seed_sets[[m]]),
            all(union_nodes$id %in% background), !anyDuplicated(union_nodes$id),
            run_summary$kind == "pfn", run_summary$cutoff == cutoff,
            !run_summary$stretch, nrow(union_nodes) == run_summary$shared_nodes,
            setequal(universe_audit$id[universe_audit$in_pre & universe_audit$in_post], background))
  for (j in seq_along(conditions)) {
    cond <- conditions[j]
    e <- read.csv(gzfile(paths[3 + j]), check.names = FALSE)
    stopifnot(all(c("Node.1", "Node.2", "value") %in% names(e)),
              all(e$Node.1 %in% union_nodes$id), all(e$Node.2 %in% union_nodes$id))
    g <- make_graph(e, union_nodes$id, c("Node.1", "Node.2", "value"))
    d <- apply(distances(g, v = seed_sets[[m]], weights = NA), 2, min)
    full_d <- apply(distances(full_graphs[[cond]], v = seed_sets[[m]], weights = NA), 2, min)
    keep <- sort(names(d)[d <= 2])
    stopifnot(setequal(keep, names(full_d)[full_d <= 2]))
    key <- paste(m, cond, sep = "_")
    neighborhoods[[key]] <- list(module = m, condition = cond, nodes = keep,
                                 seeds = seed_sets[[m]], layer2 = names(d)[d == 2])
    node_records[[key]] <- data.frame(
      module = m, condition = cond, protein = union_nodes$id,
      union_hop = union_nodes$hop, is_seed = union_nodes$is_seed,
      condition_hop = unname(d[union_nodes$id]), in_native_twohop = union_nodes$id %in% keep,
      incident_to_active_edge = degree(g, v = union_nodes$id) > 0
    )
    active <- e[abs(e$value) > cutoff, , drop = FALSE]
    induced <- active[active$Node.1 %in% keep & active$Node.2 %in% keep, , drop = FALSE]
    induced$module <- m
    induced$condition <- cond
    induced_records[[key]] <- induced
    summary_records[[key]] <- data.frame(
      module = m, condition = cond, seeds = paste(seed_sets[[m]], collapse = ";"),
      union_candidate_nodes = nrow(union_nodes), input_induced_edges = nrow(e),
      active_union_subgraph_endpoints = sum(degree(g) > 0),
      native_twohop_nodes = length(keep), seed_count = length(seed_sets[[m]]),
      layer1_nodes = sum(d == 1), layer2_nodes = sum(d == 2),
      excluded_union_candidates = nrow(union_nodes) - length(keep),
      native_twohop_induced_edges = nrow(induced), cutoff = cutoff,
      identical_to_full_PFN_extraction = TRUE
    )
    message(key, ": ", length(keep), " proteins; ", nrow(induced), " induced edges")
  }
}
nodes <- do.call(rbind, node_records)
summary <- do.call(rbind, summary_records)
rownames(nodes) <- rownames(summary) <- NULL
write.csv(nodes, file.path(out_dir, "neighborhood_node_audit.csv"), row.names = FALSE)
write.csv(subset(nodes, in_native_twohop), file.path(out_dir, "native_twohop_nodes.csv"), row.names = FALSE)
write.csv(summary, file.path(out_dir, "neighborhood_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, induced_records), file.path(out_dir, "native_twohop_edges.csv"), row.names = FALSE)

get_targets <- function(z) list(Two_hop_all = z$nodes, Without_seeds = setdiff(z$nodes, z$seeds))

# One-sided hypergeometric ORA. Retain every eligible set, including zero hits.
ora <- function(target, sets, universe, meta) {
  target <- intersect(unique(target), universe)
  n <- length(target); N <- length(universe)
  stopifnot(n > 0, n <= N)
  overlaps <- lapply(sets, intersect, y = target)
  k <- lengths(overlaps); K <- lengths(sets)
  ans <- data.frame(
    set_id = names(sets), overlap = k, target_size = n, set_size_in_background = K,
    background_size = N, expected = n * K / N,
    fold_enrichment = (k / n) / (K / N),
    p_value = phyper(k - 1, K, N - K, n, lower.tail = FALSE),
    overlap_genes = vapply(overlaps, function(x) paste(sort(x), collapse = ";"), character(1)),
    stringsAsFactors = FALSE
  )
  stopifnot(!anyNA(ans$p_value), all(ans$p_value >= 0), all(ans$p_value <= 1), all(k <= n), all(k <= K))
  ans <- merge(ans, meta, by = "set_id", all.x = TRUE, sort = FALSE)
  ans
}
adjust_all <- function(x, family_cols) {
  fam <- interaction(x[, family_cols, drop = FALSE], drop = TRUE)
  x$FDR_across_six <- ave(x$p_value, fam, FUN = function(p) p.adjust(p, "BH"))
  within <- interaction(x[, c(family_cols, "module", "condition"), drop = FALSE], drop = TRUE)
  x$FDR_within_neighborhood <- ave(x$p_value, within, FUN = function(p) p.adjust(p, "BH"))
  x
}

# GO memberships use exact measured symbols and inherited GOALL annotations.
message("Constructing local GO annotation sets...")
valid_symbols <- intersect(background, keys(org.Hs.eg.db, keytype = "SYMBOL"))
go_map <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = valid_symbols,
                                               columns = c("GOALL", "ONTOLOGYALL"), keytype = "SYMBOL"))
go_map <- unique(go_map[!is.na(go_map$GOALL) & !is.na(go_map$ONTOLOGYALL),
                        c("SYMBOL", "GOALL", "ONTOLOGYALL")])
go_ids <- intersect(unique(go_map$GOALL), keys(GO.db, keytype = "GOID"))
go_map <- go_map[go_map$GOALL %in% go_ids, , drop = FALSE]
go_meta <- suppressMessages(AnnotationDbi::select(GO.db, keys = go_ids, columns = "TERM", keytype = "GOID"))
names(go_meta) <- c("set_id", "term")
mapping <- data.frame(protein = background, exact_symbol_mapped = background %in% valid_symbols)
go_sets <- list()
go_universes <- list()
go_rows <- list()
for (ontology in c("BP", "CC", "MF")) {
  anno <- go_map[go_map$ONTOLOGYALL == ontology, , drop = FALSE]
  universe <- sort(unique(anno$SYMBOL))
  mapping[[paste0("annotated_", ontology)]] <- background %in% universe
  sets <- lapply(split(anno$SYMBOL, anno$GOALL), unique)
  sets <- sets[lengths(sets) >= 5 & lengths(sets) <= 500]
  go_sets[[ontology]] <- sets
  go_universes[[ontology]] <- universe
  message(ontology, ": ", length(sets), " eligible terms; ", length(universe), " annotated background proteins")
  for (key in names(neighborhoods)) {
    z <- neighborhoods[[key]]
    targets <- get_targets(z)
    for (target_name in names(targets)) {
      a <- ora(targets[[target_name]], sets, universe, go_meta)
      a$module <- z$module; a$condition <- z$condition; a$target <- target_name
      a$ontology <- ontology; a$input_target_size <- length(targets[[target_name]])
      go_rows[[paste(ontology, key, target_name)]] <- a
    }
  }
}
go <- adjust_all(do.call(rbind, go_rows), c("ontology", "target"))
rownames(go) <- NULL
write.csv(mapping, file.path(out_dir, "GO_symbol_mapping_audit.csv"), row.names = FALSE)
con <- gzfile(file.path(out_dir, "GO_ORA_all_terms.csv.gz"), "wt")
write.csv(go, con, row.names = FALSE); close(con)
write.csv(subset(go, FDR_across_six < .05), file.path(out_dir, "GO_ORA_FDR05.csv"), row.names = FALSE)

# Brain cell-marker enrichment using locally harmonized reference libraries.
brain_path <- file.path(base_dir, "data", "brain_enrichment.rds")
input_paths <- c(input_paths, brain_path)
brain <- as.data.frame(readRDS(brain_path)$harm_coarse)
brain <- unique(brain[, c("source", "harmonized", "gene")])
brain$gene <- toupper(brain$gene)
brain$set_id <- paste(brain$source, brain$harmonized, sep = "|")
marker_rows <- list()
marker_sets <- list()
marker_meta <- list()
set_audits <- list()
for (family in "Brain") {
  markers <- brain
  meta_cols <- c("set_id", "source", "harmonized")
  meta <- unique(markers[, meta_cols, drop = FALSE])
  names(meta)[names(meta) == "harmonized"] <- "celltype"
  if (!"lineage" %in% names(meta)) meta$lineage <- NA_character_
  sets <- lapply(split(markers$gene, markers$set_id), function(x) intersect(unique(x), toupper(background)))
  set_audits[[family]] <- data.frame(family = family, set_id = names(sets),
                                   measured_markers = lengths(sets), tested = lengths(sets) >= 5)
  sets <- sets[lengths(sets) >= 5]
  marker_sets[[family]] <- sets
  marker_meta[[family]] <- meta
  for (key in names(neighborhoods)) {
    z <- neighborhoods[[key]]
    targets <- get_targets(z)
    for (target_name in names(targets)) {
      a <- ora(toupper(targets[[target_name]]), sets, toupper(background), meta)
      a$module <- z$module; a$condition <- z$condition; a$target <- target_name; a$family <- family
      marker_rows[[paste(family, key, target_name)]] <- a
    }
  }
}
cell <- adjust_all(do.call(rbind, marker_rows), c("family", "target"))
rownames(cell) <- NULL
write.csv(cell, file.path(out_dir, "celltype_ORA_all.csv"), row.names = FALSE)
write.csv(subset(cell, FDR_across_six < .05), file.path(out_dir, "celltype_ORA_FDR05.csv"), row.names = FALSE)
write.csv(do.call(rbind, set_audits), file.path(out_dir, "cell_marker_set_audit.csv"), row.names = FALSE)

# Independent numerical check: hypergeometric ORA equals one-sided Fisher test.
checks <- rbind(
  head(go[order(go$p_value), c("overlap", "target_size", "set_size_in_background", "background_size", "p_value")], 5),
  head(cell[order(cell$p_value), c("overlap", "target_size", "set_size_in_background", "background_size", "p_value")], 5)
)
checks$fisher_p <- vapply(seq_len(nrow(checks)), function(i) {
  x <- checks[i, ]; k <- x$overlap; n <- x$target_size; K <- x$set_size_in_background; N <- x$background_size
  fisher.test(matrix(c(k, n - k, K - k, N - K - n + k), nrow = 2, byrow = TRUE), alternative = "greater")$p.value
}, numeric(1))
stopifnot(all(abs(log10(checks$fisher_p) - log10(checks$p_value)) < 1e-8))
write.csv(checks, file.path(out_dir, "ORA_numerical_check.csv"), row.names = FALSE)

saveRDS(list(background = background, neighborhoods = neighborhoods, summary = summary,
             go = go, cell = cell, go_sets = go_sets, go_universes = go_universes,
             marker_sets = marker_sets, marker_meta = marker_meta, cutoff = cutoff),
        file.path(out_dir, "Figure_B_analysis.rds"))
write.csv(data.frame(input = basename(input_paths), md5 = unname(tools::md5sum(input_paths))),
          file.path(out_dir, "input_checksums.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "analysis_sessionInfo.txt"))
message("MICROGLIA RESULTS (full two-hop sets, FDR across six neighborhoods and all brain marker sets)")
print(cell[cell$target == "Two_hop_all" & cell$celltype == "Microglia",
           c("module", "condition", "source", "overlap", "target_size", "fold_enrichment", "p_value", "FDR_across_six")], row.names = FALSE)
message("Analysis saved; plotting is a separate reproducible step.")
