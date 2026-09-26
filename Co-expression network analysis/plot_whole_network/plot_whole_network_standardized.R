# Plot the MEGENA network and label the highest-scoring hubs in each module.
# Run with the working directory set to the folder containing the three input files.
# Required inputs: MEGENA_module_table.txt, MEGENA_module_members.txt, MEGENA_Network.txt.
# Output: MEGENA_HubNetwork.pdf in the working directory (12 x 10 inches).
# Required packages: data.table, dplyr, stringr, scales, igraph, ggplot2, RColorBrewer.
# Optional packages: ggraph and ggrepel; otherwise plotting falls back to igraph.
# The example labels 3 hubs per module and retains all non-hub nodes and edges.
# All parameters, random-seed placement, calculations, and plotting calls are preserved.

suppressPackageStartupMessages({
    library(data.table)
    library(dplyr)
    library(stringr)
    library(scales)
    library(igraph)
    library(ggplot2)
    library(RColorBrewer)
})

MEGENA_HubGeneNetworkPlot <- function(module_table_file, module_members_file, network_file, parent_mods = c("M1", 
    "M2"), mods = "all", n_hubs = 6, n_other = Inf, sample_edges = TRUE, edge_prop = 0.5, min_weight = NULL, 
    return_graph = FALSE, edge.alpha = 0.25, vertex.label.cex = 3.2, hub.vertex.size = c(5, 18), other.vertex.size = 1.8, 
    layout_algo = "fr", layout_seed = 123, fr_niter = 1500, use_repel = TRUE, ...) {
    mod_tbl <- fread(module_table_file, sep = "\t", header = TRUE, data.table = FALSE)
    mem_tbl <- fread(module_members_file, sep = "\t", header = TRUE, data.table = FALSE)
    net_tbl <- fread(network_file, sep = "\t", header = TRUE, data.table = FALSE)
    colnames(mod_tbl) <- trimws(colnames(mod_tbl))
    colnames(mem_tbl) <- trimws(colnames(mem_tbl))
    colnames(net_tbl) <- trimws(colnames(net_tbl))
    if (length(mods) == 1 && mods[1] == "all") {
        sel_modules <- mod_tbl %>% filter(module.parent %in% parent_mods) %>% pull(module.id) %>% unique()
    }
    else {
        sel_modules <- unique(mods)
    }
    if (length(sel_modules) == 0) 
        stop("No selected modules found.")
    parse_hub_string <- function(hub_str, module_id) {
        hub_str <- gsub(">", "", hub_str)
        hub_str <- gsub("\\s+", "", hub_str)
        m <- str_match_all(hub_str, "([^,()]+)\\(([-]?[0-9]*\\.?[0-9]+)\\)")[[1]]
        if (nrow(m) == 0) {
            return(data.frame(gene = character(0), hub_score = numeric(0), module = character(0)))
        }
        data.frame(gene = m[, 2], hub_score = as.numeric(m[, 3]), module = module_id, stringsAsFactors = FALSE)
    }
    hub_df <- mod_tbl %>% filter(module.id %in% sel_modules) %>% select(module.id, module.hub) %>% rowwise() %>% 
        do(parse_hub_string(.$module.hub, .$module.id)) %>% ungroup() %>% distinct(gene, module, .keep_all = TRUE)
    mem_sel <- mem_tbl %>% filter(module %in% sel_modules) %>% distinct(id, module)
    if (is.finite(n_other)) {
        hub_genes <- unique(hub_df$gene)
        other_keep <- mem_sel %>% filter(!(id %in% hub_genes)) %>% group_by(module) %>% group_modify(~dplyr::slice_sample(.x, 
            n = min(nrow(.x), as.integer(n_other)))) %>% ungroup()
        mem_sel <- bind_rows(mem_sel %>% filter(id %in% hub_genes), other_keep) %>% distinct(id, module)
    }
    top_hubs <- hub_df %>% dplyr::group_by(module) %>% dplyr::arrange(desc(hub_score), .by_group = TRUE) %>% 
        dplyr::slice_head(n = n_hubs) %>% dplyr::ungroup()
    nodes <- mem_sel %>% rename(name = id) %>% left_join(hub_df, by = c(name = "gene", module = "module")) %>% 
        mutate(is_hub = !is.na(hub_score), label = ifelse(name %in% top_hubs$gene, name, ""))
    if (sum(nodes$is_hub, na.rm = TRUE) > 1) {
        nodes$node_size <- ifelse(nodes$is_hub, rescale(nodes$hub_score, to = hub.vertex.size, from = range(nodes$hub_score, 
            na.rm = TRUE)), other.vertex.size)
    }
    else {
        nodes$node_size <- ifelse(nodes$is_hub, mean(hub.vertex.size), other.vertex.size)
    }
    genes <- unique(nodes$name)
    edges <- net_tbl %>% rename(from = row, to = col, weight = weight) %>% mutate(weight = as.numeric(weight)) %>% 
        filter(from %in% genes, to %in% genes)
    if (!is.null(min_weight)) 
        edges <- edges %>% filter(weight >= min_weight)
    if (nrow(edges) == 0) 
        stop("No edges after filtering.")
    mods_unique <- sort(unique(nodes$module))
    pal <- if (length(mods_unique) <= 12) {
        brewer.pal(max(3, length(mods_unique)), "Set3")[seq_along(mods_unique)]
    }
    else {
        scales::hue_pal()(length(mods_unique))
    }
    mod_col <- setNames(pal, mods_unique)
    module_map <- nodes %>% select(name, module)
    edges <- edges %>% left_join(module_map, by = c(from = "name")) %>% rename(module_from = module) %>% 
        left_join(module_map, by = c(to = "name")) %>% rename(module_to = module) %>% mutate(edge_group = ifelse(module_from == 
        module_to, module_from, "cross"), edge_color_raw = ifelse(edge_group == "cross", "grey85", mod_col[module_from]))
    if (sample_edges && edge_prop < 1) {
        edges <- edges %>% dplyr::group_by(edge_group) %>% dplyr::slice_sample(prop = edge_prop) %>% 
            dplyr::ungroup()
    }
    else if (!sample_edges && edge_prop < 1) {
        edges <- edges %>% dplyr::group_by(edge_group) %>% dplyr::slice_max(order_by = weight, prop = edge_prop, 
            with_ties = FALSE) %>% dplyr::ungroup()
    }
    if (nrow(edges) == 0) 
        stop("No edges remain after edge sampling.")
    edges <- edges %>% group_by(edge_group) %>% mutate(weight01 = ifelse(max(weight, na.rm = TRUE) == 
        min(weight, na.rm = TRUE), 1, rescale(weight, to = c(0.15, 1), from = range(weight, na.rm = TRUE)))) %>% 
        ungroup()
    edges$edge_color_raw <- as.character(edges$edge_color_raw)
    edges$weight01 <- as.numeric(edges$weight01)
    edges$weight01[!is.finite(edges$weight01)] <- 0.3
    edges$edge_color_raw[is.na(edges$edge_color_raw)] <- "grey85"
    edges$edge_color <- mapply(function(col, a) grDevices::adjustcolor(col, alpha.f = a), edges$edge_color_raw, 
        edges$weight01, USE.NAMES = FALSE)
    g <- graph_from_data_frame(d = edges %>% select(from, to, weight, edge_color), directed = FALSE, 
        vertices = nodes)
    g <- delete_vertices(g, degree(g) == 0)
    V(g)$color <- mod_col[V(g)$module]
    V(g)$frame.color <- V(g)$color
    V(g)$size <- V(g)$node_size
    V(g)$label <- V(g)$label
    E(g)$color <- E(g)$edge_color
    E(g)$width <- 0.6
    E(g)$curved <- 0
    set.seed(layout_seed)
    lay <- switch(layout_algo, fr = layout_with_fr(g, niter = fr_niter, weights = E(g)$weight), kk = layout_with_kk(g), 
        drl = layout_with_drl(g), layout_with_fr(g, niter = fr_niter, weights = E(g)$weight))
    if (return_graph) {
        return(list(graph = g, layout = lay, module_colors = mod_col))
    }
    if (use_repel) {
        if (!requireNamespace("ggraph", quietly = TRUE) || !requireNamespace("ggplot2", quietly = TRUE) || 
            !requireNamespace("ggrepel", quietly = TRUE)) {
            message("ggraph/ggrepel not installed, fallback to igraph::plot")
            use_repel <- FALSE
        }
    }
    if (use_repel) {
        p <- ggraph::ggraph(g, layout = "manual", x = lay[, 1], y = lay[, 2]) + ggraph::geom_edge_link(ggplot2::aes(color = I(color)), 
            width = 0.5, alpha = edge.alpha, show.legend = FALSE) + ggraph::geom_node_point(ggplot2::aes(size = size, 
            color = module), show.legend = TRUE) + ggraph::geom_node_text(ggplot2::aes(label = label), 
            size = vertex.label.cex, family = "Helvetica", repel = TRUE, max.overlaps = Inf, box.padding = grid::unit(0.25, 
                "lines"), point.padding = grid::unit(0.1, "lines"), show.legend = FALSE, ...) + ggplot2::scale_color_manual(values = mod_col, 
            name = "module.id") + ggplot2::guides(size = "none") + ggplot2::theme_void()
        print(p)
    }
    else {
        plot(g, layout = lay, edge.color = adjustcolor(E(g)$color, alpha.f = edge.alpha), edge.width = E(g)$width, 
            edge.curved = E(g)$curved, vertex.color = V(g)$color, vertex.frame.color = V(g)$frame.color, 
            vertex.size = V(g)$size, vertex.label = V(g)$label, vertex.label.cex = 0.7, vertex.label.family = "Helvetica", 
            vertex.label.font = 3)
        legend("topleft", legend = names(mod_col), col = unname(mod_col), pch = 16, pt.cex = 1.2, bty = "n", 
            title = "module.id")
    }
    invisible(list(graph = g, layout = lay, module_colors = mod_col))
}

pdf("MEGENA_HubNetwork.pdf", width = 12, height = 10, onefile = TRUE)

res <- MEGENA_HubGeneNetworkPlot(module_table_file = "MEGENA_module_table.txt", module_members_file = "MEGENA_module_members.txt", 
    network_file = "MEGENA_Network.txt", parent_mods = c("M2", "M3", "M4"), n_hubs = 3, n_other = Inf, 
    sample_edges = TRUE, edge_prop = 1, edge.alpha = 0.2, hub.vertex.size = c(2, 12), other.vertex.size = 0.7, 
    use_repel = T)

dev.off()
