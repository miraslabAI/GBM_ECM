options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
de_dir <- file.path(root, "results", "reanalysis", "study_adjusted_de")
out_dir <- file.path(root, "results", "reanalysis", "robust_string_network")
ppi_path <- file.path(Sys.getenv("GBM_ECM_EXTERNAL_ROOT", unset = getwd()), "data/processed/graph/edges_gene_interacts_gene.tsv")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})

de <- fread(file.path(de_dir, "study_adjusted_limma_sig.tsv"), data.table = FALSE)
de <- de[!is.na(de$SYMBOL) & de$SYMBOL != "", , drop = FALSE]
disease_genes <- unique(de$SYMBOL)
ppi <- fread(ppi_path, data.table = FALSE)
ppi <- ppi[!is.na(ppi$gene_a) & !is.na(ppi$gene_b) & ppi$gene_a != ppi$gene_b, , drop = FALSE]

focus_genes <- c("MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1",
                 "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1")

run_network <- function(score_threshold) {
  edges <- ppi[ppi$string_physical_combined_score_max >= score_threshold &
                ppi$gene_a %in% disease_genes & ppi$gene_b %in% disease_genes,
              c("gene_a", "gene_b", "string_physical_combined_score_max"), drop = FALSE]
  edges <- unique(edges[, c("gene_a", "gene_b")])
  if (nrow(edges) == 0) stop("No induced PPI edges at threshold ", score_threshold)
  vertices <- data.frame(name = sort(unique(c(edges$gene_a, edges$gene_b))))
  g <- graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
  deg <- degree(g, mode = "all")
  btw <- betweenness(g, directed = FALSE, normalized = TRUE)
  clo <- closeness(g, normalized = TRUE)
  eig <- eigen_centrality(g, directed = FALSE, scale = TRUE)$vector
  tab <- data.frame(
    threshold = score_threshold,
    gene = names(deg),
    degree = as.numeric(deg),
    betweenness = as.numeric(btw),
    closeness = as.numeric(clo),
    eigenvector = as.numeric(eig),
    stringsAsFactors = FALSE
  )
  tab$degree_rank <- rank(-tab$degree, ties.method = "min")
  tab$betweenness_rank <- rank(-tab$betweenness, ties.method = "min")
  tab$closeness_rank <- rank(-tab$closeness, ties.method = "min")
  tab$eigenvector_rank <- rank(-tab$eigenvector, ties.method = "min")
  tab$mean_rank <- rowMeans(tab[, c("degree_rank", "betweenness_rank",
                                    "closeness_rank", "eigenvector_rank")])
  tab$mean_rank_order <- rank(tab$mean_rank, ties.method = "min")
  tab$is_focus_gene <- tab$gene %in% focus_genes
  tab$is_mmp_axis_gene <- tab$gene %in% c("MMP2", "MMP9", "FN1", "SPARC", "TIMP1", "TIMP2")
  list(graph = g, table = tab)
}

net700 <- run_network(700)
net900 <- run_network(900)
centrality <- rbind(net700$table, net900$table)
write.table(centrality, file.path(out_dir, "centrality_by_string_threshold.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

focus <- centrality[centrality$is_focus_gene, , drop = FALSE]
focus <- focus[order(focus$gene, focus$threshold), , drop = FALSE]
write.table(focus, file.path(out_dir, "focus_gene_network_stability.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_rows <- do.call(rbind, lapply(c(700, 900), function(threshold) {
  tab <- centrality[centrality$threshold == threshold, , drop = FALSE]
  tab[order(tab$mean_rank_order), ][seq_len(min(100, nrow(tab))), , drop = FALSE]
}))
write.table(top_rows, file.path(out_dir, "top100_stable_network_genes.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

top_overlap <- do.call(rbind, lapply(c(50, 100), function(k) {
  a <- centrality[centrality$threshold == 700, ][order(centrality[centrality$threshold == 700, ]$mean_rank_order), "gene"][seq_len(k)]
  b <- centrality[centrality$threshold == 900, ][order(centrality[centrality$threshold == 900, ]$mean_rank_order), "gene"][seq_len(k)]
  data.frame(top_k = k, overlap_n = length(intersect(a, b)), overlap_fraction = length(intersect(a, b)) / k)
}))
write.table(top_overlap, file.path(out_dir, "threshold_topk_overlap.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

networks <- list(`700` = net700, `900` = net900)
module_rows <- do.call(rbind, lapply(names(networks), function(threshold) {
  net <- networks[[threshold]]
  g <- net$graph
  comm <- cluster_louvain(g)
  sizes <- sort(sizes(comm), decreasing = TRUE)
  data.frame(
    threshold = as.numeric(threshold),
    nodes = vcount(g), edges = ecount(g), components = components(g)$no,
    modularity = modularity(comm), communities = length(sizes),
    largest_community = sizes[1], stringsAsFactors = FALSE
  )
}))
write.table(module_rows, file.path(out_dir, "network_structure_by_threshold.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("disease_gene_universe\t", length(disease_genes)),
  paste0("ppi_source\t", ppi_path),
  paste0("thresholds\t700,900"),
  paste0("network_policy\tSTRING physical links induced on current study-adjusted DEG universe"),
  paste0("text_mining_comparison\tNot performed in this run; physical-link thresholds were used to avoid text-mining inflation"),
  paste0("interpretation\tCentrality stability supports robust network prioritization but does not establish direct biochemical interaction")
)
writeLines(summary_lines, file.path(out_dir, "robust_network_summary.tsv"))
message("Completed. Outputs written to: ", out_dir)
