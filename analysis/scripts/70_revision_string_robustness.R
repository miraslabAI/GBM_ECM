options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(igraph)
})

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
raw_dir <- file.path(Sys.getenv("GBM_ECM_EXTERNAL_ROOT", unset = getwd()), "data/raw/string")
out <- file.path(root, "results/major_revision/network")
release <- "v12.0"
thresholds <- c(400L, 700L, 900L)
top_sizes <- c(20L, 50L, 100L)

read_edges <- function(path, protein_to_gene, selected, functional) {
  connection <- gzfile(path, "rt")
  on.exit(close(connection))
  header <- strsplit(readLines(connection, n = 1L), " ", fixed = TRUE)[[1]]
  stopifnot(all(c("protein1", "protein2", "combined_score") %in% header))
  evidence <- setdiff(header, c("protein1", "protein2", "combined_score", "homology",
                               "textmining", "textmining_transferred"))
  if (functional && length(evidence) == 0L) stop("Functional evidence columns are unavailable.")
  columns <- c("protein1", "protein2", "combined_score", if (functional) evidence)
  blocks <- list()
  repeat {
    lines <- readLines(connection, n = 200000L)
    if (!length(lines)) break
    chunk <- fread(text = paste(lines, collapse = "\n"), sep = " ", header = FALSE,
                   select = match(columns, header), showProgress = FALSE)
    setnames(chunk, columns)
    chunk <- chunk[combined_score >= min(thresholds)]
    x <- unname(protein_to_gene[chunk$protein1])
    y <- unname(protein_to_gene[chunk$protein2])
    keep <- !is.na(x) & !is.na(y) & x != y & (x %chin% selected | y %chin% selected)
    chunk <- chunk[keep]
    source <- if (functional) rowSums(chunk[, ..evidence] > 0) > 0 else rep(TRUE, nrow(chunk))
    blocks[[length(blocks) + 1L]] <- data.table(
      a = pmin(x[keep], y[keep]), b = pmax(x[keep], y[keep]),
      combined_score = chunk$combined_score, has_nontext_evidence = source)
  }
  edges <- rbindlist(blocks)
  if (!nrow(edges)) stop("No eligible STRING edges in ", path)
  edges[, .(score = max(combined_score),
             score_with_nontext_support = if (any(has_nontext_evidence)) {
               max(combined_score[has_nontext_evidence])
             } else 0L), by = .(a, b)]
}

network_stats <- function(edges, selected, network, cutoff) {
  eligible <- if (network == "functional_nontext_supported") {
    edges[score_with_nontext_support >= cutoff]
  } else edges[score >= cutoff]
  global <- table(c(eligible$a, eligible$b))
  inside <- eligible[a %chin% selected & b %chin% selected, .(a, b)]
  graph <- graph_from_data_frame(inside, directed = FALSE, vertices = data.frame(name = selected))
  central <- data.table(gene = V(graph)$name, degree = as.integer(degree(graph)),
                        harmonic = as.numeric(harmonic_centrality(graph, normalized = TRUE)),
                        betweenness = as.numeric(betweenness(graph, directed = FALSE, normalized = TRUE)))
  central[, global_degree := as.integer(global[gene])]
  central[is.na(global_degree), global_degree := 0L]
  stopifnot(all(central$degree <= central$global_degree))
  central[, c("network", "cutoff") := .(network, cutoff)]
  central[, degree_rank := frank(-degree, ties.method = "average")]
  list(
    central = central,
    size = data.table(network = network, cutoff = cutoff, n_genes = vcount(graph),
                      n_connected = sum(central$degree > 0), n_isolates = sum(central$degree == 0),
                      n_edges = ecount(graph), n_components = components(graph)$no)
  )
}

rank_comparison <- function(a, b) {
  paired <- merge(a[, .(gene, degree, harmonic, betweenness)],
                  b[, .(gene, degree, harmonic, betweenness)], by = "gene", suffixes = c("_a", "_b"))
  rows <- list()
  for (scope in c("all_mapped_genes", "connected_in_both")) {
    x <- if (scope == "connected_in_both") paired[degree_a > 0 & degree_b > 0] else paired
    for (metric in c("degree", "harmonic", "betweenness")) {
      va <- x[[paste0(metric, "_a")]]
      vb <- x[[paste0(metric, "_b")]]
      rho <- if (length(va) > 2L && sd(va) > 0 && sd(vb) > 0) cor(va, vb, method = "spearman") else NA_real_
      a_order <- order(-va, x$gene)
      b_order <- order(-vb, x$gene)
      for (k in top_sizes) {
        ga <- head(x$gene[a_order[x$degree_a[a_order] > 0]], k)
        gb <- head(x$gene[b_order[x$degree_b[b_order] > 0]], k)
        jaccard <- if (min(length(ga), length(gb)) == k) length(intersect(ga, gb)) / length(union(ga, gb)) else NA_real_
        rows[[length(rows) + 1L]] <- data.table(scope = scope, metric = metric, top_k = k,
                                               n_genes = nrow(x), spearman = rho, jaccard = jaccard)
      }
    }
  }
  rbindlist(rows)
}

main <- function() {
  deg <- fread(file.path(root, "results/major_revision/array/control_series_gene_results.tsv"))
  stopifnot(!anyDuplicated(deg$gene))
  genes <- deg[gene_fdr < .05 & abs(logFC) >= 1, gene]
  stopifnot(length(genes) == 2154L)
  focal <- fread(file.path(root, "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"))$gene
  proteins <- fread(file.path(raw_dir, paste0("9606.protein.info.", release, ".txt.gz")))
  stopifnot(!anyDuplicated(proteins[[1]]))
  mapping <- setNames(proteins$preferred_name, proteins[[1]])
  selected <- sort(intersect(genes, mapping))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  physical <- read_edges(file.path(raw_dir, paste0("9606.protein.physical.links.", release, ".txt.gz")),
                         mapping, selected, FALSE)
  message("Processed STRING physical links.")
  functional <- read_edges(file.path(raw_dir, paste0("9606.protein.links.full.", release, ".txt.gz")),
                           mapping, selected, TRUE)
  message("Processed STRING functional links.")
  grid <- CJ(network = c("physical", "functional", "functional_nontext_supported"), cutoff = thresholds)
  graphs <- lapply(seq_len(nrow(grid)), function(i) {
    network <- grid$network[i]
    edges <- if (network == "physical") physical else functional
    message("Ranking ", network, " at ", grid$cutoff[i])
    network_stats(edges, selected, network, grid$cutoff[i])
  })
  combinations <- combn(seq_len(nrow(grid)), 2, simplify = FALSE)
  comparison <- rbindlist(lapply(combinations, function(ij) {
    a <- graphs[[ij[1L]]]$central
    b <- graphs[[ij[2L]]]$central
    rank_comparison(a, b)[, ':='(network_a = a$network[1L], cutoff_a = a$cutoff[1L],
                                network_b = b$network[1L], cutoff_b = b$cutoff[1L])]
  }))
  central <- rbindlist(lapply(graphs, '[[', "central"))
  focus <- central[gene %chin% focal]
  focus[, induced_degree_percentile_global_degree_peers := vapply(seq_len(.N), function(i) {
    candidates <- central[network == focus$network[i] & cutoff == focus$cutoff[i] & gene != focus$gene[i]]
    peers <- head(candidates[order(abs(candidates$global_degree - focus$global_degree[i]), candidates$gene)], 50L)
    100 * (mean(peers$degree < focus$degree[i]) + .5 * mean(peers$degree == focus$degree[i]))
  }, numeric(1))]
  membership <- data.table(gene = unique(c(genes, focal, "CASP3", "CXCL8")))
  membership[, ':='(limma_selected = gene %chin% genes, mapped_STRING = gene %chin% unname(mapping),
                    ECM12_member = gene %chin% focal)]
  size <- rbindlist(lapply(graphs, '[[', "size"))
  fwrite(size, file.path(out, "string_network_sizes.tsv"), sep = "\t")
  fwrite(membership, file.path(out, "string_gene_membership.tsv"), sep = "\t")
  fwrite(central, file.path(out, "string_centrality.tsv"), sep = "\t")
  fwrite(comparison, file.path(out, "string_rank_robustness.tsv"), sep = "\t")
  fwrite(focus, file.path(out, "string_ecm12_context.tsv"), sep = "\t")
  writeLines(c("STRING Homo sapiens v12.0. Undirected unique gene pairs mapped by preferred name.",
               "Induced genes: study-adjusted, two control-bearing series, representative probe, gene FDR < 0.05 and absolute log2 fold change >= 1.",
               "All mapped isolates retained. Global degrees include all named human STRING partners at the same cutoff.",
               "Functional nontext-supported sensitivity requires at least one nontext functional channel other than homology; it uses the original combined score.",
               "Top-k ties use the gene symbol; Spearman uses average ranks.", 
               "Global-degree peers are the 50 nearest other mapped discovery genes. Percentiles are descriptive."),
             file.path(out, "string_methods.txt"))
  print(size)
}

if (sys.nframe() == 0L) main()
