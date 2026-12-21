options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(fgsea)
})

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
array <- file.path(root, "results/major_revision/array")
out <- file.path(root, "results/major_revision/focused_revision")
primary <- fread(file.path(array, "control_series_gene_results.tsv"))
other <- fread(file.path(array, "deduplicated_histology_all_probes.tsv"))
old <- fread(file.path(array, "ranked_gsea_curated_panel.tsv"))
idx <- match(primary$probe_id, other$probe_id)
stopifnot(nrow(primary) == 20825L, !anyDuplicated(primary$gene), !anyNA(idx),
          all(primary$gene == other$gene[idx]), all(is.finite(other$t[idx])))
stats <- setNames(other$t[idx], primary$gene)
sources <- list.files(file.path(root, "data/external/major_revision"),
                      pattern = "^(NABA|HALLMARK|KEGG|REACTOME).*[.]gmt$", full.names = TRUE)
sets <- do.call(c, lapply(sources, gmtPathways))
stopifnot(length(sets) > 0L, !anyDuplicated(names(sets)))
set.seed(8501)
gsea <- fgseaMultilevel(sets, stats, minSize = 10, maxSize = 1000, nproc = 1, eps = 0)
gsea[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = character(1))]
stopifnot(setequal(old$pathway, gsea$pathway))
comparison <- merge(old[, .(pathway, NES_primary = NES, BH_primary = padj)],
                    gsea[, .(pathway, NES_deduplicated = NES, BH_deduplicated = padj)], by = "pathway")
comparison[, same_direction := sign(NES_primary) == sign(NES_deduplicated)]
fwrite(gsea, file.path(out, "deduplicated_ranked_gsea.tsv"), sep = "\t")
fwrite(comparison, file.path(out, "deduplicated_vs_primary_gsea.tsv"), sep = "\t")
cat("Same NES direction:", sum(comparison$same_direction), "of", nrow(comparison), "\n")
print(comparison)
