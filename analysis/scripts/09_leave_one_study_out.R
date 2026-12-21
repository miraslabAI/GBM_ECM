options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
qc_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
out_dir <- file.path(root, "results", "reanalysis", "leave_one_study_out")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(data.table)
})

load(file.path(qc_dir, "rma_expression_set.RData"))
pheno_all <- pData(norm_eset)
pheno_all$condition <- factor(pheno_all$condition, levels = c("healthy", "patient"))
pheno_all$study <- factor(pheno_all$study)
expr_all <- exprs(norm_eset)

focus_genes <- c("MMP2", "MMP9", "COL1A1", "COL1A2", "COL3A1", "COL4A1",
                 "COL4A2", "FN1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1",
                 "ITGA5", "ITGB1", "EGFR", "PDGFRA", "OLIG2", "SOX2")

all_summaries <- list()
all_focus <- list()

for (held_out in levels(pheno_all$study)) {
  keep <- pheno_all$study != held_out
  pheno <- droplevels(pheno_all[keep, , drop = FALSE])
  expr <- expr_all[, keep, drop = FALSE]

  if (length(unique(pheno$condition)) < 2) next

  design <- model.matrix(~ 0 + condition + study, data = pheno)
  colnames(design) <- make.names(colnames(design))
  fit <- lmFit(expr, design)
  cont <- makeContrasts(conditionpatient - conditionhealthy, levels = design)
  fit2 <- eBayes(contrasts.fit(fit, cont), robust = TRUE)
  tt <- topTable(fit2, number = Inf, sort.by = "P", adjust.method = "BH")
  tt$probe_id <- rownames(tt)
  tt$SYMBOL <- unname(mapIds(hgu133plus2.db, keys = tt$probe_id,
                             keytype = "PROBEID", column = "SYMBOL",
                             multiVals = "first"))
  tt$GENENAME <- unname(mapIds(hgu133plus2.db, keys = tt$probe_id,
                               keytype = "PROBEID", column = "GENENAME",
                               multiVals = "first"))
  tt <- tt[, c("probe_id", "SYMBOL", "GENENAME", setdiff(names(tt),
                                                           c("probe_id", "SYMBOL", "GENENAME")))]

  tag <- paste0("held_out_", held_out)
  write.table(tt[seq_len(min(1000, nrow(tt))), ],
              file.path(out_dir, paste0(tag, "_top1000.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)

  sig <- subset(tt, adj.P.Val < 0.05 & abs(logFC) >= 1)
  all_summaries[[held_out]] <- data.frame(
    held_out = held_out,
    arrays_remaining = ncol(expr),
    significant = nrow(sig),
    up_in_patient = sum(sig$logFC >= 1),
    down_in_patient = sum(sig$logFC <= -1),
    stringsAsFactors = FALSE
  )

  focus <- tt[tt$SYMBOL %in% focus_genes,
              c("probe_id", "SYMBOL", "logFC", "P.Value", "adj.P.Val")]
  focus$held_out <- held_out
  all_focus[[held_out]] <- focus
}

write.table(do.call(rbind, all_summaries),
            file.path(out_dir, "leave_one_study_out_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, all_focus),
            file.path(out_dir, "focus_gene_results.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("Completed. Outputs written to: ", out_dir)
