options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
qc_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
out_dir <- file.path(root, "results", "reanalysis", "gbm_subtype_state_scoring")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Biobase)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(ggplot2)
})

load(file.path(qc_dir, "rma_expression_set.RData"))
expr <- exprs(norm_eset)
pheno <- pData(norm_eset)
pheno$file_name <- rownames(pheno)
pheno$condition <- factor(pheno$condition, levels = c("healthy", "patient"))
pheno$study <- factor(pheno$study)

symbols <- unname(mapIds(hgu133plus2.db, keys = rownames(expr),
                         keytype = "PROBEID", column = "SYMBOL",
                         multiVals = "first"))
valid <- !is.na(symbols) & symbols != ""
expr <- expr[valid, , drop = FALSE]
symbols <- symbols[valid]
probe_var <- apply(expr, 1, var, na.rm = TRUE)
representative <- unlist(lapply(split(seq_along(symbols), symbols), function(idx) {
  idx[which.max(probe_var[idx])]
}), use.names = FALSE)
gene_expr <- expr[representative, , drop = FALSE]
rownames(gene_expr) <- symbols[representative]

state_sets <- list(
  classical = c("EGFR", "NES", "SOX9", "NOTCH1", "CDK6", "PDPN"),
  proneural = c("OLIG2", "SOX2", "ASCL1", "PDGFRA", "DLL3", "NKX2-2", "BCAN", "CSPG4"),
  mesenchymal = c("CHI3L1", "CD44", "VIM", "FN1", "TGFBI", "CCL2", "SERPINE1", "RELB", "STAT3", "MMP2", "MMP9"),
  proliferative = c("MKI67", "TOP2A", "BUB1", "AURKA", "CENPF", "UBE2C", "CCNB1", "CDK1"),
  hypoxia = c("HIF1A", "VEGFA", "CA9", "LDHA", "SLC2A1", "ADM", "BNIP3"),
  stemness = c("SOX2", "PROM1", "NES", "OLIG2", "CD44", "L1CAM", "KLF4"),
  invasion = c("MMP2", "MMP9", "FN1", "ITGB1", "PLAU", "PLAUR", "CXCR4", "TGFBI", "SERPINE1"),
  angiogenesis = c("VEGFA", "ANGPT2", "KDR", "FLT1", "EMCN", "PECAM1", "VWF", "PGF")
)

score_set <- function(genes) {
  present <- intersect(genes, rownames(gene_expr))
  if (length(present) < 2) return(rep(NA_real_, ncol(gene_expr)))
  z <- t(scale(t(gene_expr[present, , drop = FALSE])))
  colMeans(z, na.rm = TRUE)
}

scores <- data.frame(file_name = colnames(gene_expr),
                     condition = pheno$condition,
                     study = pheno$study,
                     stringsAsFactors = FALSE)
coverage <- data.frame()
for (label in names(state_sets)) {
  present <- intersect(state_sets[[label]], rownames(gene_expr))
  scores[[label]] <- score_set(state_sets[[label]])
  coverage <- rbind(coverage, data.frame(
    state = label,
    requested_markers = length(state_sets[[label]]),
    observed_markers = length(present),
    observed_marker_genes = paste(present, collapse = ";"),
    stringsAsFactors = FALSE
  ))
}

ecm_genes <- intersect(c("MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1",
                         "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"),
                       rownames(gene_expr))
ecm_z <- t(scale(t(gene_expr[ecm_genes, , drop = FALSE])))
scores$ecm_mmp2_signature <- colMeans(ecm_z, na.rm = TRUE)

write.table(scores, file.path(out_dir, "sample_state_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(coverage, file.path(out_dir, "state_marker_coverage.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

mixed_names <- c("gse108474", "gse50161")
mixed_idx <- scores$study %in% mixed_names
comparison <- do.call(rbind, lapply(c(names(state_sets), "ecm_mmp2_signature"), function(label) {
  dat <- data.frame(value = scores[[label]][mixed_idx],
                    condition = droplevels(scores$condition[mixed_idx]),
                    study = droplevels(scores$study[mixed_idx]))
  fit <- lm(value ~ condition + study, data = dat)
  co <- summary(fit)$coefficients
  data.frame(
    score = label,
    n_arrays = nrow(dat),
    adjusted_patient_minus_healthy = unname(co["conditionpatient", "Estimate"]),
    adjusted_p = unname(co["conditionpatient", "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}))
comparison$fdr <- p.adjust(comparison$adjusted_p, method = "BH")
write.table(comparison, file.path(out_dir, "mixed_study_adjusted_state_comparison.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

patient_dat <- scores[scores$condition == "patient", , drop = FALSE]
association <- do.call(rbind, lapply(names(state_sets), function(label) {
  state_resid <- residuals(lm(patient_dat[[label]] ~ patient_dat$study))
  ecm_resid <- residuals(lm(patient_dat$ecm_mmp2_signature ~ patient_dat$study))
  ct <- cor.test(state_resid, ecm_resid, method = "spearman", exact = FALSE)
  data.frame(
    state = label,
    n_patient = nrow(patient_dat),
    study_adjusted_spearman_ecm = unname(ct$estimate),
    study_adjusted_p = ct$p.value,
    stringsAsFactors = FALSE
  )
}))
association$fdr <- p.adjust(association$study_adjusted_p, method = "BH")
write.table(association, file.path(out_dir, "patient_study_adjusted_state_ecm_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

long <- rbind(
  data.frame(score = "ecm_mmp2_signature", value = scores$ecm_mmp2_signature,
             condition = scores$condition),
  do.call(rbind, lapply(names(state_sets), function(label) {
    data.frame(score = label, value = scores[[label]], condition = scores$condition)
  }))
)
p <- ggplot(long, aes(condition, value, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 0.45, alpha = 0.35) +
  facet_wrap(~score, scales = "free_y") +
  theme_bw(base_size = 10) + theme(legend.position = "none") +
  labs(title = "GBM subtype and biological-state scores",
       x = NULL, y = "Within-gene standardized state score")
ggsave(file.path(out_dir, "state_scores_by_condition.png"), p,
       width = 12, height = 9, dpi = 180)

summary_lines <- c(
  paste0("arrays\t", ncol(gene_expr)),
  paste0("mapped_genes\t", nrow(gene_expr)),
  paste0("mixed_study_comparison\t", paste(mixed_names, collapse = ",")),
  paste0("patient_association\tScores were residualized for study before Spearman correlation"),
  paste0("interpretation\tMarker-based subtype/state scores; not a formal classifier or single-cell annotation")
)
writeLines(summary_lines, file.path(out_dir, "subtype_state_analysis_summary.tsv"))
message("Completed. Outputs written to: ", out_dir)
