options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
qc_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
out_dir <- file.path(root, "results", "reanalysis", "microenvironment_marker_scoring")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(data.table)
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

# One representative probe per gene: highest variance across all arrays.
probe_var <- apply(expr, 1, var, na.rm = TRUE)
representative <- unlist(lapply(split(seq_along(symbols), symbols), function(idx) {
  idx[which.max(probe_var[idx])]
}), use.names = FALSE)
gene_expr <- expr[representative, , drop = FALSE]
rownames(gene_expr) <- symbols[representative]

marker_sets <- list(
  astrocyte = c("GFAP", "AQP4", "SLC1A3", "ALDH1L1", "SOX9", "GJA1"),
  neuron = c("SNAP25", "SYT1", "RBFOX3", "NEFL", "TUBB3", "MAP2"),
  endothelial = c("PECAM1", "VWF", "EMCN", "KDR", "ENG", "CLDN5", "RAMP2"),
  macrophage_microglia = c("AIF1", "C1QA", "C1QB", "C1QC", "C3", "TYROBP", "CSF1R", "PTPRC"),
  oligodendrocyte = c("MBP", "PLP1", "OLIG1", "OLIG2", "MAG", "MOBP", "CLDN11"),
  tumor_like_mesenchymal = c("VIM", "FN1", "COL1A1", "COL3A1", "SPARC", "SPP1", "CHI3L1", "MMP2", "MMP9"),
  mesenchymal_state = c("CCL2", "CXCL8", "TGFB1", "SERPINE1", "CD44", "RELB", "STAT3", "TGFBI")
)

score_one_set <- function(genes, label) {
  present <- intersect(genes, rownames(gene_expr))
  if (length(present) < 2) {
    return(list(score = rep(NA_real_, ncol(gene_expr)), present = present))
  }
  z <- t(scale(t(gene_expr[present, , drop = FALSE])))
  list(score = colMeans(z, na.rm = TRUE), present = present)
}

scores <- data.frame(file_name = colnames(gene_expr),
                     condition = pheno$condition,
                     study = pheno$study,
                     stringsAsFactors = FALSE)
coverage <- data.frame()
for (label in names(marker_sets)) {
  result <- score_one_set(marker_sets[[label]], label)
  scores[[label]] <- result$score
  coverage <- rbind(coverage, data.frame(
    score = label,
    requested_markers = length(marker_sets[[label]]),
    observed_markers = length(result$present),
    observed_marker_genes = paste(result$present, collapse = ";"),
    stringsAsFactors = FALSE
  ))
}

ecm_genes <- intersect(c("MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1",
                         "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1"),
                       rownames(gene_expr))
ecm_z <- t(scale(t(gene_expr[ecm_genes, , drop = FALSE])))
scores$ecm_mmp2_signature <- colMeans(ecm_z, na.rm = TRUE)
for (gene in intersect(c("MMP2", "FN1", "MMP9", "CXCL8"), rownames(gene_expr))) {
  scores[[paste0("expression_", gene)]] <- as.numeric(gene_expr[gene, ])
}

write.table(scores, file.path(out_dir, "sample_marker_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(coverage, file.path(out_dir, "marker_coverage.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

group_summary <- do.call(rbind, lapply(names(marker_sets), function(label) {
  x <- scores[[label]]
  patient <- x[scores$condition == "patient"]
  healthy <- x[scores$condition == "healthy"]
  wt <- wilcox.test(patient, healthy, exact = FALSE)
  data.frame(
    score = label,
    n_patient = length(patient), n_healthy = length(healthy),
    mean_patient = mean(patient, na.rm = TRUE),
    mean_healthy = mean(healthy, na.rm = TRUE),
    mean_difference_patient_minus_healthy = mean(patient, na.rm = TRUE) - mean(healthy, na.rm = TRUE),
    wilcoxon_p = wt$p.value,
    stringsAsFactors = FALSE
  )
}))
group_summary$fdr <- p.adjust(group_summary$wilcoxon_p, method = "BH")
write.table(group_summary, file.path(out_dir, "group_comparison_marker_scores.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Study-adjusted group comparison is restricted to datasets containing both
# conditions. Patient-only studies are excluded from this inferential contrast.
mixed_study_names <- c("gse108474", "gse50161")
mixed_idx <- scores$study %in% mixed_study_names
adjusted_group <- do.call(rbind, lapply(c(names(marker_sets), "ecm_mmp2_signature"), function(label) {
  dat <- data.frame(value = scores[[label]][mixed_idx],
                    condition = droplevels(scores$condition[mixed_idx]),
                    study = droplevels(scores$study[mixed_idx]))
  fit <- lm(value ~ condition + study, data = dat)
  co <- summary(fit)$coefficients
  term <- "conditionpatient"
  data.frame(
    score = label,
    n_arrays = nrow(dat),
    n_patient = sum(dat$condition == "patient"),
    n_healthy = sum(dat$condition == "healthy"),
    adjusted_patient_minus_healthy = unname(co[term, "Estimate"]),
    adjusted_p = unname(co[term, "Pr(>|t|)"]),
    stringsAsFactors = FALSE
  )
}))
adjusted_group$fdr <- p.adjust(adjusted_group$adjusted_p, method = "BH")
write.table(adjusted_group,
            file.path(out_dir, "mixed_study_adjusted_group_comparison.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

patient <- scores$condition == "patient"
association_rows <- do.call(rbind, lapply(names(marker_sets), function(label) {
  data.frame(
    score = label,
    cor_ecm_signature = unname(cor(scores[[label]][patient], scores$ecm_mmp2_signature[patient],
                                   method = "spearman", use = "complete.obs")),
    cor_mmp2 = if ("expression_MMP2" %in% names(scores)) unname(cor(scores[[label]][patient], scores$expression_MMP2[patient], method = "spearman", use = "complete.obs")) else NA,
    cor_fn1 = if ("expression_FN1" %in% names(scores)) unname(cor(scores[[label]][patient], scores$expression_FN1[patient], method = "spearman", use = "complete.obs")) else NA,
    cor_cxcl8 = if ("expression_CXCL8" %in% names(scores)) unname(cor(scores[[label]][patient], scores$expression_CXCL8[patient], method = "spearman", use = "complete.obs")) else NA,
    stringsAsFactors = FALSE
  )
}))
write.table(association_rows, file.path(out_dir, "patient_ecm_microenvironment_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# Patient-only correlations are residualized for study to reduce confounding
# from the two patient-only accessions.
patient_dat <- scores[scores$condition == "patient", , drop = FALSE]
adjusted_associations <- do.call(rbind, lapply(names(marker_sets), function(label) {
  marker_resid <- residuals(lm(patient_dat[[label]] ~ patient_dat$study))
  ecm_resid <- residuals(lm(patient_dat$ecm_mmp2_signature ~ patient_dat$study))
  ct <- cor.test(marker_resid, ecm_resid, method = "spearman", exact = FALSE)
  data.frame(
    score = label,
    n_patient = nrow(patient_dat),
    study_adjusted_spearman_ecm = unname(ct$estimate),
    study_adjusted_p = ct$p.value,
    stringsAsFactors = FALSE
  )
}))
adjusted_associations$fdr <- p.adjust(adjusted_associations$study_adjusted_p, method = "BH")
write.table(adjusted_associations,
            file.path(out_dir, "patient_study_adjusted_ecm_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

long <- rbind(
  data.frame(score = "ecm_mmp2_signature", value = scores$ecm_mmp2_signature,
             condition = scores$condition),
  do.call(rbind, lapply(names(marker_sets), function(label) {
    data.frame(score = label, value = scores[[label]], condition = scores$condition)
  }))
)
p <- ggplot(long, aes(condition, value, fill = condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.75) +
  geom_jitter(width = 0.12, size = 0.45, alpha = 0.35) +
  facet_wrap(~score, scales = "free_y") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none") +
  labs(title = "Marker-based cell-type and biological-state scores",
       x = NULL, y = "Within-gene standardized marker score")
ggsave(file.path(out_dir, "marker_scores_by_condition.png"), p,
       width = 12, height = 8, dpi = 180)

summary_lines <- c(
  paste0("arrays\t", ncol(gene_expr)),
  paste0("mapped_genes\t", nrow(gene_expr)),
  paste0("patient_arrays\t", sum(scores$condition == "patient")),
  paste0("healthy_arrays\t", sum(scores$condition == "healthy")),
  paste0("mixed_study_group_comparison\t", paste(mixed_study_names, collapse = ",")),
  paste0("interpretation\tMarker-based relative abundance/state scores; not definitive cell-type deconvolution"),
  paste0("primary_question\tWhether ECM/MMP signal is associated with tumor-like mesenchymal or microenvironment marker programs")
)
writeLines(summary_lines, file.path(out_dir, "microenvironment_analysis_summary.tsv"))
message("Completed. Outputs written to: ", out_dir)
