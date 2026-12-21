options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
qc_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
out_dir <- file.path(root, "results", "reanalysis", "cohort_sensitivity_meta")
audit_dir <- file.path(root, "analysis", "audit")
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

metrics <- fread(file.path(qc_dir, "sample_expression_metrics.tsv"),
                data.table = FALSE)
pca_df <- fread(file.path(qc_dir, "pca_coordinates.tsv"), data.table = FALSE)

pheno <- pheno[match(colnames(expr), pheno$file_name), , drop = FALSE]
metrics <- metrics[match(colnames(expr), metrics$file_name), , drop = FALSE]
pca_df <- pca_df[match(colnames(expr), pca_df$file_name), , drop = FALSE]
if (anyNA(pheno$file_name) || anyNA(metrics$file_name) || anyNA(pca_df$file_name)) {
  stop("Sample matching failed between expression data, phenotype, metrics, or PCA files")
}

# Objective QC flags are generated for sensitivity analysis only. They do not
# automatically remove samples from the primary analysis.
robust_z <- function(x) {
  s <- mad(x, constant = 1.4826, na.rm = TRUE)
  if (!is.finite(s) || s == 0) return(rep(0, length(x)))
  (x - median(x, na.rm = TRUE)) / s
}

group_robust_z <- function(x, groups) {
  out <- rep(NA_real_, length(x))
  for (g in unique(groups)) {
    idx <- which(groups == g)
    out[idx] <- robust_z(x[idx])
  }
  out
}

# QC metrics are standardized within study-condition strata so that a study-wide
# shift is not incorrectly classified as an array-level outlier.
qc_group <- interaction(pheno$study, pheno$condition, drop = TRUE)
metrics$robust_z_median <- group_robust_z(metrics$median_log2, qc_group)
metrics$robust_z_iqr <- group_robust_z(metrics$iqr_log2, qc_group)
metrics$robust_z_sd <- group_robust_z(metrics$sd_log2, qc_group)

pc_mat <- as.matrix(pca_df[, intersect(paste0("PC", 1:5), names(pca_df)), drop = FALSE])
pc_distance <- rep(NA_real_, nrow(pc_mat))
for (g in unique(qc_group)) {
  idx <- which(qc_group == g)
  if (length(idx) >= 5) {
    pc_scaled_group <- scale(pc_mat[idx, , drop = FALSE])
    pc_distance[idx] <- sqrt(rowSums(pc_scaled_group^2))
  }
}

qc_flags <- data.frame(
  file_name = metrics$file_name,
  condition = pheno$condition,
  study = pheno$study,
  median_log2 = metrics$median_log2,
  iqr_log2 = metrics$iqr_log2,
  sd_log2 = metrics$sd_log2,
  robust_z_median = metrics$robust_z_median,
  robust_z_iqr = metrics$robust_z_iqr,
  robust_z_sd = metrics$robust_z_sd,
  pc_distance_5d = pc_distance,
  flag_expression_metric = abs(metrics$robust_z_median) > 4 |
    abs(metrics$robust_z_iqr) > 4 | abs(metrics$robust_z_sd) > 4,
  flag_pca_distance = !is.na(pc_distance) & pc_distance > 5,
  stringsAsFactors = FALSE
)
qc_flags$objective_qc_flag <- qc_flags$flag_expression_metric | qc_flags$flag_pca_distance
write.table(qc_flags, file.path(out_dir, "objective_qc_candidate_flags.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

cohort_summary <- as.data.frame(table(pheno$study, pheno$condition))
names(cohort_summary) <- c("study", "condition", "n_complete_cohort")
cohort_summary$n_objective_qc_filtered <- mapply(function(study, condition) {
  sum(pheno$study == study & pheno$condition == condition & !qc_flags$objective_qc_flag)
}, cohort_summary$study, cohort_summary$condition)
write.table(cohort_summary, file.path(out_dir, "cohort_reconciliation.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

run_adjusted_de <- function(expr_mat, pdata, label) {
  pdata$condition <- factor(pdata$condition, levels = c("healthy", "patient"))
  pdata$study <- factor(pdata$study)
  if (nlevels(droplevels(pdata$condition)) < 2) return(NULL)
  design <- model.matrix(~ 0 + condition + study, data = pdata)
  colnames(design) <- make.names(colnames(design))
  if (!all(c("conditionhealthy", "conditionpatient") %in% colnames(design))) {
    return(NULL)
  }
  fit <- eBayes(contrasts.fit(lmFit(expr_mat, design),
                              makeContrasts(conditionpatient - conditionhealthy,
                                            levels = design)), robust = TRUE)
  tt <- topTable(fit, number = Inf, sort.by = "none", adjust.method = "BH")
  tt$probe_id <- rownames(tt)
  tt$analysis <- label
  tt$SYMBOL <- unname(mapIds(hgu133plus2.db, keys = tt$probe_id,
                             keytype = "PROBEID", column = "SYMBOL",
                             multiVals = "first"))
  tt
}

full_de <- run_adjusted_de(expr, pheno, "complete_cohort")
keep <- !qc_flags$objective_qc_flag
filtered_de <- run_adjusted_de(expr[, keep, drop = FALSE], pheno[keep, , drop = FALSE],
                                "objective_qc_filtered")

if (is.null(full_de) || is.null(filtered_de)) stop("Sensitivity DE model could not be fitted")
sensitivity <- merge(
  full_de[, c("probe_id", "SYMBOL", "logFC", "P.Value", "adj.P.Val")],
  filtered_de[, c("probe_id", "logFC", "P.Value", "adj.P.Val")],
  by = "probe_id", suffixes = c("_complete", "_filtered")
)
write.table(sensitivity, file.path(out_dir, "complete_vs_qc_filtered_de.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

mixed_studies <- names(which(table(pheno$study, pheno$condition)[, "healthy"] > 0 &
                             table(pheno$study, pheno$condition)[, "patient"] > 0))

study_effects <- list()
for (study in mixed_studies) {
  idx <- pheno$study == study
  pdata <- droplevels(pheno[idx, , drop = FALSE])
  design <- model.matrix(~ 0 + condition, data = pdata)
  colnames(design) <- make.names(colnames(design))
  fit <- eBayes(contrasts.fit(lmFit(expr[, idx, drop = FALSE], design),
                              makeContrasts(conditionpatient - conditionhealthy,
                                            levels = design)), robust = TRUE)
  beta <- fit$coefficients[, 1]
  se <- fit$stdev.unscaled[, 1] * sqrt(fit$s2.post)
  study_effects[[study]] <- data.frame(
    probe_id = rownames(expr), study = study, estimate = beta,
    standard_error = se, stringsAsFactors = FALSE
  )
}

effects <- do.call(rbind, study_effects)
effect_split <- split(effects, effects$probe_id)
meta_rows <- lapply(effect_split, function(z) {
  w <- 1 / (z$standard_error^2)
  beta <- sum(w * z$estimate) / sum(w)
  se <- sqrt(1 / sum(w))
  q <- sum(w * (z$estimate - beta)^2)
  df <- nrow(z) - 1
  data.frame(
    probe_id = z$probe_id[1],
    n_studies = nrow(z),
    fixed_effect_logFC = beta,
    fixed_effect_se = se,
    fixed_effect_p = 2 * pnorm(-abs(beta / se)),
    heterogeneity_Q = q,
    heterogeneity_df = df,
    heterogeneity_p = ifelse(df > 0, pchisq(q, df = df, lower.tail = FALSE), NA_real_),
    I2_percent = ifelse(q > 0, max(0, (q - df) / q) * 100, 0),
    stringsAsFactors = FALSE
  )
})
meta <- do.call(rbind, meta_rows)
meta$FDR <- p.adjust(meta$fixed_effect_p, method = "BH")
meta$SYMBOL <- unname(mapIds(hgu133plus2.db, keys = meta$probe_id,
                             keytype = "PROBEID", column = "SYMBOL",
                             multiVals = "first"))
meta <- meta[, c("probe_id", "SYMBOL", setdiff(names(meta), c("probe_id", "SYMBOL")))]
write.table(meta, file.path(out_dir, "study_level_fixed_effect_meta_analysis.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

focus_genes <- c("MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1", "SPP1",
                 "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1")
focus <- meta[meta$SYMBOL %in% focus_genes, , drop = FALSE]
focus <- focus[order(match(focus$SYMBOL, focus_genes), focus$FDR), , drop = FALSE]
write.table(focus, file.path(out_dir, "focus_gene_meta_analysis.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

summary_lines <- c(
  paste0("complete_arrays\t", ncol(expr)),
  paste0("objective_qc_flagged_arrays\t", sum(qc_flags$objective_qc_flag)),
  paste0("filtered_arrays\t", sum(keep)),
  paste0("mixed_case_studies_in_meta_analysis\t", paste(mixed_studies, collapse = ",")),
  paste0("meta_analysis_model\tfixed_effect_inverse_variance"),
  paste0("meta_analysis_note\tOnly studies containing both conditions were included"),
  paste0("qc_note\tFlags are sensitivity candidates, standardized within study-condition strata, and were not used to alter the primary complete-cohort analysis")
)
writeLines(summary_lines, file.path(out_dir, "phase1_summary.tsv"))

p <- ggplot(qc_flags, aes(pc_distance_5d, fill = objective_qc_flag)) +
  geom_histogram(bins = 30, color = "white") +
  theme_bw(base_size = 11) +
  labs(title = "Objective QC candidate flags",
       x = "Euclidean distance in standardized first five PCs", y = "Arrays")
ggsave(file.path(out_dir, "objective_qc_pc_distance.png"), p,
       width = 7, height = 5, dpi = 180)

message("Completed. Outputs written to: ", out_dir)
