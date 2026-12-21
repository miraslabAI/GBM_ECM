options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
qc_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
out_dir <- file.path(root, "results", "reanalysis", "study_adjusted_de")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(Biobase)
  library(limma)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(ggplot2)
  library(data.table)
})

load(file.path(qc_dir, "rma_expression_set.RData"))
pheno <- pData(norm_eset)
pheno$condition <- factor(pheno$condition, levels = c("healthy", "patient"))
pheno$study <- factor(pheno$study)

design <- model.matrix(~ 0 + condition + study, data = pheno)
colnames(design) <- make.names(colnames(design))
if (!all(c("conditionhealthy", "conditionpatient") %in% colnames(design))) {
  stop("Expected condition coefficients were not found in design matrix")
}

fit <- lmFit(exprs(norm_eset), design)
contrast <- makeContrasts(conditionpatient - conditionhealthy, levels = design)
fit2 <- eBayes(contrasts.fit(fit, contrast), robust = TRUE)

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

write.table(tt, file.path(out_dir, "study_adjusted_limma_all.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

sig <- subset(tt, adj.P.Val < 0.05 & abs(logFC) >= 1)
write.table(sig, file.path(out_dir, "study_adjusted_limma_sig.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

group_counts <- as.data.frame(table(pheno$study, pheno$condition))
names(group_counts) <- c("study", "condition", "n")
write.table(group_counts, file.path(out_dir, "group_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

design_info <- data.frame(coefficient = colnames(design),
                          stringsAsFactors = FALSE)
write.table(design_info, file.path(out_dir, "design_coefficients.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

volcano_df <- tt
volcano_df$neglog10_fdr <- -log10(pmax(volcano_df$adj.P.Val, .Machine$double.xmin))
volcano_df$status <- "not_significant"
volcano_df$status[volcano_df$adj.P.Val < 0.05 & volcano_df$logFC >= 1] <- "up_in_patient"
volcano_df$status[volcano_df$adj.P.Val < 0.05 & volcano_df$logFC <= -1] <- "down_in_patient"
volcano_df <- volcano_df[is.finite(volcano_df$neglog10_fdr), ]

p <- ggplot(volcano_df, aes(logFC, neglog10_fdr, color = status)) +
  geom_point(size = 0.8, alpha = 0.65) +
  scale_color_manual(values = c(down_in_patient = "#2C7FB8",
                                not_significant = "grey75",
                                up_in_patient = "#D95F0E")) +
  theme_bw(base_size = 11) +
  labs(title = "Study-adjusted GBM differential expression",
       subtitle = "Limma: patient vs healthy; study included as a fixed effect",
       x = "log2 fold-change", y = "-log10 adjusted P-value")
ggsave(file.path(out_dir, "study_adjusted_volcano.png"), p,
       width = 8, height = 6, dpi = 180)

summary_lines <- c(
  paste0("arrays", "\t", ncol(exprs(norm_eset))),
  paste0("probesets", "\t", nrow(exprs(norm_eset))),
  paste0("significant_abs_logFC_ge_1_fdr_lt_0.05", "\t", nrow(sig)),
  paste0("up_in_patient", "\t", sum(sig$logFC >= 1)),
  paste0("down_in_patient", "\t", sum(sig$logFC <= -1)),
  paste0("contrast", "\tpatient_minus_healthy"),
  paste0("model", "\tcondition_plus_study")
)
writeLines(summary_lines, file.path(out_dir, "study_adjusted_de_summary.tsv"))
message("Completed. Outputs written to: ", out_dir)
