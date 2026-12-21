options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
audit_dir <- file.path(root, "analysis", "audit")
input_dir <- file.path(root, "data", "analysis_input", "cel")
out_dir <- file.path(root, "results", "reanalysis", "baseline_qc")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

suppressPackageStartupMessages({
  library(affy)
  library(Biobase)
  library(ggplot2)
  library(data.table)
})

manifest_path <- file.path(audit_dir, "staged_analysis_input_manifest.tsv")
manifest <- fread(manifest_path, sep = "\t", data.table = FALSE)
cel_files <- list.files(input_dir, pattern = "\\.CEL$", full.names = TRUE,
                        ignore.case = TRUE)

if (length(cel_files) != nrow(manifest)) {
  stop("CEL count and manifest row count do not match")
}

manifest <- manifest[match(basename(cel_files), manifest$file_name), , drop = FALSE]
if (anyNA(manifest$file_name)) stop("Some staged CEL files are missing from manifest")
if (any(manifest$verified != "yes")) stop("Manifest contains unverified staged files")

rownames(manifest) <- manifest$file_name
pheno <- AnnotatedDataFrame(manifest[, c("file_name", "condition", "study",
                                          "selection_reason"), drop = FALSE])
rownames(pData(pheno)) <- manifest$file_name

message("Reading ", length(cel_files), " CEL files")
raw <- ReadAffy(filenames = cel_files, phenoData = pheno)

message("Running RMA normalization")
norm_eset <- rma(raw, normalize.type = "quantiles")
expr <- exprs(norm_eset)

sample_metrics <- data.frame(
  file_name = colnames(expr),
  condition = pData(norm_eset)$condition,
  study = pData(norm_eset)$study,
  median_log2 = apply(expr, 2, median, na.rm = TRUE),
  iqr_log2 = apply(expr, 2, IQR, na.rm = TRUE),
  sd_log2 = apply(expr, 2, sd, na.rm = TRUE),
  stringsAsFactors = FALSE
)

write.table(sample_metrics,
            file.path(out_dir, "sample_expression_metrics.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# PCA is performed on the 5,000 most variable probes to avoid an unnecessarily
# expensive decomposition of the complete probe-by-sample matrix.
probe_variance <- apply(expr, 1, var, na.rm = TRUE)
top_n <- min(5000L, length(probe_variance))
top_idx <- order(probe_variance, decreasing = TRUE)[seq_len(top_n)]
pca <- prcomp(t(expr[top_idx, , drop = FALSE]), center = TRUE,
              scale. = FALSE, rank. = 10)

write.table(
  data.frame(
    pc = paste0("PC", seq_len(10)),
    variance_fraction = pca$sdev[seq_len(10)]^2 / sum(pca$sdev^2)
  ),
  file.path(out_dir, "pca_variance.tsv"), sep = "\t", quote = FALSE,
  row.names = FALSE
)

pca_df <- data.frame(
  file_name = rownames(pca$x),
  PC1 = pca$x[, 1], PC2 = pca$x[, 2], PC3 = pca$x[, 3],
  condition = pData(norm_eset)$condition,
  study = pData(norm_eset)$study,
  stringsAsFactors = FALSE
)
write.table(pca_df, file.path(out_dir, "pca_coordinates.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

save(norm_eset, raw, file = file.path(out_dir, "rma_expression_set.RData"),
     compress = "xz")

png(file.path(out_dir, "normalized_boxplot.png"), width = 1800, height = 1100,
    res = 180)
boxplot(expr, outline = FALSE, las = 2, cex.axis = 0.35,
        main = "RMA-normalized expression distributions",
        ylab = "log2 expression", col = "grey85")
dev.off()

p <- ggplot(pca_df, aes(PC1, PC2, color = study, shape = condition)) +
  geom_point(size = 2.2, alpha = 0.8) +
  theme_bw(base_size = 11) +
  labs(title = "PCA of RMA-normalized CEL data",
       subtitle = "Study and condition shown separately",
       x = paste0("PC1 (", round(100 * summary(pca)$importance[2, 1], 1), "%)"),
       y = paste0("PC2 (", round(100 * summary(pca)$importance[2, 2], 1), "%)"))
ggsave(file.path(out_dir, "pca_study_condition.png"), p, width = 9, height = 6,
       dpi = 180)

summary_lines <- c(
  paste0("r_version\t", R.version.string),
  paste0("arrays_read\t", ncol(expr)),
  paste0("probesets\t", nrow(expr)),
  paste0("studies\t", paste(sort(unique(manifest$study)), collapse = ",")),
  paste0("conditions\t", paste(sort(unique(manifest$condition)), collapse = ",")),
  paste0("output_dir\t", out_dir)
)
writeLines(summary_lines, file.path(out_dir, "baseline_run_summary.tsv"))
message("Completed. Outputs written to: ", out_dir)
