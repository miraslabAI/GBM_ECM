options(stringsAsFactors = FALSE)

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
reanalysis <- file.path(root, "results", "reanalysis")
out_dir <- file.path(root, "results", "major_revision", "focused_revision")
suppressPackageStartupMessages({
  library(Biobase)
  library(AnnotationDbi)
  library(hgu133plus2.db)
  library(ggplot2)
})

read_input <- function(folder, file) {
  read.delim(file.path(reanalysis, folder, file), check.names = FALSE)
}

marker_folder <- "microenvironment_marker_scoring"
state_folder <- "gbm_subtype_state_scoring"
independent_folder <- "independent_microenvironment"
independent_coverage <- read_input(independent_folder, "independent_marker_coverage.tsv")
independent_previous <- read_input(independent_folder, "independent_patient_study_adjusted_ecm_associations.tsv")
replacement_label <- "tumor_like_mesenchymal_replacement"
independent_coverage <- independent_coverage[independent_coverage$score == "tumor_like_mesenchymal", ]
independent_previous <- independent_previous[independent_previous$score == "tumor_like_mesenchymal", ]
independent_coverage$score <- independent_previous$score <- replacement_label
panels <- list(
  "A  Microenvironment markers" = list(
    coverage = rbind(read_input(marker_folder, "marker_coverage.tsv"), independent_coverage),
    previous = rbind(read_input(marker_folder, "patient_study_adjusted_ecm_associations.tsv"),
                     independent_previous),
    key = "score"
  ),
  "B  GBM state scores" = list(
    coverage = read_input(state_folder, "state_marker_coverage.tsv"),
    previous = read_input(state_folder, "patient_study_adjusted_state_ecm_associations.tsv"),
    key = "state"
  )
)

load(file.path(reanalysis, "baseline_qc", "rma_expression_set.RData"))
expr <- exprs(norm_eset)
pheno <- pData(norm_eset)
stopifnot(identical(colnames(expr), rownames(pheno)))
ecm <- c("MMP2", "FN1", "MMP9", "ITGB1", "PXDN", "COL1A1",
         "SPP1", "SPARC", "TIMP1", "TIMP2", "VIM", "CHI3L1")
symbols <- unname(mapIds(hgu133plus2.db, keys = rownames(expr),
                         keytype = "PROBEID", column = "SYMBOL", multiVals = "first"))
genes <- unique(c(ecm, unlist(lapply(panels, function(panel) {
  strsplit(panel$coverage$observed_marker_genes, ";", fixed = TRUE)
}))))
probe_index <- split(which(symbols %in% genes), symbols[symbols %in% genes])
stopifnot(setequal(genes, names(probe_index)))
representative <- vapply(probe_index, function(idx) {
  idx[which.max(apply(expr[idx, , drop = FALSE], 1, var, na.rm = TRUE))]
}, integer(1))
z <- t(scale(t(expr[representative, , drop = FALSE])))
rownames(z) <- names(representative)
stopifnot(all(is.finite(z)))

patient <- pheno$condition == "patient"
study <- factor(pheno$study[patient])
score_residuals <- function(marker_genes) {
  score <- colMeans(z[marker_genes, , drop = FALSE])
  residuals(lm(score[patient] ~ study))
}
ecm_residuals <- score_residuals(ecm)

results <- do.call(rbind, lapply(names(panels), function(panel_name) {
  panel <- panels[[panel_name]]
  rows <- lapply(seq_len(nrow(panel$coverage)), function(i) {
    label <- panel$coverage[[panel$key]][i]
    original_genes <- strsplit(panel$coverage$observed_marker_genes[i], ";", fixed = TRUE)[[1]]
    shared <- intersect(original_genes, ecm)
    remaining <- setdiff(original_genes, ecm)
    previous <- panel$previous[panel$previous[[panel$key]] == label, ]
    full <- cor.test(score_residuals(original_genes), ecm_residuals,
                     method = "spearman", exact = FALSE)
    stopifnot(nrow(previous) == 1, previous$n_patient == sum(patient),
              abs(unname(full$estimate) - previous$study_adjusted_spearman_ecm) < 1e-8)
    disjoint <- if (length(remaining) >= 2L) {
      cor.test(score_residuals(remaining), ecm_residuals, method = "spearman", exact = FALSE)
    }
    data.frame(panel = panel_name, marker = label, n_arrays = sum(patient),
               n_original = length(original_genes), n_shared = length(shared),
               shared_genes = paste(shared, collapse = ";"),
               n_disjoint = length(remaining), disjoint_genes = paste(remaining, collapse = ";"),
               rho_original = unname(full$estimate), p_original = full$p.value,
               rho_disjoint = if (is.null(disjoint)) NA_real_ else unname(disjoint$estimate),
               p_disjoint = if (is.null(disjoint)) NA_real_ else disjoint$p.value,
               status = if (is.null(disjoint)) "fewer than two remaining markers" else "evaluated",
               source = if (label == replacement_label) "historical replacement panel" else "original Figure 8")
  })
  table <- do.call(rbind, rows)
  table$fdr_disjoint <- p.adjust(table$p_disjoint, method = "BH")
  table
}))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write.table(results, file.path(out_dir, "figure8_marker_overlap_audit.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

results$display <- gsub("_", " ", results$marker)
results$display <- paste0(toupper(substr(results$display, 1, 1)), substring(results$display, 2))
results$display[results$marker == replacement_label] <- "Tumor-like (replacement)"
results$display <- factor(results$display, levels = rev(results$display))
changed <- results[results$n_shared > 0 & !is.na(results$rho_disjoint), ]
plot <- ggplot(results, aes(y = display)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#86929b", linewidth = .35) +
  geom_segment(data = changed, aes(x = rho_original, xend = rho_disjoint, yend = display),
               color = "#939da5", linewidth = .45) +
  geom_point(data = results[results$n_shared > 0, ],
             aes(x = rho_original, shape = "Original panel with shared genes"), size = 2.4,
             color = "#714F91") +
  geom_point(aes(x = rho_disjoint, shape = "Panel without shared genes"), size = 2.4,
             color = "#167279", na.rm = TRUE) +
  facet_wrap(~ panel, scales = "free_y", nrow = 1) +
  scale_shape_manual(values = c("Original panel with shared genes" = 1,
                                "Panel without shared genes" = 16)) +
  scale_x_continuous(breaks = c(-0.5, 0, 0.5, 1), limits = c(-0.55, 1.03)) +
  labs(x = "Study-adjusted Spearman correlation with ECM-12", y = NULL, shape = NULL,
       caption = "The original tumor-like mesenchymal panel retained one marker after exclusion.\nThe historical replacement panel has a different nine-gene membership.") +
  theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.spacing.x = grid::unit(2, "lines"), strip.text = element_text(face = "bold", hjust = 0),
        legend.position = "bottom", plot.caption = element_text(hjust = 0))
for (format in c("png", "pdf")) {
  ggsave(file.path(out_dir, paste0("Figure_8_Bulk_marker_context.", format)), plot,
         width = 10, height = 3.9, dpi = 450, bg = "white")
}
print(results[, c("marker", "n_shared", "n_disjoint", "rho_original", "rho_disjoint")],
      row.names = FALSE)
