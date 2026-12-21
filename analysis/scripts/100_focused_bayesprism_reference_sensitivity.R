options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(data.table))
root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "focused_revision")
posterior <- fread(file.path(out, "bulk_bayesprism_posterior_fractions.tsv"))
baseline <- fread(file.path(out, "bulk_bayesprism_associations.tsv"))
parts <- list()
for (label in unique(posterior$cohort)) {
  file <- file.path(root, "bulk", paste0(label, "_clinical_scores_and_composition.tsv"))
  clinical_cols <- c("sample_key", "strict_primary_IDHwt", "ECM12_z", "Verhaak_MES_disjoint_z")
  if (label == "TCGA") clinical_cols <- c(clinical_cols, "ABSOLUTE_purity")
  clinical <- fread(file, select = clinical_cols)
  if (!"ABSOLUTE_purity" %in% names(clinical)) clinical[, ABSOLUTE_purity := NA_real_]
  d <- merge(clinical, posterior[cohort == label], by = "sample_key")
  stopifnot(nrow(clinical) == nrow(d))
  d[, `:=`(vascular_raw = Pericytes + Endothelial, MES = Verhaak_MES_disjoint_z,
           glial = Astrocytes + Oligodendrocytes)]
  for (scope_name in c("all_primary", "strict_primary_IDHwt")) {
    x <- if (scope_name == "all_primary") copy(d) else d[strict_primary_IDHwt == TRUE]
    for (mode in c("other_reference", "remaining_RNA")) {
      for (term in c("vascular_raw", "Malignant", "Myeloid", "glial", "VLMC")) {
        abundance <- x[[term]]
        denominator <- if (mode == "other_reference") x$Other else pmax(0, 1 - abundance)
        x[[paste0(term, "_balance")]] <- log((abundance + 1e-4) / (denominator + 1e-4))
      }
      simple <- lm(ECM12_z ~ MES, data = x)
      joint <- update(simple, . ~ . + vascular_raw_balance)
      full <- update(joint, . ~ . + Malignant_balance + Myeloid_balance + glial_balance + VLMC_balance)
      reduced <- update(full, . ~ . - vascular_raw_balance)
      r2 <- function(fit) summary(fit)$r.squared
      interval <- confint(full)["vascular_raw_balance", ]
      purity_ok <- complete.cases(x[, .(Malignant, ABSOLUTE_purity)])
      parts[[length(parts) + 1L]] <- data.table(
        cohort = label, scope = scope_name, parameterization = mode, n = nrow(x),
        median_other = median(x$Other), median_malignant = median(x$Malignant),
        median_astrocytes = median(x$Astrocytes), n_with_purity = sum(purity_ok),
        rho_malignant_purity = if (sum(purity_ok) > 4)
          cor(x$Malignant[purity_ok], x$ABSOLUTE_purity[purity_ok], method = "spearman") else NA_real_,
        delta_r2_after_MES = r2(joint) - r2(simple), delta_r2_vascular_full = r2(full) - r2(reduced),
        beta_vascular_full = unname(coef(full)[["vascular_raw_balance"]]),
        beta_vascular_low = interval[1], beta_vascular_high = interval[2])
    }
  }
}
result <- rbindlist(parts)
same <- merge(result[parameterization == "other_reference"], baseline,
              by = c("cohort", "scope", "n"))
stopifnot(nrow(same) == nrow(baseline),
          max(abs(same$delta_r2_after_MES.x - same$delta_r2_after_MES.y)) < 1e-12,
          max(abs(same$beta_vascular_full.x - same$beta_vascular_full.y)) < 1e-12)
fwrite(result, file.path(out, "bulk_bayesprism_parameterization_sensitivity.tsv"), sep = "\t")
print(result[, .(cohort, scope, parameterization, delta_r2_after_MES,
                  delta_r2_vascular_full, beta_vascular_low, beta_vascular_high, rho_malignant_purity)])
