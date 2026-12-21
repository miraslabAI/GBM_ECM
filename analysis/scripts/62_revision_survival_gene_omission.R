options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

project <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
root <- file.path(project, "results/major_revision")
genes <- fread(file.path(project, "results/reanalysis/phase0_definition_lock/signature_definition_final.tsv"))$gene
stopifnot(length(genes) == 12L, !anyDuplicated(genes))
score_columns <- c(ECM12 = "ECM12_rank", setNames(paste0("omit_", genes, "_rank"), genes))
cohorts <- c("TCGA", "CGGA_325", "CGGA_693")
models <- list(M7 = Surv(os_days, os_event) ~ age10 + male + M17 + MES + ECM,
               M8 = Surv(os_days, os_event) ~ age10 + male + M17 + MES + vascular + ECM)
reference <- fread(file.path(root, "survival/cox.tsv"))[
  scope == "primary_IDHwt_adult" & term == "ECM" & model %in% names(models)]
reference_ids <- fread(file.path(root, "survival/patient_residual_diagnostics.tsv"),
                       select = c("cohort", "model", "sample"))[model == "M8"]

standard <- function(x) {
  s <- sd(x, na.rm = TRUE)
  stopifnot(is.finite(s), s > 0)
  (x - mean(x, na.rm = TRUE)) / s
}

fit_cohort <- function(name) {
  x <- fread(file.path(root, "bulk", paste0(name, "_clinical_scores_and_composition.tsv")),
             data.table = FALSE)
  x <- x[x$strict_primary_IDHwt %in% TRUE, ]
  stopifnot(!anyDuplicated(x$sample_key), all(score_columns %in% names(x)))
  fraction <- x$Vascular_RNA_fraction
  stopifnot(all(is.na(fraction) | (is.finite(fraction) & fraction >= 0 & fraction <= 1 + 1e-10)))
  fraction <- pmin(fraction, 1)
  x$vascular <- log((fraction + 1e-4) / (1 - fraction + 1e-4))
  x$age10 <- x$age / 10
  x$M17 <- standard(x$M17_rank)
  x$MES <- standard(x$Verhaak_MES_rank)
  required <- c("os_days", "os_event", "age10", "male", "M17", "MES", "vascular", "ECM12_rank")
  common <- complete.cases(x[, required])
  stopifnot(identical(as.character(x$sample_key[common]), reference_ids[cohort == name, sample]))
  stopifnot(all(is.finite(as.matrix(x[common, unname(score_columns)]))))

  rbindlist(lapply(names(models), function(model_name) {
    prior <- reference[cohort == name & model == model_name]
    stopifnot(nrow(prior) == 1L, sum(common) == prior$n, sum(x$os_event[common]) == prior$events)
    rows <- rbindlist(lapply(names(score_columns), function(label) {
      # Run 58 standardizes each predictor before selecting the complete cases.
      x$ECM <- standard(x[[score_columns[[label]]]])
      fit <- coxph(models[[model_name]], data = x[common, ], ties = "efron", x = TRUE,
                   na.action = na.fail)
      res <- summary(fit)
      ci <- res$conf.int["ECM", ]
      ph <- cox.zph(fit, transform = "km")$table
      data.table(cohort = name, model = model_name, omitted_gene = if (label == "ECM12") "none" else label,
                 n = fit$n, events = fit$nevent, logHR = unname(coef(fit)["ECM"]), HR = unname(ci["exp(coef)"]),
                 ci_low = unname(ci["lower .95"]), ci_high = unname(ci["upper .95"]),
                 p_wald = res$coefficients["ECM", "Pr(>|z|)"],
                 p_PH_ECM = ph["ECM", "p"], p_PH_global = ph["GLOBAL", "p"])
    }))
    stopifnot(isTRUE(all.equal(rows$logHR[1], prior$logHR, tolerance = 1e-10)))
    rows[, `:=`(delta_logHR = logHR - logHR[1L], HR_ratio_to_full = HR / HR[1L])]
    rows
  }))
}

effects <- rbindlist(lapply(cohorts, fit_cohort))
stopifnot(nrow(effects) == 78L, all(is.finite(effects$HR)))
out <- file.path(root, "survival")
fwrite(effects, file.path(out, "ecm12_gene_omission_cox.tsv"), sep = "\t")
summary <- effects[, {
  omission <- .SD[omitted_gene != "none"]
  extreme <- which.max(abs(omission$delta_logHR))
  .(n = n[1L], events = events[1L], full_HR = HR[1L], min_omit_HR = min(omission$HR),
    max_omit_HR = max(omission$HR), largest_shift_gene = omission$omitted_gene[extreme],
    largest_delta_logHR = omission$delta_logHR[extreme],
    n_sign_changes = sum(sign(omission$logHR) != sign(logHR[1L])))
}, by = .(cohort, model)]
fwrite(summary, file.path(out, "ecm12_gene_omission_summary.tsv"), sep = "\t")
print(summary)
