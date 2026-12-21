options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "bulk_comparators")
cohorts <- c("TCGA", "CGGA_325", "CGGA_693")
membership <- fread(file.path(out, "bulk_comparator_membership.tsv"))
names_to_fit <- membership[family == "comparator", panel]
panel_members <- setNames(as.list(names_to_fit), names_to_fit)
panel_members[["M17_and_Verhaak_MES"]] <- c("M17", "Verhaak_MES")
ids <- fread(file.path(root, "survival/patient_residual_diagnostics.tsv"),
             select = c("cohort", "model", "sample"))[model == "M8"]
old <- fread(file.path(root, "survival/cox.tsv"))[
  scope == "primary_IDHwt_adult" & model == "M8" & term == "ECM"]
control_terms <- c("age10", "male", "vascular")

fit <- function(data, terms) {
  coxph(reformulate(terms, response = "Surv(os_days, os_event)"),
        data = data, ties = "efron", na.action = na.fail, singular.ok = FALSE)
}

fit_cohort <- function(name) {
  scores <- fread(file.path(out, paste0(name, "_scores.tsv")), data.table = FALSE)
  clinical <- fread(file.path(root, "bulk", paste0(name, "_clinical_scores_and_composition.tsv")),
                    data.table = FALSE)
  eligible <- clinical[clinical$strict_primary_IDHwt %in% TRUE, ]
  stopifnot(!anyDuplicated(scores$sample_key),
            identical(as.character(scores$sample_key), ids[cohort == name, sample]))
  d <- eligible[match(scores$sample_key, eligible$sample_key), ]
  stopifnot(!anyNA(d$sample_key), max(abs(d$ECM12_rank - scores$ECM12_rank)) < 1e-10)
  d$age10 <- d$age / 10
  f <- pmin(d$Vascular_RNA_fraction, 1)
  d$vascular <- log((f + 1e-4) / (1 - f + 1e-4))
  d$ECM <- (d$ECM12_rank - mean(eligible$ECM12_rank)) / sd(eligible$ECM12_rank)
  for (column in grep("__.*_rank$", names(scores), value = TRUE)) {
    d[[column]] <- as.numeric(scale(scores[[column]]))
  }
  rbindlist(lapply(names(panel_members), function(panel) {
    rbindlist(lapply(c("full", "disjoint"), function(variant) {
      columns <- paste0(panel_members[[panel]], "__", variant, "_rank")
      terms <- c(control_terms, columns)
      reference <- fit(d, terms)
      expanded <- fit(d, c(terms, "ECM"))
      if (panel == "M17_and_Verhaak_MES" && variant == "full") {
        stopifnot(isTRUE(all.equal(unname(coef(expanded)["ECM"]), old[cohort == name, logHR],
                                  tolerance = 1e-9)))
      }
      ci <- summary(expanded)$conf.int["ECM", ]
      delta <- 2 * (as.numeric(logLik(expanded)) - as.numeric(logLik(reference)))
      stopifnot(is.finite(delta), delta >= -1e-8)
      data.table(cohort = name, panel = panel, variant = variant, n = expanded$n, events = expanded$nevent,
                 ECM_HR = unname(ci["exp(coef)"]), ci_low = unname(ci["lower .95"]),
                 ci_high = unname(ci["upper .95"]), LR_add_ECM = max(delta, 0),
                 p_add_ECM = pchisq(max(delta, 0), 1, lower.tail = FALSE))
    }))
  }))
}

result <- rbindlist(lapply(cohorts, fit_cohort))
result[variant == "disjoint", p_BH_primary := p.adjust(p_add_ECM, method = "BH")]
fwrite(result, file.path(out, "cox_comparator_adjusted.tsv"), sep = "\t")
print(result[panel == "M17_and_Verhaak_MES"])
