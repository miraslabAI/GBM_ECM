options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "focused_revision")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) <= 1L)
n_boot <- if (length(args)) as.integer(args) else 2000L
stopifnot(is.finite(n_boot), n_boot > 0L)
cohorts <- c("TCGA", "CGGA_325", "CGGA_693")
core <- c("age10", "male", "vascular", "ECM")
specifications <- list(both = c(core, "M17", "MES"), M17_only = c(core, "M17"),
                       MES_only = c(core, "MES"))
all_terms <- specifications$both
draws <- diagnostics <- list()

for (i in seq_along(cohorts)) {
  cohort <- cohorts[i]
  d <- fread(file.path(root, "bulk", paste0(cohort, "_clinical_scores_and_composition.tsv")))
  d <- d[strict_primary_IDHwt == TRUE]
  d[, `:=`(age10 = age / 10, ECM = as.numeric(scale(ECM12_rank)),
           M17 = as.numeric(scale(M17_rank)), MES = as.numeric(scale(Verhaak_MES_rank)),
           vascular = log((Vascular_RNA_fraction + 1e-4) / (1 - Vascular_RNA_fraction + 1e-4)))]
  d <- d[complete.cases(d[, c("os_days", "os_event", all_terms), with = FALSE])]
  stopifnot(all(d$os_days > 0), sum(d$os_event) > 0, !anyDuplicated(d$sample_key))
  set.seed(9100 + i)
  samples <- replicate(n_boot, sample.int(nrow(d), replace = TRUE), simplify = FALSE)
  for (name in names(specifications)) {
    terms <- specifications[[name]]
    formula <- reformulate(terms, response = "Surv(os_days, os_event)")
    estimate <- coef(coxph(formula, data = d, ties = "efron", singular.ok = FALSE))
    x <- scale(as.matrix(d[, ..terms]))
    s <- svd(x, nu = 0, nv = 0)$d
    vif <- diag(solve(cor(x)))
    coefficients <- vapply(samples, function(index) {
      tryCatch({
        fit <- coxph(formula, data = d[index], ties = "efron", singular.ok = FALSE)
        value <- unname(coef(fit))
        if (all(is.finite(value))) value else rep(NA_real_, length(terms))
      }, error = function(e) rep(NA_real_, length(terms)),
      warning = function(w) rep(NA_real_, length(terms)))
    }, numeric(length(terms)))
    draw_table <- as.data.table(t(coefficients))
    setnames(draw_table, terms)
    draw_table[, `:=`(replicate = seq_len(n_boot), cohort = cohort, model = name)]
    draws[[length(draws) + 1L]] <- draw_table
    diagnostics[[length(diagnostics) + 1L]] <- rbindlist(lapply(seq_along(terms), function(j) {
      value <- coefficients[j, ]
      value <- value[is.finite(value)]
      ci <- if (length(value)) quantile(value, c(.025, .975), names = FALSE) else c(NA_real_, NA_real_)
      data.table(cohort = cohort, model = name, term = terms[j], n = nrow(d),
                 events = sum(d$os_event), logHR = unname(estimate[j]),
                 HR = exp(unname(estimate[j])), bootstrap_HR_low = exp(ci[1]),
                 bootstrap_HR_high = exp(ci[2]), bootstrap_positive = mean(value > 0),
                 n_valid = length(value), n_boot = n_boot, VIF = unname(vif[j]),
                 condition_index = max(s) / min(s))
    }))
  }
  message("Completed ", cohort)
}

summary <- rbindlist(diagnostics)
if (n_boot >= 2000) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  fwrite(summary, file.path(out, "survival_coefficient_stability_summary.tsv"), sep = "\t")
  fwrite(rbindlist(draws, fill = TRUE), file.path(out, "survival_coefficient_stability_draws.tsv.gz"),
         sep = "\t")
}
print(summary[term == "ECM"])
