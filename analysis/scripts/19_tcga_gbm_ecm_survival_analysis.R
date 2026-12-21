#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(survival))

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
input_file <- file.path(root, "results/reanalysis/tcga_gbm_survival/tcga_gbm_ecm_survival_dataset.tsv")
out_dir <- file.path(root, "results/reanalysis/tcga_gbm_survival")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- read.delim(input_file, check.names = FALSE)
dat <- dat[is.finite(dat$os_days) & dat$os_days > 0 & dat$os_event %in% c(0, 1), , drop = FALSE]
dat$os_months <- dat$os_days / 30.4375
dat$ecm_signature_z <- as.numeric(scale(dat$ecm_signature_score))
dat$age_at_diagnosis_years <- as.numeric(dat$age_at_diagnosis_years)
dat$sex <- factor(dat$sex)

if (nrow(dat) < 50 || sum(dat$os_event == 1) < 20) {
  stop("Insufficient complete survival information for a stable survival analysis.")
}

median_score <- median(dat$ecm_signature_score, na.rm = TRUE)
dat$ecm_group <- factor(ifelse(dat$ecm_signature_score >= median_score, "High", "Low"), levels = c("Low", "High"))
write.table(dat, file.path(out_dir, "tcga_gbm_ecm_survival_analysis_dataset.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

fit_univ <- coxph(Surv(os_months, os_event) ~ ecm_signature_z, data = dat, ties = "efron")
age_dat <- dat[is.finite(dat$age_at_diagnosis_years), , drop = FALSE]
fit_age <- coxph(Surv(os_months, os_event) ~ age_at_diagnosis_years, data = age_dat, ties = "efron")

complete_multi <- dat[is.finite(dat$age_at_diagnosis_years) & !is.na(dat$sex), , drop = FALSE]
formula_multi <- if (nlevels(droplevels(complete_multi$sex)) >= 2) {
  Surv(os_months, os_event) ~ ecm_signature_z + age_at_diagnosis_years + sex
} else {
  Surv(os_months, os_event) ~ ecm_signature_z + age_at_diagnosis_years
}
fit_multi <- coxph(formula_multi, data = complete_multi, ties = "efron", x = TRUE)

extract_cox <- function(fit, model_name) {
  s <- summary(fit)
  co <- as.data.frame(s$coefficients)
  ci <- as.data.frame(s$conf.int)
  data.frame(
    model = model_name,
    term = rownames(co),
    n = nrow(model.frame(fit)),
    events = sum(model.response(model.frame(fit))[, 2]),
    hazard_ratio = ci[, "exp(coef)"],
    ci95_low = ci[, "lower .95"],
    ci95_high = ci[, "upper .95"],
    coefficient = co[, "coef"],
    se = co[, "se(coef)"],
    z = co[, "z"],
    p_value = co[, "Pr(>|z|)"],
    row.names = NULL,
    check.names = FALSE
  )
}

cox_table <- rbind(
  extract_cox(fit_univ, "univariable_signature"),
  extract_cox(fit_age, "univariable_age"),
  extract_cox(fit_multi, "multivariable_signature_age_sex")
)
cox_table$fdr_within_output <- p.adjust(cox_table$p_value, method = "BH")
write.table(cox_table, file.path(out_dir, "cox_model_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

km <- survfit(Surv(os_months, os_event) ~ ecm_group, data = dat)
logrank <- survdiff(Surv(os_months, os_event) ~ ecm_group, data = dat)
logrank_p <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1)
km_summary <- data.frame(
  metric = c("n_total", "events_total", "median_signature", "low_n", "high_n", "logrank_chisq", "logrank_p", "univariable_cindex", "multivariable_cindex"),
  value = c(
    nrow(dat), sum(dat$os_event), median_score,
    sum(dat$ecm_group == "Low"), sum(dat$ecm_group == "High"),
    unname(logrank$chisq), logrank_p,
    summary(fit_univ)$concordance[1], summary(fit_multi)$concordance[1]
  )
)
write.table(km_summary, file.path(out_dir, "survival_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

ph <- cox.zph(fit_multi)
ph_table <- data.frame(term = rownames(ph$table), ph$table, check.names = FALSE)
write.table(ph_table, file.path(out_dir, "cox_ph_assumption_test.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

png(file.path(out_dir, "ecm_signature_kaplan_meier.png"), width = 1800, height = 1500, res = 220)
plot(km, col = c("#2C7BB6", "#D7191C"), lwd = 3, xlab = "Overall survival (months)", ylab = "Survival probability", mark.time = TRUE, conf.int = TRUE, main = "TCGA-GBM ECM/MMP2 signature")
legend("topright", legend = c("Low signature", "High signature"), col = c("#2C7BB6", "#D7191C"), lwd = 3, bty = "n")
mtext(sprintf("Median split log-rank p = %.3g; n = %d", logrank_p, nrow(dat)), side = 3, line = 0.2, cex = 0.8)
dev.off()

cat("Completed. Outputs written to:", out_dir, "\n")
