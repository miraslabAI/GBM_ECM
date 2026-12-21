#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(survival))

root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
input_dir <- file.path(root, "results/reanalysis/cgga_ecm_validation")
out_dir <- input_dir

cohorts <- c("mRNAseq_325", "mRNAseq_693")
subsets <- c("primary_gbm")

extract_cox <- function(fit, cohort, model_name) {
  s <- summary(fit)
  co <- as.data.frame(s$coefficients)
  ci <- as.data.frame(s$conf.int)
  data.frame(
    cohort = cohort,
    model = model_name,
    term = rownames(co),
    n = nrow(model.frame(fit)),
    events = sum(model.response(model.frame(fit))[, 2]),
    hazard_ratio = ci[, "exp(coef)"],
    ci95_low = ci[, "lower .95"],
    ci95_high = ci[, "upper .95"],
    p_value = co[, "Pr(>|z|)"],
    row.names = NULL,
    check.names = FALSE
  )
}

all_cox <- list()
all_summary <- list()

for (cohort in cohorts) {
  for (subset_name in subsets) {
    file <- file.path(input_dir, paste0(cohort, "_", subset_name, ".tsv"))
    dat <- read.delim(file, check.names = FALSE)
    dat <- dat[is.finite(dat$os_days) & dat$os_days > 0 & dat$os_event %in% c(0, 1), , drop = FALSE]
    dat$os_months <- dat$os_days / 30.4375
    dat$ecm_signature_z <- as.numeric(scale(dat$ecm_signature_score))
    dat$age_years <- as.numeric(dat$age_years)
    dat$sex <- factor(dat$Gender)
    dat$radio <- factor(dat$`Radio_status (treated=1;un-treated=0)`)
    dat$chemo <- factor(dat$`Chemo_status (TMZ treated=1;un-treated=0)`)
    dat$mgmt <- factor(dat$MGMTp_methylation_status)

    if (nrow(dat) < 50 || sum(dat$os_event == 1) < 20) next
    fit_univ <- coxph(Surv(os_months, os_event) ~ ecm_signature_z, data = dat, ties = "efron")
    all_cox[[length(all_cox) + 1]] <- extract_cox(fit_univ, cohort, "univariable_signature")

    basic <- dat[is.finite(dat$age_years) & !is.na(dat$sex), , drop = FALSE]
    fit_basic <- coxph(Surv(os_months, os_event) ~ ecm_signature_z + age_years + sex, data = basic, ties = "efron")
    all_cox[[length(all_cox) + 1]] <- extract_cox(fit_basic, cohort, "multivariable_signature_age_sex")

    extended <- dat[is.finite(dat$age_years) & !is.na(dat$sex) & !is.na(dat$radio) & !is.na(dat$chemo) & !is.na(dat$mgmt), , drop = FALSE]
    if (nrow(extended) >= 50 && sum(extended$os_event == 1) >= 20) {
      fit_extended <- coxph(Surv(os_months, os_event) ~ ecm_signature_z + age_years + sex + radio + chemo + mgmt, data = extended, ties = "efron")
      all_cox[[length(all_cox) + 1]] <- extract_cox(fit_extended, cohort, "extended_signature_age_sex_treatment_mgmt")
    }

    median_score <- median(dat$ecm_signature_score, na.rm = TRUE)
    dat$ecm_group <- factor(ifelse(dat$ecm_signature_score >= median_score, "High", "Low"), levels = c("Low", "High"))
    km <- survfit(Surv(os_months, os_event) ~ ecm_group, data = dat)
    logrank <- survdiff(Surv(os_months, os_event) ~ ecm_group, data = dat)
    logrank_p <- 1 - pchisq(logrank$chisq, df = length(logrank$n) - 1)
    all_summary[[length(all_summary) + 1]] <- data.frame(
      cohort = cohort,
      subset = subset_name,
      n = nrow(dat),
      events = sum(dat$os_event),
      median_signature = median_score,
      low_n = sum(dat$ecm_group == "Low"),
      high_n = sum(dat$ecm_group == "High"),
      km_logrank_p = logrank_p,
      basic_model_n = nrow(basic),
      extended_model_n = nrow(extended),
      stringsAsFactors = FALSE
    )
    write.table(dat, file.path(out_dir, paste0(cohort, "_", subset_name, "_survival_analysis_dataset.tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
    png(file.path(out_dir, paste0(cohort, "_", subset_name, "_kaplan_meier.png")), width = 1800, height = 1500, res = 220)
    plot(km, col = c("#2C7BB6", "#D7191C"), lwd = 3, xlab = "Overall survival (months)", ylab = "Survival probability", mark.time = TRUE, conf.int = TRUE, main = paste("CGGA", cohort, "ECM/MMP2 signature"))
    legend("topright", legend = c("Low signature", "High signature"), col = c("#2C7BB6", "#D7191C"), lwd = 3, bty = "n")
    mtext(sprintf("Median split log-rank p = %.3g; n = %d", logrank_p, nrow(dat)), side = 3, line = 0.2, cex = 0.8)
    dev.off()
  }
}

cox <- do.call(rbind, all_cox)
cox$fdr_within_output <- p.adjust(cox$p_value, method = "BH")
write.table(cox, file.path(out_dir, "cgga_cox_model_results.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
summary_out <- do.call(rbind, all_summary)
write.table(summary_out, file.path(out_dir, "cgga_survival_summary.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(summary_out)
cat("Completed. Outputs written to:", out_dir, "\n")
