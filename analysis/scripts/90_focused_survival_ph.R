options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "focused_revision")
d <- fread(file.path(root, "bulk", "TCGA_clinical_scores_and_composition.tsv"))
d <- d[strict_primary_IDHwt == TRUE]
d[, `:=`(age10 = age / 10, ECM = as.numeric(scale(ECM12_rank)),
         M17 = as.numeric(scale(M17_rank)), MES = as.numeric(scale(Verhaak_MES_rank)),
         vascular = log((Vascular_RNA_fraction + 1e-4) / (1 - Vascular_RNA_fraction + 1e-4)))]
variables <- c("sample_key", "os_days", "os_event", "age10", "male", "M17", "MES", "vascular", "ECM")
d <- as.data.frame(d[complete.cases(d[, ..variables]), ..variables])
stopifnot(!anyDuplicated(d$sample_key), all(d$os_days > 0),
          all(is.finite(as.matrix(d[, setdiff(variables, "sample_key")]))))
base <- Surv(os_days, os_event) ~ age10 + male + M17 + MES + vascular + ECM
constant <- coxph(base, data = d, ties = "efron", x = TRUE, y = TRUE)

# One-year boundary permits age and vascular coefficients to change in an observable risk set.
cut_days <- 365
long <- survSplit(base, data = d, cut = cut_days, episode = "interval",
                  start = "start", end = "os_days", event = "os_event", id = "person")
long$age_after_year <- long$age10 * (long$interval == 2)
long$vascular_after_year <- long$vascular * (long$interval == 2)
interval_base <- Surv(start, os_days, os_event) ~ age10 + male + M17 + MES + vascular + ECM
split_constant <- coxph(interval_base, data = long, ties = "efron", x = TRUE, y = TRUE)
stopifnot(isTRUE(all.equal(unname(coef(constant)), unname(coef(split_constant)), tolerance = 1e-9)),
          sum(long$os_event) == sum(d$os_event))
adjusted <- coxph(update(interval_base, . ~ . + age_after_year + vascular_after_year),
                  data = long, ties = "efron", x = TRUE, y = TRUE)

models <- list(constant = constant, age_vascular_change_at_365_days = adjusted)
ph <- rbindlist(lapply(names(models), function(model) {
  test <- as.data.frame(cox.zph(models[[model]], transform = "km")$table)
  data.frame(model = model, term = rownames(test), n = nrow(d), events = sum(d$os_event), test)
}))
effects <- rbindlist(lapply(names(models), function(model) {
  fit <- summary(models[[model]])
  data.frame(model = model, term = rownames(fit$coefficients),
             logHR = fit$coefficients[, "coef"], HR = fit$conf.int[, "exp(coef)"],
             lo = fit$conf.int[, "lower .95"], hi = fit$conf.int[, "upper .95"],
             p = fit$coefficients[, "Pr(>|z|)"])
}))
post_year <- rbindlist(lapply(c(age10 = "age_after_year", vascular = "vascular_after_year"),
                             function(interaction) {
  term <- c(age_after_year = "age10", vascular_after_year = "vascular")[[interaction]]
  pair <- c(term, interaction)
  beta <- sum(coef(adjusted)[pair])
  se <- sqrt(sum(vcov(adjusted)[pair, pair]))
  data.frame(term = term, HR = exp(beta), lo = exp(beta - 1.96 * se), hi = exp(beta + 1.96 * se))
}))
lr <- 2 * diff(vapply(models, function(fit) as.numeric(logLik(fit)), numeric(1)))
comparison <- data.frame(n = nrow(d), events = sum(d$os_event), cut_days = cut_days,
                         events_through_cut = sum(d$os_event[d$os_days <= cut_days]),
                         events_after_cut = sum(d$os_event[d$os_days > cut_days]),
                         n_at_risk_after_cut = sum(d$os_days > cut_days),
                         LR = unname(lr), df = 2L, p = unname(pchisq(lr, 2, lower.tail = FALSE)))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tables <- list(diagnostics = ph, effects = effects, effects_after_365_days = post_year,
               comparison = comparison)
for (label in names(tables)) {
  fwrite(tables[[label]], file.path(out, paste0("tcga_survival_ph_", label, ".tsv")), sep = "\t")
}
print(ph)
print(effects[term == "ECM"])
print(comparison)
