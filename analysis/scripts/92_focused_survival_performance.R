options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "focused_revision")
metrics <- fread(file.path(root, "survival", "frozen_TCGA_transfer.tsv"))
horizons <- data.table(label = c("12m AUC", "18m AUC", "24m AUC", "Uno C"),
                       days = c(365.25, 547.875, 730.5, 730))
cohorts <- c("TCGA", "CGGA_325", "CGGA_693")
eligibility <- fread(file.path(root, "survival", "eligibility.tsv"))
eligibility <- eligibility[scope == "primary_IDHwt_adult" & common_complete_case == TRUE]

risk <- rbindlist(lapply(cohorts, function(cohort_name) {
  d <- fread(file.path(root, "bulk", paste0(cohort_name, "_clinical_scores_and_composition.tsv")))
  cols <- c("os_days", "os_event", "age", "male", "M17_rank", "Verhaak_MES_rank",
            "ECM12_rank", "Vascular_RNA_fraction")
  d <- d[strict_primary_IDHwt == TRUE]
  d <- d[complete.cases(d[, ..cols])]
  expected <- eligibility[cohort == cohort_name]
  stopifnot(nrow(expected) == 1L, expected$n == nrow(d), expected$events == sum(d$os_event))
  stopifnot(all(d$os_days > 0), all(d$os_event %in% c(0, 1)), !anyDuplicated(d$sample_key))
  censoring <- survfit(Surv(os_days, 1L - os_event) ~ 1, data = d)
  follow_up <- unname(summary(censoring)$table[["median"]])
  rbindlist(lapply(seq_len(nrow(horizons)), function(i) {
    day <- horizons$days[i]
    deaths <- sum(d$os_days <= day & d$os_event == 1L)
    censored <- sum(d$os_days <= day & d$os_event == 0L)
    known_beyond <- sum(d$os_days > day)
    stopifnot(deaths + censored + known_beyond == nrow(d))
    data.table(cohort = cohort_name, n = nrow(d), events = sum(d$os_event),
               reverse_km_median_followup_days = follow_up, horizon = horizons$label[i],
               horizon_days = day, n_at_risk_at_horizon = sum(d$os_days >= day),
               n_known_beyond_horizon = known_beyond, n_deaths_through_horizon = deaths,
               n_censored_through_horizon = censored)
  }))
}))

families <- list(
  "Harrell C" = c("Harrell_base", "Harrell_benchmark", "Harrell_full", "delta_Harrell"),
  "Uno C" = c("Uno730_base", "Uno730_benchmark", "Uno730_full", "delta_Uno730")
)
for (month in c("12m", "18m", "24m")) {
  families[[paste(month, "AUC")]] <- paste0(c("AUC_clinical_", "AUC_benchmark_",
                                             "AUC_full_", "delta_AUC_"), month)
}
map <- rbindlist(lapply(names(families), function(family) {
  data.table(horizon = family, metric = families[[family]],
             model = c("clinical", "clinical + M17 + MES",
                       "clinical + M17 + MES + ECM-12", "increment from ECM-12"))
}))
stopifnot(setequal(metrics$metric, map$metric),
          !anyDuplicated(metrics[, .(target, metric)]),
          all(metrics[, .N, by = target]$N == nrow(map)))
metrics <- merge(metrics, map, by = "metric")
support <- risk[cohort != "TCGA"]
support <- rbind(support, unique(support[, .(cohort, n, events, reverse_km_median_followup_days,
                                           horizon = "Harrell C")]), fill = TRUE)
performance <- merge(metrics, support, by.x = c("target", "horizon"), by.y = c("cohort", "horizon"))
stopifnot(nrow(performance) == nrow(metrics), all(performance$n.x == performance$n.y),
          all(performance$events.x == performance$events.y))
performance[, `:=`(n = n.x, events = events.x, n.x = NULL, n.y = NULL,
                    events.x = NULL, events.y = NULL)]
setorder(performance, target, horizon, metric)
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(performance, file.path(out, "survival_external_performance_with_risk_sets.tsv"), sep = "\t")
fwrite(risk, file.path(out, "survival_followup_risk_sets.tsv"), sep = "\t")
print(risk[, .(cohort, horizon, n_at_risk_at_horizon, n_known_beyond_horizon)])
