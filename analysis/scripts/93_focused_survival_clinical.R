options(stringsAsFactors = FALSE)
suppressPackageStartupMessages({
  library(data.table)
  library(survival)
})

root <- file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "results/major_revision")
out <- file.path(root, "focused_revision")
legacy <- fread(file.path(Sys.getenv("GBM_ECM_ROOT", unset = getwd()), "data/external/major_revision/TCGA_GBM_legacy_clinicalMatrix.tsv"),
                select = c("sampleID", "CDE_radiation_any", "CDE_chemo_tmz"))
stopifnot(!anyDuplicated(legacy$sampleID))
clinical <- effects <- list()
terms <- c("age10", "male", "M17", "MES", "vascular", "ECM")
adjusters <- c("radio", "chemo", "mgmt")
for (cohort in c("TCGA", "CGGA_325", "CGGA_693")) {
  d <- fread(file.path(root, "bulk", paste0(cohort, "_clinical_scores_and_composition.tsv")))
  if (cohort == "TCGA") {
    k <- match(d$sample, legacy$sampleID)
    d[, `:=`(radio = as.integer(legacy$CDE_radiation_any[k]),
             chemo = as.integer(legacy$CDE_chemo_tmz[k]), mgmt = NA_character_,
             idh = fcase(WHO2021 == "glioblastoma_IDHwt", "Wildtype",
                         WHO2021 == "astrocytoma_IDHmut", "Mutant", default = NA_character_))]
  } else {
    d[, idh := IDH_mutation_status]
  }
  d[, mgmt := tolower(trimws(mgmt))]
  d[mgmt == "", mgmt := NA_character_]
  d[idh == "", idh := NA_character_]
  stopifnot(all(is.na(d$radio) | d$radio %in% c(0, 1)),
            all(is.na(d$chemo) | d$chemo %in% c(0, 1)),
            all(is.na(d$mgmt) | d$mgmt %in% c("methylated", "un-methylated")))
  for (scope in c("histologic", "strict_IDHwt", "strict_cox_common_cases")) {
    s <- if (scope == "histologic") copy(d) else d[strict_primary_IDHwt == TRUE]
    s[, `:=`(age10 = age / 10, ECM = as.numeric(scale(ECM12_rank)),
             M17 = as.numeric(scale(M17_rank)), MES = as.numeric(scale(Verhaak_MES_rank)),
             vascular = log((Vascular_RNA_fraction + 1e-4) / (1 - Vascular_RNA_fraction + 1e-4)))]
    if (scope == "strict_cox_common_cases") {
      s <- s[complete.cases(s[, c("os_days", "os_event", terms), with = FALSE])]
    }
    valid_os <- s[!is.na(os_days) & !is.na(os_event)]
    followup <- survfit(Surv(os_days, 1L - os_event) ~ 1, data = valid_os)
    q <- quantile(s$age, c(.25, .5, .75), na.rm = TRUE)
    clinical[[length(clinical) + 1L]] <- data.table(
      cohort = cohort, scope = scope, n = nrow(s), n_os = nrow(valid_os),
      deaths = sum(valid_os$os_event), age_q1 = q[1], age_median = q[2], age_q3 = q[3],
      age_missing = sum(is.na(s$age)), female = sum(s$male == 0, na.rm = TRUE),
      male = sum(s$male == 1, na.rm = TRUE), sex_missing = sum(is.na(s$male)),
      IDHwt = sum(s$idh == "Wildtype", na.rm = TRUE), IDHmut = sum(s$idh == "Mutant", na.rm = TRUE),
      IDH_missing = sum(is.na(s$idh)), MGMT_methylated = sum(s$mgmt == "methylated", na.rm = TRUE),
      MGMT_unmethylated = sum(s$mgmt == "un-methylated", na.rm = TRUE),
      MGMT_missing = sum(is.na(s$mgmt)), radiation_yes = sum(s$radio == 1, na.rm = TRUE),
      radiation_no = sum(s$radio == 0, na.rm = TRUE), radiation_missing = sum(is.na(s$radio)),
      TMZ_yes = sum(s$chemo == 1, na.rm = TRUE), TMZ_no = sum(s$chemo == 0, na.rm = TRUE),
      TMZ_missing = sum(is.na(s$chemo)),
      median_followup_days = unname(summary(followup)$table[["median"]]))
    if (scope != "strict_cox_common_cases") next
    available <- if (cohort == "TCGA") setdiff(adjusters, "mgmt") else adjusters
    cc <- s[complete.cases(s[, ..available])]
    stopifnot(sum(cc$os_event) >= 5L * (length(terms) + length(available)))
    for (model in c("base_same_cases", "clinically_adjusted")) {
      included <- if (model == "base_same_cases") terms else c(terms, available)
      f <- coxph(reformulate(included, "Surv(os_days, os_event)"), data = cc,
                 ties = "efron", x = TRUE, singular.ok = FALSE)
      cf <- summary(f)$conf.int["ECM", ]
      z <- cox.zph(f)$table
      effects[[length(effects) + 1L]] <- data.table(
        cohort = cohort, model = model, paired_adjusters = paste(available, collapse = "+"),
        n = nrow(cc), events = sum(cc$os_event), HR = cf[["exp(coef)"]],
        lo = cf[["lower .95"]], hi = cf[["upper .95"]],
        PH_global_p = z["GLOBAL", "p"], PH_ECM_p = z["ECM", "p"])
      if (cohort == "TCGA") {
        piecewise <- survSplit(reformulate(included, "Surv(os_days, os_event)"),
                               data = as.data.frame(cc), cut = 365, episode = "interval",
                               start = "start", end = "os_days", event = "os_event")
        piecewise$age_after_year <- piecewise$age10 * (piecewise$interval == 2L)
        piecewise$vascular_after_year <- piecewise$vascular * (piecewise$interval == 2L)
        flex <- coxph(reformulate(c(included, "age_after_year", "vascular_after_year"),
                                   "Surv(start, os_days, os_event)"),
                      data = piecewise, ties = "efron", x = TRUE, singular.ok = FALSE)
        cf <- summary(flex)$conf.int["ECM", ]
        z <- cox.zph(flex)$table
        effects[[length(effects) + 1L]] <- data.table(
          cohort = cohort, model = paste0(model, "_piecewise_age_vascular"),
          paired_adjusters = paste(available, collapse = "+"), n = nrow(cc), events = sum(cc$os_event),
          HR = cf[["exp(coef)"]], lo = cf[["lower .95"]], hi = cf[["upper .95"]],
          PH_global_p = z["GLOBAL", "p"], PH_ECM_p = z["ECM", "p"])
      }
    }
  }
}

dir.create(out, recursive = TRUE, showWarnings = FALSE)
fwrite(rbindlist(clinical), file.path(out, "survival_clinical_characteristics.tsv"), sep = "\t")
fwrite(rbindlist(effects), file.path(out, "survival_treatment_mgmt_common_case.tsv"), sep = "\t")
print(rbindlist(effects))
