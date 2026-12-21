options(stringsAsFactors = FALSE)
root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
local_library <- file.path(root, "analysis", "R_library")
.libPaths(c(local_library, .libPaths()))
Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
suppressPackageStartupMessages({
  library(data.table)
  library(BayesPrism)
})
args <- commandArgs(trailingOnly = TRUE)
smoke <- "--smoke" %in% args
core_arg <- sub("^--cores=", "", grep("^--cores=", args, value = TRUE))
cores <- if (length(core_arg)) as.integer(core_arg[1]) else 1L
all_cohorts <- c("TCGA", "CGGA_325", "CGGA_693")
cohort_arg <- sub("^--cohort=", "", grep("^--cohort=", args, value = TRUE))
stopifnot(is.finite(cores), cores > 0, length(cohort_arg) <= 1L, all(cohort_arg %in% all_cohorts))
cohorts <- if (length(cohort_arg)) cohort_arg else if (smoke) "TCGA" else all_cohorts
base <- file.path(root, "results", "major_revision")
out <- file.path(base, "focused_revision")
inputs <- file.path(out, "bayesprism_inputs")

matrix_from <- function(path) {
  dat <- fread(path, data.table = FALSE)
  x <- as.matrix(dat[, -1, drop = FALSE])
  rownames(x) <- dat[[1]]
  stopifnot(!anyDuplicated(rownames(x)), all(is.finite(x)), all(x >= 0))
  x
}

to_working_counts <- function(expression, depth = 100000L) {
  stopifnot(all(rowSums(expression) > 0))
  x <- depth * expression / rowSums(expression)
  rounded <- floor(x)
  remaining <- as.integer(depth - rowSums(rounded))
  for (i in seq_len(nrow(x))) {
    largest <- order(x[i, ] - rounded[i, ], decreasing = TRUE)[seq_len(remaining[i])]
    rounded[i, largest] <- rounded[i, largest] + 1
  }
  stopifnot(all(rowSums(rounded) == depth))
  rounded
}

reference_file <- file.path(inputs, "reference_GEP.tsv")
labels_file <- file.path(inputs, "reference_labels.tsv")
reference <- matrix_from(reference_file)
labels <- fread(labels_file)
stopifnot(identical(rownames(reference), labels$cell_state))
control <- list(seed = 9701, chain.length = if (smoke) 40L else 1000L,
                burn.in = if (smoke) 20L else 500L, thinning = 2L)
checkpoint_dir <- file.path(out, "bayesprism_checkpoints")
if (!smoke) dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
fractions <- results <- list()
for (cohort in cohorts) {
  mixture_file <- file.path(inputs, paste0(cohort, "_mixture.tsv"))
  mixture <- matrix_from(mixture_file)
  if (smoke) mixture <- mixture[seq_len(3L), , drop = FALSE]
  mixture <- to_working_counts(mixture)
  stopifnot(identical(colnames(reference), colnames(mixture)))
  signature <- list(inputs = unname(tools::md5sum(c(reference_file, labels_file, mixture_file))),
                    package = as.character(packageVersion("BayesPrism")), control = control,
                    working_depth = 100000L, stage = "first", outlier_cut = 1)
  checkpoint <- file.path(checkpoint_dir, paste0(cohort, ".rds"))
  saved <- if (!smoke && file.exists(checkpoint)) readRDS(checkpoint) else NULL
  reused <- !is.null(saved) && identical(saved$signature, signature)
  if (reused) {
    share <- saved$share
    message("Reusing verified checkpoint for ", cohort)
  } else {
    prism <- new.prism(reference = reference, mixture = mixture, input.type = "GEP",
                       cell.type.labels = labels$cell_type, cell.state.labels = labels$cell_state,
                       key = "Malignant", outlier.cut = 1)
    model <- run.prism(prism, n.cores = cores, update.gibbs = FALSE, gibbs.control = control)
    share <- get.fraction(model, which.theta = "first", state.or.type = "type")
  }
  stopifnot(identical(rownames(mixture), rownames(share)),
            all(is.finite(share)), all(share >= 0), max(abs(rowSums(share) - 1)) < 1e-6,
            all(c("Endothelial", "Pericytes", "Malignant", "Other") %in% colnames(share)))
  if (smoke) {
    print(share)
    next
  }
  if (!reused) {
    temporary <- tempfile(pattern = paste0(cohort, "-"), tmpdir = checkpoint_dir)
    saveRDS(list(signature = signature, share = share), temporary)
    if (file.exists(checkpoint)) unlink(checkpoint)
    if (!file.rename(temporary, checkpoint)) stop("Unable to save checkpoint for ", cohort)
  }
  composition <- as.data.table(share, keep.rownames = "sample_key")
  composition[, cohort := cohort]
  fractions[[cohort]] <- composition
  scores <- fread(file.path(base, "bulk", paste0(cohort, "_clinical_scores_and_composition.tsv")),
                   select = c("sample_key", "strict_primary_IDHwt", "ECM12_z", "Verhaak_MES_disjoint_z"))
  d <- merge(scores, composition, by = "sample_key")
  stopifnot(nrow(d) == nrow(scores), !anyDuplicated(d$sample_key))
  d[, `:=`(vascular_RNA = Endothelial + Pericytes,
           vascular = log((Endothelial + Pericytes + 1e-4) / (Other + 1e-4)),
           malignant = log((Malignant + 1e-4) / (Other + 1e-4)),
           myeloid = log((Myeloid + 1e-4) / (Other + 1e-4)),
           glial = log((Astrocytes + Oligodendrocytes + 1e-4) / (Other + 1e-4)),
           vlmc = log((VLMC + 1e-4) / (Other + 1e-4)),
           MES = Verhaak_MES_disjoint_z)]
  for (scope in c("all_primary", "strict_primary_IDHwt")) {
    s <- if (scope == "all_primary") d else d[strict_primary_IDHwt == TRUE]
    reference_fit <- lm(ECM12_z ~ MES, data = s)
    joint <- lm(ECM12_z ~ MES + vascular, data = s)
    full <- lm(ECM12_z ~ MES + vascular + malignant + myeloid + glial + vlmc, data = s)
    r2 <- function(fit) summary(fit)$r.squared
    bounds <- confint(full)["vascular", ]
    results[[length(results) + 1L]] <- data.table(
      cohort = cohort, scope = scope, n = nrow(s),
      rho_vascular = cor(s$ECM12_z, s$vascular_RNA, method = "spearman"),
      rho_pericyte = cor(s$ECM12_z, s$Pericytes, method = "spearman"),
      rho_endothelial = cor(s$ECM12_z, s$Endothelial, method = "spearman"),
      delta_r2_after_MES = r2(joint) - r2(reference_fit),
      delta_r2_vascular_full = r2(full) - r2(update(full, . ~ . - vascular)),
      beta_vascular_full = unname(coef(full)[["vascular"]]),
      beta_vascular_low = bounds[1], beta_vascular_high = bounds[2])
  }
  cat("Completed ", cohort, ": ", nrow(composition), " samples\n", sep = "")
}
if (!smoke && identical(cohorts, all_cohorts)) {
  fwrite(rbindlist(fractions), file.path(out, "bulk_bayesprism_posterior_fractions.tsv"), sep = "\t")
  fwrite(rbindlist(results), file.path(out, "bulk_bayesprism_associations.tsv"), sep = "\t")
  print(rbindlist(results))
}
