root <- Sys.getenv("GBM_ECM_ROOT", unset = getwd())
audit_dir <- file.path(root, "analysis", "audit")
input_dir <- file.path(root, "data", "analysis_input", "cel")

required <- c(
  "affy", "Biobase", "limma", "sva", "AnnotationDbi",
  "hgu133plus2.db", "data.table", "ggplot2", "openxlsx"
)

available <- vapply(required, requireNamespace, quietly = TRUE, FUN.VALUE = logical(1))

manifest_path <- file.path(audit_dir, "staged_analysis_input_manifest.tsv")
manifest <- read.delim(manifest_path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
cel_files <- list.files(input_dir, pattern = "\\.CEL$", ignore.case = TRUE, full.names = TRUE)

summary <- data.frame(
  item = c(
    "R.version", "platform", "input_cel_files", "manifest_rows",
    paste0("package:", required)
  ),
  value = c(
    R.version.string, R.version$platform, length(cel_files), nrow(manifest),
    ifelse(available, "available", "MISSING")
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary,
  file.path(audit_dir, "reanalysis_environment_check.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

print(summary, row.names = FALSE)

if (length(cel_files) != nrow(manifest)) {
  stop("CEL count does not match staged manifest row count")
}
if (any(!available)) {
  stop("One or more required R packages are missing")
}
