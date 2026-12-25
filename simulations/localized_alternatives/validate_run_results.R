# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
if (!length(args)) stop("Usage: Rscript validate_run_results.R RUN_LABEL")
run_label <- args[[1L]]
raw_dir <- file.path(project_dir, "results", "localized_alternatives", "raw", run_label)
raw <- readRDS(file.path(raw_dir, paste0("localized_raw_", run_label, ".rds")))
metadata <- readRDS(file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))

if (nrow(raw) != metadata$expected_rows) stop("Raw row count differs from expected row count.")
counts <- table(interaction(raw$study, raw$n, raw$epsilon, raw$region_label, drop = TRUE))
if (any(counts != metadata$B)) stop("At least one configuration has the wrong replicate count.")
if (any(is.na(raw$reject)) || any(nzchar(raw$error_message))) stop("One or more simulations failed.")
if (any(raw$epsilon < 0 | raw$epsilon > 1)) stop("Invalid epsilon.")
if (any(raw$area_Ahat < -1e-12 | raw$area_Ahat > 1 + 1e-12)) stop("Invalid Ahat area.")
for (metric in c("precision", "recall", "IoU", "IoU_unconditional")) {
  values <- raw[[metric]]
  if (any(values < -1e-12 | values > 1 + 1e-12, na.rm = TRUE)) {
    stop(metric, " lies outside [0,1].")
  }
}
nonreject <- !raw$reject
if (any(raw$area_Ahat[nonreject] != 0) || any(raw$intersection_area[nonreject] != 0) ||
    any(raw$IoU_unconditional[nonreject] != 0) ||
    any(!is.na(raw$precision[nonreject])) || any(!is.na(raw$recall[nonreject])) ||
    any(!is.na(raw$IoU[nonreject]))) {
  stop("Non-rejection localization fields violate their definitions.")
}
message(sprintf("Validated %s: %d rows, %d configurations, B=%d, no failures.",
                run_label, nrow(raw), length(counts), metadata$B))
