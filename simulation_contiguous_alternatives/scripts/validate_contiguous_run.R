# SPDX-License-Identifier: AGPL-3.0-only
# Validate design, pairing, calibration matching, and numerical completeness.

command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "contiguous_utils.R"))

args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "pilot_B50"
B_expected <- if (length(args) >= 2L) as.integer(args[[2L]]) else 50L
raw_path <- file.path(RESULTS_ROOT, "raw", run_label, paste0("contiguous_raw_", run_label, ".rds"))
report_dir <- file.path(RESULTS_ROOT, "validation")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
report_path <- file.path(report_dir, paste0("validation_", run_label, ".txt"))
if (!file.exists(raw_path)) stop("Missing run: ", raw_path)
if (file.exists(report_path)) stop("Refusing to overwrite validation report.")

raw <- readRDS(raw_path)
previous <- load_previous_comparison()
calibration <- load_final_calibration()
tasks <- contiguous_tasks()

pair_counts <- aggregate(method ~ n + c + replicate + dataset_fingerprint, raw, length)
expected_delta <- raw$c / sqrt(raw$n)
positive_tasks <- tasks[tasks$c > 0, ]
decreasing <- all(vapply(split(positive_tasks, positive_tasks$c), function(x) {
  x <- x[order(x$n), ]
  all(diff(x$delta) < 0)
}, logical(1L)))

null_new <- raw[raw$c == 0, ]
null_old <- previous[
  previous$alternative == "null" & previous$alpha == CONTIGUOUS_ALPHA &
    previous$replicate <= B_expected,
  c("replicate", "n", "method", "seed", "dataset_fingerprint", "reject")
]
null_merge <- merge(
  null_old, null_new[, c("replicate", "n", "method", "seed", "dataset_fingerprint", "reject")],
  by = c("replicate", "n", "method"), suffixes = c("_old", "_new"), all = TRUE
)

set.seed(contiguous_seed(2, 500L, 1L))
X_check <- generate_contiguous_location(500L, 2)
beta_hist <- BuildHist(X_check, alpha = CONTIGUOUS_ALPHA, method = "weighted_bonferroni")
d <- ncol(X_check)
beta_level_sum <- sum(beta_hist[, 2L * d + 6L])

checks <- c(
  expected_rows = nrow(raw) == B_expected * nrow(tasks) * length(CONTIGUOUS_METHODS),
  exact_delta_formula = all(abs(raw$delta - expected_delta) < 1e-15),
  positive_delta_decreases_with_n = decreasing,
  null_delta_zero = all(null_new$delta == 0),
  null_source_reused = all(null_new$result_source == "reused_previous_null"),
  four_methods_same_dataset = nrow(pair_counts) == B_expected * nrow(tasks) && all(pair_counts$method == 4L),
  expected_method_set = identical(sort(unique(raw$method)), sort(CONTIGUOUS_METHODS)),
  all_alpha_005 = all(raw$alpha == CONTIGUOUS_ALPHA),
  beta_weighted_bonferroni_sum_005 = abs(beta_level_sum - CONTIGUOUS_ALPHA) < 1e-12,
  calibration_counts_correct = all(table(calibration$n) == CONTIGUOUS_CALIBRATION_SIZE),
  projection_calibration_matched = all(raw$inner_calibration_replicates[raw$method == "Projection-CvM"] == CONTIGUOUS_CALIBRATION_SIZE),
  energy_calibration_matched = all(raw$inner_calibration_replicates[raw$method == "Energy"] == CONTIGUOUS_CALIBRATION_SIZE),
  ksd_bootstraps_matched = all(raw$inner_calibration_replicates[raw$method == "KSD"] == CONTIGUOUS_KSD_BOOTSTRAPS),
  no_parameter_estimation_tuning = !any(grepl("estimate|fitted|standardize", raw$tuning, ignore.case = TRUE)),
  null_seeds_identical = all(null_merge$seed_old == null_merge$seed_new),
  null_fingerprints_identical = all(null_merge$dataset_fingerprint_old == null_merge$dataset_fingerprint_new),
  null_decisions_identical = all(null_merge$reject_old == null_merge$reject_new),
  no_missing_decisions = !any(is.na(raw$reject)),
  no_nonfinite_statistics = !any(!is.finite(raw$statistic[raw$method != "Beta-tree"])),
  no_failed_rows = all(is.na(raw$error_message) | raw$error_message == ""),
  finite_nonnegative_runtimes = all(is.finite(raw$runtime_seconds) & raw$runtime_seconds >= 0)
)

lines <- c(
  paste(names(checks), checks, sep = "="),
  sprintf("beta_tree_level_sum=%.17g", beta_level_sum),
  sprintf("calibration_rows=%d", nrow(calibration)),
  sprintf("reused_null_rows=%d", nrow(null_new)),
  paste0("all_checks_passed=", all(checks))
)
writeLines(lines, report_path)
cat(paste(lines, collapse = "\n"), "\n")
if (!all(checks)) stop("Contiguous-run validation failed.")

