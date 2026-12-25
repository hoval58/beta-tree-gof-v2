# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
study_label <- if (length(args)) args[[1L]] else "final_B1000"
summary_dir <- file.path(project_dir, "results", "dimension_orientation", "summaries", study_label)
raw <- readRDS(file.path(summary_dir, paste0("combined_raw_", study_label, ".rds")))
summary <- readRDS(file.path(summary_dir, "power_runtime_summary.rds"))
validation_dir <- file.path(project_dir, "results", "dimension_orientation", "validation")
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
checks <- character()
check <- function(condition, message) {
  if (!isTRUE(condition)) stop("Final validation failed: ", message)
  checks <<- c(checks, paste("PASS:", message))
}

required <- c(
  "replicate", "seed", "n", "d", "alpha", "delta", "experiment",
  "orientation", "signal_position", "signal_coordinate", "theta_if_applicable",
  "reject", "beta_tree_score", "number_of_tree_nodes", "maximum_tree_depth",
  "number_of_significant_regions", "runtime_seconds", "error_message"
)
check(all(required %in% names(raw)), "raw output contains every required field")
check(nrow(raw) == 103000L, "combined final output has 103,000 expected rows")
check(all(raw$n == 1000L) && all(raw$alpha == 0.05), "all rows use n=1000 and alpha=0.05")
check(!anyNA(raw$reject) && !any(nzchar(raw$error_message)), "no failed run was discarded or remains unresolved")
check(all(is.finite(raw$runtime_seconds)) && all(raw$runtime_seconds > 0),
      "all raw runtimes are positive, finite, and unrounded")
check(all(raw$number_of_tree_nodes == 127L), "all trees contain 127 nodes")
check(all(raw$maximum_tree_depth == 6L), "all trees have maximum depth 6")

for (experiment in c("null", "orientation", "ordering", "rotation")) {
  z <- summary[summary$experiment == experiment, ]
  check(nrow(z) > 0L && all(z$B == 1000L),
        paste0(experiment, " configurations each contain B=1000 replicates"))
}
perm_summary <- summary[summary$experiment == "permutation", ]
check(nrow(perm_summary) == 20L && all(perm_summary$B == 1000L),
      "all 20 permutation position/effect configurations contain B=1000 datasets")

orientation <- raw[raw$experiment == "orientation", ]
orientation_id <- paste(orientation$d, orientation$delta, orientation$replicate, sep = "|")
orientation_groups <- split(seq_len(nrow(orientation)), orientation_id)
check(all(vapply(orientation_groups, function(i) {
  length(i) == 2L && length(unique(orientation$seed[i])) == 1L &&
    setequal(orientation$orientation[i], c("axis", "diagonal"))
}, logical(1L))), "axis and diagonal configurations use paired seeds")

ordering <- raw[raw$experiment == "ordering", ]
ordering_id <- paste(ordering$d, ordering$delta, ordering$replicate, sep = "|")
ordering_groups <- split(seq_len(nrow(ordering)), ordering_id)
check(all(vapply(ordering_groups, function(i) {
  expected <- if (ordering$d[i[[1L]]] == 2L) 2L else 3L
  length(i) == expected && length(unique(ordering$seed[i])) == 1L
}, logical(1L))), "first/middle/last configurations use paired seeds without d=2 duplication")

permutation <- raw[raw$experiment == "permutation", ]
permutation_id <- paste(permutation$delta, permutation$replicate, sep = "|")
permutation_groups <- split(seq_len(nrow(permutation)), permutation_id)
check(all(vapply(permutation_groups, function(i) {
  length(i) == 10L && length(unique(permutation$seed[i])) == 1L &&
    setequal(permutation$signal_coordinate[i], 1:10)
}, logical(1L))), "every paired permutation dataset is evaluated at all ten positions")

type1 <- summary[summary$experiment == "null", ]
check(nrow(type1) == 4L && setequal(type1$d, c(2L, 5L, 10L, 20L)),
      "final type-I experiment covers all four dimensions")
check(all(type1$number_of_failures == 0L), "final type-I experiment has no failures")

report_path <- file.path(validation_dir, paste0("final_results_validation_", study_label, ".txt"))
writeLines(c(
  paste("Final results validation:", study_label), format(Sys.time()), "", checks,
  "", capture.output(sessionInfo())
), report_path)
cat(paste(checks, collapse = "\n"), "\n")
message("Final validation report written to: ", normalizePath(report_path))
