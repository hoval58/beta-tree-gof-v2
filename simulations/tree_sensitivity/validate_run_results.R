# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "pilot_B100"
raw <- readRDS(file.path(paper_root, "results", "tree_sensitivity", "raw", tag,
                         paste0("tree_sensitivity_raw_", tag, ".rds")))

check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  message("PASS: ", message)
}
required <- c(
  "replicate", "seed", "experiment", "null_distribution", "n", "d", "alpha",
  "tree_variant", "threshold_multiplier", "effect",
  "signal_coordinate_if_applicable", "reject", "beta_tree_score",
  "number_of_nodes", "number_of_leaves", "maximum_depth",
  "number_of_significant_regions", "number_of_minimal_significant_regions",
  "runtime_seconds", "precision", "recall", "IoU", "area_Ahat", "error_message"
)
check(all(required %in% names(raw)), "all required raw-output columns are present")
check(!anyDuplicated(raw[c("replicate", "experiment", "n", "effect",
                           "signal_coordinate_if_applicable", "tree_variant",
                           "threshold_multiplier")]),
      "configuration/replicate rows are unique")
B <- max(raw$replicate)
check(nrow(raw) == B * 69L, "no planned pilot configuration is silently dropped")
check(all(raw$tree_variant %in% c("full", "leaves_only")), "tree variants are expected")
check(all(raw$threshold_multiplier %in% c(2, 4, 8)), "thresholds are expected")
check(all(abs(raw$allocated_alpha[raw$error_message == ""] - raw$alpha[raw$error_message == ""]) < 1e-12),
      "all successful simultaneous allocations sum to alpha")
check(all(raw$number_of_tested_nodes[raw$tree_variant == "leaves_only"] ==
            raw$number_of_leaves[raw$tree_variant == "leaves_only"], na.rm = TRUE),
      "leaves-only tests exactly the terminal nodes")

structure_rows <- unique(raw[raw$error_message == "",
  c("n", "d", "threshold_multiplier", "number_of_nodes", "number_of_leaves",
    "maximum_depth", "split_coordinates_used")])
for (key in split(structure_rows,
                  interaction(structure_rows$n, structure_rows$d, drop = TRUE))) {
  by_threshold <- key[order(key$threshold_multiplier), ]
  check(all(diff(by_threshold$maximum_depth) <= 0),
        paste0("depth is monotone for n=", key$n[[1L]], ", d=", key$d[[1L]]))
  check(all(diff(by_threshold$number_of_nodes) <= 0),
        paste0("node count is monotone for n=", key$n[[1L]], ", d=", key$d[[1L]]))
}
localized <- raw$experiment == "localized" & raw$error_message == ""
for (metric in c("precision", "recall", "IoU")) {
  values <- raw[[metric]][localized]
  check(all(is.na(values) | (values >= 0 & values <= 1)),
        paste0(metric, " remains in [0,1]"))
}
check(all(is.finite(raw$runtime_seconds) & raw$runtime_seconds >= 0),
      "every row records a finite nonnegative runtime")
check(all(raw$error_message == ""), "run contains no failed runs")
message("All run-level validation checks passed for ", tag, ".")
