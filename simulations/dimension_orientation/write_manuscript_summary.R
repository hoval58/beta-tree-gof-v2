# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
study_label <- if (length(args)) args[[1L]] else "final_B1000"
summary_dir <- file.path(project_dir, "results", "dimension_orientation", "summaries", study_label)
summary <- readRDS(file.path(summary_dir, "power_runtime_summary.rds"))
type1 <- utils::read.csv(file.path(summary_dir, "type1_error_table.csv"))
paired <- utils::read.csv(file.path(summary_dir, "permutation_paired_summary.csv"))

rate <- function(experiment, d, delta, orientation = NA_character_, position = NA_character_) {
  z <- summary$experiment == experiment & summary$d == d & summary$delta == delta
  if (!is.na(orientation)) z <- z & summary$orientation == orientation
  if (!is.na(position)) z <- z & summary$signal_position == position
  if (sum(z, na.rm = TRUE) != 1L) stop("Could not identify one summary row.")
  summary$rejection_rate[which(z)]
}
fmt <- function(x, digits = 3L) formatC(x, digits = digits, format = "f")

orientation_rows <- summary[summary$experiment == "orientation", ]
ordering_rows <- summary[summary$experiment == "ordering", ]
rotation_rows <- summary[summary$experiment == "rotation", ]
runtime <- utils::read.csv(file.path(summary_dir, "runtime_table.csv"))
null_runtime <- runtime[runtime$experiment == "null", ]
axis_runtime <- runtime[runtime$experiment == "orientation", ]

lines <- c(
  "# Beta-tree dimension, orientation, and coordinate-order sensitivity",
  "",
  "## Design",
  "",
  paste0(
    "We tested the unchanged weighted-Bonferroni Beta-tree procedure under the fully specified null ",
    "N_d(0,I_d), with n=1000, alpha=0.05, d in {2,5,10,20}, and B=1000. ",
    "Rectangle probabilities were computed exactly as products of univariate standard-normal ",
    "probabilities. Axis and diagonal alternatives had the same Euclidean mean-shift norm. ",
    "No mean or covariance parameters were estimated."
  ),
  "",
  "## Empirical size",
  "",
  paste0(
    "Empirical type-I error was ", paste(sprintf("%.3f (d=%d)", type1$empirical_type1_error, type1$d), collapse = ", "),
    ". The corresponding MCSEs ranged from ", fmt(min(type1$MCSE), 4), " to ",
    fmt(max(type1$MCSE), 4), ". Thus size showed no monotone deterioration with dimension; ",
    "the d=5 estimate was somewhat conservative, while the other estimates were close to 0.05 at this Monte Carlo resolution."
  ),
  "",
  "## Dimension and orientation",
  "",
  paste0(
    "Power for the axis-aligned shift was comparatively stable across dimension. At shift norm 0.10 it was ",
    paste(fmt(vapply(c(2,5,10,20), function(d) rate("orientation", d, 0.10, "axis"), numeric(1)), 3), collapse = ", "),
    " for d=2,5,10,20; at norm 0.20 the corresponding values were ",
    paste(fmt(vapply(c(2,5,10,20), function(d) rate("orientation", d, 0.20, "axis"), numeric(1)), 3), collapse = ", "), "."
  ),
  paste0(
    "In contrast, diagonal-shift power fell sharply with dimension despite identical Euclidean shift norm. ",
    "At norm 0.10 it declined from ", fmt(rate("orientation", 2, 0.10, "diagonal")), " at d=2 to ",
    fmt(rate("orientation", 20, 0.10, "diagonal")), " at d=20; at norm 0.20 it declined from ",
    fmt(rate("orientation", 2, 0.20, "diagonal")), " to ",
    fmt(rate("orientation", 20, 0.20, "diagonal")), ". The equal-norm axis/diagonal gap therefore grew with dimension."
  ),
  "",
  "## Coordinate ordering",
  "",
  paste0(
    "The position of the informative coordinate materially affected power. For d=10 and shift norm 0.20, ",
    "power was ", fmt(rate("ordering", 10, 0.20, position = "first")), " for the first coordinate, ",
    fmt(rate("ordering", 10, 0.20, position = "middle")), " for the middle coordinate, and ",
    fmt(rate("ordering", 10, 0.20, position = "last")), " for the last coordinate. For d=20, ",
    "the corresponding values were ", fmt(rate("ordering", 20, 0.20, position = "first")), ", ",
    fmt(rate("ordering", 20, 0.20, position = "middle")), ", and ",
    fmt(rate("ordering", 20, 0.20, position = "last")), "."
  ),
  paste0(
    "With n=1000, every fitted tree had 127 nodes and maximum depth 6 under the existing stopping rule. ",
    "Consequently, coordinates after position 6 were never split on. This explains why d=20 middle ",
    "(position 10) and last (position 20) results were identical within paired replicates and remained near null rejection rates even for large shifts."
  ),
  "",
  "## Explicit paired permutation study",
  "",
  paste0(
    "At d=10, moving the same informative variable through positions 1,...,10 reduced power from ",
    fmt(rate("permutation", 10, 0.10, position = "position_1")), " to ",
    fmt(rate("permutation", 10, 0.10, position = "position_10")), " at shift norm 0.10, and from ",
    fmt(rate("permutation", 10, 0.20, position = "position_1")), " to ",
    fmt(rate("permutation", 10, 0.20, position = "position_10")), " at norm 0.20."
  ),
  paste0(
    "The reject/non-reject decision changed across permutations for ",
    fmt(paired$proportion_decision_changes[paired$delta == 0.10], 3), " of datasets at norm 0.10 and ",
    fmt(paired$proportion_decision_changes[paired$delta == 0.20], 3), " at norm 0.20. ",
    "These are paired quantities: each dataset was evaluated at every coordinate position and was not treated as ten independent datasets."
  ),
  "",
  "## Optional two-dimensional rotation check",
  "",
  paste0(
    "At shift norm 0.20, rejection rates at angles 0, pi/8, and pi/4 were ",
    paste(fmt(rotation_rows$rejection_rate[order(rotation_rows$theta_if_applicable)], 3), collapse = ", "),
    ", respectively. This small check shows a modest orientation difference in d=2, much smaller than the high-dimensional axis/diagonal gaps."
  ),
  "",
  "## Runtime and tree complexity",
  "",
  paste0(
    "Under the null, median end-to-end runtime increased from ",
    fmt(null_runtime$median_runtime_milliseconds[null_runtime$d == 2], 2), " ms at d=2 to ",
    fmt(null_runtime$median_runtime_milliseconds[null_runtime$d == 20], 2), " ms at d=20. ",
    "For the representative axis shift of norm 0.20, it increased from ",
    fmt(axis_runtime$median_runtime_milliseconds[axis_runtime$d == 2], 2), " ms to ",
    fmt(axis_runtime$median_runtime_milliseconds[axis_runtime$d == 20], 2), " ms."
  ),
  paste0(
    "Node count (127) and maximum depth (6) did not change with dimension because they are determined by n ",
    "and the unchanged minimum-node-size stopping rule in this design. Runtime nevertheless increased modestly ",
    "because sorting and exact rectangle-probability calculations operate on higher-dimensional rows."
  ),
  "",
  "## Interpretation",
  "",
  paste0(
    "Because the current Beta-tree construction uses axis-aligned rectangles and deterministic cycling through ",
    "coordinates, it is not invariant to rotations or permutations of the variables. This sensitivity study ",
    "shows that the resulting effect on power can be substantial, especially when signal is spread over many ",
    "coordinates or occurs after the coordinates reached by the finite-depth tree. This is a limitation of the ",
    "current construction. The empirical-size results do not suggest that the power patterns are caused by severe ",
    "dimension-dependent size distortion."
  ),
  "",
  "The non-monotone differences among a few adjacent dimension/effect settings are small relative to the main patterns and are compatible with Monte Carlo variation and the discrete nodewise rejection rule. No claim of rotation or permutation invariance is made."
)

output_path <- file.path(summary_dir, "manuscript_summary.md")
writeLines(lines, output_path, useBytes = TRUE)
message("Manuscript summary written to: ", normalizePath(output_path))
