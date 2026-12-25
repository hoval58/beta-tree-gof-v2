# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "dimension_orientation_utils.R"))

validation_dir <- file.path(project_dir, "results", "dimension_orientation", "validation")
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
checks <- character()
check <- function(condition, message) {
  if (!isTRUE(condition)) stop("Validation failed: ", message)
  checks <<- c(checks, paste("PASS:", message))
}

# Exact standard-normal rectangle probabilities, including infinite bounds.
check(identical(standard_normal_rectangle_probability(c(-Inf, -Inf), c(Inf, Inf)), 1),
      "the full R^2 rectangle has probability one")
check(abs(standard_normal_rectangle_probability(c(0, 0), c(Inf, Inf)) - 0.25) < 1e-14,
      "the positive quadrant in R^2 has probability 1/4")
expected_box <- (stats::pnorm(1) - stats::pnorm(-1))^5
check(abs(standard_normal_rectangle_probability(rep(-1, 5), rep(1, 5)) - expected_box) < 1e-14,
      "the [-1,1]^5 probability equals the product formula")
check(abs(standard_normal_rectangle_probability(c(-Inf, 0), c(0, Inf)) - 0.25) < 1e-14,
      "mixed infinite bounds are handled correctly")

# Mean-vector construction and equal Euclidean norms.
for (d in DO_DIMENSIONS) for (delta in DO_DELTAS) {
  check(abs(sqrt(sum(axis_mean(d, delta)^2)) - delta) < 1e-14,
        sprintf("axis mean norm is delta (d=%d, delta=%.2f)", d, delta))
  check(abs(sqrt(sum(diagonal_mean(d, delta)^2)) - delta) < 1e-14,
        sprintf("diagonal mean norm is delta (d=%d, delta=%.2f)", d, delta))
  positions <- unique(c(1L, middle_coordinate(d), d))
  means <- lapply(positions, function(j) axis_mean(d, delta, j))
  check(all(vapply(seq_along(means), function(i) {
    mu <- means[[i]]
    sum(mu != 0) == 1L && mu[[positions[[i]]]] == delta
  }, logical(1L))), sprintf("ordering alternatives differ only by signal coordinate (d=%d)", d))
}

# The paired column operation preserves every column and moves only its order.
set.seed(99117L)
X0 <- matrix(rnorm(200L), ncol = 10L)
for (position in 1:10) {
  ord <- permutation_order(10L, position)
  XP <- X0[, ord, drop = FALSE]
  check(identical(XP[, position], X0[, 1L]) &&
          identical(sort(as.vector(XP)), sort(as.vector(X0))),
        sprintf("column permutation preserves values and places signal at position %d", position))
}

# Generated null moments are close to N_d(0,I_d).
set.seed(77123L)
for (d in DO_DIMENSIONS) {
  X <- generate_shifted_normal(50000L, numeric(d))
  max_mean <- max(abs(colMeans(X)))
  max_cov_error <- max(abs(stats::cov(X) - diag(d)))
  check(max_mean < 0.025 && max_cov_error < 0.035,
        sprintf("null generator has mean approximately 0 and covariance I (d=%d)", d))
}

# Alpha and decision agree exactly with the repository entry point.
set.seed(440044L)
X <- matrix(rnorm(1000L), ncol = 5L)
existing_score <- beta_tree_gof(
  X, standard_normal_rectangle_probability, alpha = DO_ALPHA,
  method = "weighted_bonferroni"
)
adapter <- run_beta_tree_nd(X, DO_ALPHA)
check(isTRUE(all.equal(existing_score, adapter$beta_tree_score)) &&
        identical(existing_score < 1, adapter$reject),
      "adapter matches beta_tree_gof at alpha=0.05")

# Deterministic seeds and task counts.
check(identical(dimension_orientation_seed("orientation", 10, 0.2, 7),
                dimension_orientation_seed("orientation", 10, 0.2, 7)),
      "seeds are deterministic")
pilot_tasks <- standard_tasks("pilot")
check(nrow(pilot_tasks) == 80L, "pilot contains all 80 requested standard configurations")
check(nrow(standard_tasks("null")) == 4L, "null run contains four dimensions")
check(nrow(standard_tasks("main")) == 76L, "main run contains 32 orientation and 44 ordering configurations")

report_path <- file.path(validation_dir, "validation_report.txt")
writeLines(c(
  "Beta-tree dimension/orientation validation", format(Sys.time()), "",
  checks, "", capture.output(sessionInfo())
), report_path)
cat(paste(checks, collapse = "\n"), "\n")
message("Validation report written to: ", normalizePath(report_path))
