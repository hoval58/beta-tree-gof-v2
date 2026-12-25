# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
.libPaths(c(file.path(script_dir, "library"), .libPaths()))
source(file.path(project_dir, "simulations", "global_gof", "data_generators.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "competitor_methods.R"))

assert_close <- function(x, y, tolerance, label) {
  if (any(abs(x - y) > tolerance)) stop(label, ": expected ", y, "; got ", x)
}

directions <- projection_directions_2d()
assert_close(rowSums(directions^2), rep(1, nrow(directions)), 1e-12,
             "Projection directions are not unit length")
if (nrow(unique(round(directions, 12))) != PROJECTION_CVM_DIRECTIONS) {
  stop("Projection directions are not unique.")
}

# Hand-checkable univariate CvM formula and invariance to row order.
u <- c(0.1, 0.4, 0.8)
manual <- 1 / 36 + sum((sort(u) - c(1, 3, 5) / 6)^2)
assert_close(univariate_cvm_uniform_statistic(u), manual, 1e-14, "CvM formula")
set.seed(42)
X <- generate_null(250L)
assert_close(projection_cvm_statistic(X), projection_cvm_statistic(X[sample(250L), ]),
             1e-12, "Projection statistic row invariance")

# Validate the analytic E||x-Y|| expression against high-accuracy simulation.
set.seed(777)
Y <- matrix(rnorm(2000000L), ncol = 2L)
for (point in list(c(0, 0), c(1, -0.5), c(3, 2))) {
  simulated <- mean(sqrt(rowSums(sweep(Y, 2L, point, "-")^2)))
  analytic <- normal2_expected_distance(sum(point^2))
  assert_close(analytic, simulated, 0.004, "Analytic Gaussian expected distance")
}
assert_close(normal2_expected_distance(0), sqrt(pi / 2), 1e-12,
             "Centered Gaussian expected distance")

# Fixed-null methods must respond to changes in location; they do not center X.
shifted <- X
shifted[, 1L] <- shifted[, 1L] + 2
if (projection_cvm_statistic(shifted) <= projection_cvm_statistic(X)) {
  stop("Projection-CvM appears to remove a location shift.")
}
if (energy_fixed_normal_statistic(shifted) <= energy_fixed_normal_statistic(X)) {
  stop("Energy statistic appears to remove a location shift.")
}

if (!requireNamespace("steinsampling", quietly = TRUE)) stop("steinsampling is unavailable.")
if (!identical(standard_normal_score(X), -X)) stop("KSD score is not exactly -X.")
set.seed(901)
ksd <- run_ksd(X, nboot = 99L, method_seed = 901L)
if (!is.finite(ksd$statistic) || ksd$p_value < 0 || ksd$p_value > 1) {
  stop("Invalid KSD output.")
}

output_dir <- file.path(project_dir, "results", "gof_comparison", "validation")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c(
  "All competitor-method validation checks passed.",
  "Projection-CvM uses fixed unit directions and the fixed Phi transform.",
  "Energy uses analytic N2(0,I2) expectations without centering or scaling X.",
  "KSD uses the exact score -X and returned a valid bootstrap p-value.",
  sprintf("steinsampling version: %s", as.character(utils::packageVersion("steinsampling")))
), file.path(output_dir, "competitor_method_validation.txt"))
message("All competitor-method validation checks passed.")
