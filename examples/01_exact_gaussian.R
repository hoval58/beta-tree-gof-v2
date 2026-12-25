# SPDX-License-Identifier: AGPL-3.0-only
# Run from the repository root with: source("examples/01_exact_gaussian.R")
source("R/load_beta_tree.R")
set.seed(20261220)
X <- cbind(stats::rnorm(120, mean = 0), stats::rnorm(120, mean = 0))
gaussian_rectangle <- function(lower, upper) {
  prod(stats::pnorm(upper) - stats::pnorm(lower))
}
fit <- beta_tree_gof_fit(X, gaussian_rectangle, alpha = 0.05)
print(fit)
cat("Minimal significant rectangles (rows):", nrow(fit$minimal_significant_rectangles), "\n")
