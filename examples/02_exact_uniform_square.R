# SPDX-License-Identifier: AGPL-3.0-only
# Run from the repository root with: source("examples/02_exact_uniform_square.R")
source("R/load_beta_tree.R")
set.seed(20261221)
X <- matrix(stats::runif(160), ncol = 2L)
uniform_square_rectangle <- function(lower, upper) {
  prod(pmax(0, pmin(upper, 1) - pmax(lower, 0)))
}
fit <- beta_tree_gof_fit(X, uniform_square_rectangle, alpha = 0.05)
print(fit)
cat("Significant rectangles:", nrow(fit$significant_rectangles), "\n")
