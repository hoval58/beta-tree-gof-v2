# SPDX-License-Identifier: AGPL-3.0-only
# Run from the repository root with: source("examples/04_minimal_rectangles.R")
source("R/load_beta_tree.R")
set.seed(20261223)
n <- 250L
affected <- stats::rbinom(n, 1L, 0.20) == 1L
X <- matrix(stats::runif(2L * n), ncol = 2L)
X[affected, 1L] <- stats::runif(sum(affected), 0.65, 0.85)
X[affected, 2L] <- stats::runif(sum(affected), 0.65, 0.85)
unit_square <- function(lower, upper) {
  prod(pmax(0, pmin(upper, 1) - pmax(lower, 0)))
}
fit <- beta_tree_gof_fit(X, unit_square, alpha = 0.05)
print(fit)
print(fit$significant_rectangles)
print(fit$minimal_significant_rectangles)
plot_file <- tempfile(fileext = ".pdf")
pdf(plot_file)
plot_beta_tree_rectangles(fit, X = X, xlim = c(0, 1), ylim = c(0, 1),
                          main = "Minimal significant Beta-tree rectangles")
dev.off()
unlink(plot_file)
