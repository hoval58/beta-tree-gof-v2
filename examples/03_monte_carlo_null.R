# SPDX-License-Identifier: AGPL-3.0-only
# Run from the repository root with: source("examples/03_monte_carlo_null.R")
source("R/load_beta_tree.R")
set.seed(20261222)
X <- matrix(stats::rnorm(120 * 2L), ncol = 2L)
normal_sampler <- function(n) matrix(stats::rnorm(2L * n), ncol = 2L)
fit <- beta_tree_gof_mc_fit(X, normal_sampler, m = 2000L,
                            alpha = 0.05, seed = 8128L)
print(fit)
cat("Family budgets:", fit$monte_carlo$beta_tree_family_alpha,
    fit$monte_carlo$cp_family_alpha, "\n")
