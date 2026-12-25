# SPDX-License-Identifier: AGPL-3.0-only
# Run from the repository root with: source("examples/05_mixture_selection.R")
source("R/load_beta_tree.R")
if (!requireNamespace("mvtnorm", quietly = TRUE)) stop("Package mvtnorm is required.")
set.seed(20261224)
X <- rbind(matrix(stats::rnorm(100, mean = -1, sd = 0.7), ncol = 2L),
           matrix(stats::rnorm(100, mean = 1, sd = 0.7), ncol = 2L))
fit <- beta_tree_mixture_select(X, candidates = 2:4, alpha = 0.10,
                                true_components = 2L)
cat("Selected components:", fit$selected_components, "\n")
cat("Selected score:", fit$selected_score, "\n")
cat("Score one achieved:", fit$achieved_score_one, "\n")
cat("Maximum score:", fit$maximum_score, "\n")
cat("Known-count recovery:", fit$recovery, "\n")
print(fit$candidate_scores)
