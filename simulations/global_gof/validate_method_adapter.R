# SPDX-License-Identifier: AGPL-3.0-only
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "methods.R"))

set.seed(440044L)
X <- matrix(rnorm(1000L), ncol = 2L)
for (alpha in c(0.05, 0.10)) {
  existing_score <- beta_tree_gof(
    X, null_standard_normal_2d, alpha = alpha,
    method = "weighted_bonferroni"
  )
  adapter_result <- run_beta_tree(X, alpha)
  stopifnot(
    identical(existing_score < 1, adapter_result$reject),
    isTRUE(all.equal(existing_score, adapter_result$score))
  )
}
message("Beta-tree adapter matches beta_tree_gof() at both alpha levels.")
