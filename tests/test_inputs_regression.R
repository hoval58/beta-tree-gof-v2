# SPDX-License-Identifier: AGPL-3.0-only
register_test("input: dataset and alpha validation", function() {
  cb <- function(lower, upper) 1
  expect_error(beta_tree_gof_fit(NULL, cb), "numeric matrix")
  expect_error(beta_tree_gof_fit(matrix(c(1, NA), ncol = 1L), cb), "finite")
  expect_error(beta_tree_gof_fit(matrix(c(1, NaN), ncol = 1L), cb), "finite")
  expect_error(beta_tree_gof_fit(matrix(c(1, Inf), ncol = 1L), cb), "finite")
  expect_error(beta_tree_gof_fit(matrix(c("a", "b"), ncol = 1L), cb), "numeric")
  expect_error(beta_tree_gof_fit(matrix(1, ncol = 1L), cb), "at least two")
  expect_error(beta_tree_gof_fit(matrix(1:10, ncol = 1L), cb, alpha = 1), "alpha")
  expect_error(beta_tree_gof_fit(matrix(1:10, ncol = 1L), cb, alpha = NA_real_), "alpha")
  expect_error(BuildHist(matrix(1:16, ncol = 1L), method = "unknown"), "unknown")
})

register_test("input: sampler and Monte Carlo size validation", function() {
  X <- matrix(1:20, ncol = 1L)
  expect_error(beta_tree_gof_mc_fit(X, NULL, 100L), "sampler")
  expect_error(beta_tree_gof_mc_fit(X, function(n) matrix(1, nrow = n, ncol = 2L), 10L), "dimension")
  expect_error(beta_tree_gof_mc_fit(X, function(n) matrix(1, nrow = n, ncol = 2L), 10L), "m-by-d")
  expect_error(beta_tree_gof_mc_fit(X, function(n) matrix(1, ncol = 1L), 0L), "positive integer")
  expect_error(beta_tree_cp_interval(11L, 10L, .05), "valid integer")
})

register_test("input: non-finite Monte Carlo sample is rejected", function() {
  X <- matrix(seq_len(20L), ncol = 1L)
  expect_error(beta_tree_gof_mc_fit(X, function(n) matrix(Inf, ncol = 1L), 10L), "finite")
})

register_test("input: invalid null callback root probability is rejected", function() {
  X <- matrix(seq_len(16L), ncol = 1L)
  expect_error(beta_tree_gof_fit(X, function(lower, upper) .5), "root rectangle")
})

register_test("regression: tree structure and node table match current local implementation", function() {
  datasets <- list(
    one_d = matrix(seq_len(40L), ncol = 1L),
    two_d = make_uniform_2d(96L, 811L),
    three_d = { set.seed(812L); matrix(rnorm(240L), ncol = 3L) },
    ragged = make_ragged_1d()
  )
  for (X in datasets) {
    new <- BuildHist(X, alpha = .05, method = "weighted_bonferroni")
    old <- .legacy_beta_tree$BuildHist(X, alpha = .05, method = "weighted_bonferroni")
    expect_equal(as.numeric(new), as.numeric(old), tolerance = 0)
    expect_true(isTRUE(all.equal(attr(new, "kdtree"), attr(old, "kdtree"), tolerance = 0)))
  }
})

register_test("regression: exact score, decisions, and regions match legacy on fixed data", function() {
  set.seed(813L)
  n <- 180L
  affected <- rbinom(n, 1L, .22) == 1L
  X <- matrix(runif(2L * n), ncol = 2L)
  X[affected, 1L] <- runif(sum(affected), .65, .85)
  X[affected, 2L] <- runif(sum(affected), .65, .85)
  p <- function(lower, upper, params = NULL) uniform_square_probability(lower, upper)
  fit <- beta_tree_gof_fit(X, p, alpha = .05)
  old_score <- .legacy_beta_tree$beta_tree_gof(X, p, params = NULL, alpha = .05)
  expect_true(abs(fit$score - old_score) < 1e-15)
  expect_true(fit$reject == (old_score < 1))
  old_hist <- .legacy_beta_tree$BuildHist(X, alpha = .05)
  d <- ncol(X)
  old_p <- apply(old_hist, 1L, function(row) {
    lo <- as.numeric(row[seq_len(d)]); hi <- as.numeric(row[d + seq_len(d)])
    lo[is.na(lo)] <- -Inf; hi[is.na(hi)] <- Inf
    uniform_square_probability(lo, hi)
  })
  old_ok <- old_hist[, 2L * d + 2L] <= old_p & old_p <= old_hist[, 2L * d + 3L]
  expect_equal(fit$node_table$compatible, old_ok)
  expect_equal(fit$significant_rectangles,
               beta_tree_extract_rectangles(fit$node_table, !old_ok))
})

register_test("regression: root-only alpha change is intentional", function() {
  X <- matrix(c(-1, 1), ncol = 1L)
  old <- .legacy_beta_tree$BuildHist(X, alpha = .05)
  new <- BuildHist(X, alpha = .05)
  expect_true(nrow(old) == 1L && nrow(new) == 1L)
  # Legacy ConfLevel has no one-node special case; this is intentionally not
  # treated as a general regression match. Public fit normalizes root to [1,1].
  fit <- beta_tree_gof_fit(X, function(lower, upper) 1)
  expect_true(fit$node_table$ci_lower == 1 && fit$node_table$ci_upper == 1)
  expect_true(fit$score == 1 && !fit$reject)
})

register_test("regression: independent 3D Gaussian and unequal-variance callbacks", function() {
  set.seed(814L)
  X <- matrix(rnorm(300L), ncol = 3L)
  mean <- c(.4, -1.2, 2)
  sd <- c(.8, 1.5, .3)
  cb <- function(lower, upper, params = NULL)
    normal_independent_probability(lower, upper, mean, sd)
  fit <- beta_tree_gof_fit(X, cb, alpha = .05)
  old_score <- .legacy_beta_tree$beta_tree_gof(X, cb, params = NULL, alpha = .05)
  expect_true(abs(fit$score - old_score) < 1e-15)
  expect_true(fit$reject == (old_score < 1))
})

register_test("input: singular PSD Gaussian covariance is accepted; undefined covariance errors", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  singular <- matrix(c(1, 1, 1, 1), nrow = 2L)
  got <- beta_tree_mixture_probability(matrix(c(0, 0), nrow = 1L), list(singular), 1,
                                       c(-1, -1), c(1, 1))
  expect_true(abs(got - (pnorm(1) - pnorm(-1))) < 1e-8)
  expect_error(beta_tree_mixture_probability(matrix(c(0, 0), nrow = 1L),
      list(matrix(NA_real_, 2L, 2L)), 1, c(-1, -1), c(1, 1)))
})

