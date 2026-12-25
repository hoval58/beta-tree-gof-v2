# SPDX-License-Identifier: AGPL-3.0-only
register_test("probability: uniform square full-space, outside, and partial overlap", function() {
  p <- uniform_square_probability
  expect_true(p(c(-Inf, -Inf), c(Inf, Inf)) == 1)
  expect_true(p(c(2, 2), c(3, 3)) == 0)
  expect_true(abs(p(c(-1, 0.25), c(0.5, 1.5)) - 0.375) < 1e-14)
  expect_true(p(c(0, 0), c(1, 1)) == 1)
})

register_test("probability: independent standard Gaussian rectangle", function() {
  p <- normal_independent_probability(c(-Inf, -1), c(0, Inf), c(0, 0), c(1, 1))
  expect_true(abs(p - 0.5 * pnorm(1)) < 1e-14)
})

register_test("probability: nonzero means and unequal marginal variances", function() {
  mean <- c(1.5, -2)
  sd <- c(0.5, 3)
  lower <- c(1, -Inf)
  upper <- c(2.5, -2)
  p <- normal_independent_probability(lower, upper, mean, sd)
  expected <- (pnorm(2) - pnorm(-1)) * (pnorm(0) - pnorm(-Inf))
  expect_true(abs(p - expected) < 1e-14)
})

register_test("probability: child probabilities partition a continuous parent", function() {
  left <- normal_independent_probability(c(-Inf, -Inf), c(0, Inf), c(.4, -.2), c(1.3, .7))
  right <- normal_independent_probability(c(0, -Inf), c(Inf, Inf), c(.4, -.2), c(1.3, .7))
  expect_true(abs(left + right - 1) < 1e-14)
})

register_test("probability: callback receives documented infinite boundaries", function() {
  calls <- list()
  cb <- function(lower, upper) {
    calls[[length(calls) + 1L]] <<- list(lower = lower, upper = upper)
    if (all(is.infinite(lower)) && all(lower < 0) && all(is.infinite(upper)) && all(upper > 0)) 1 else 0.5
  }
  X <- matrix(seq_len(16L), ncol = 1L)
  beta_tree_gof_fit(X, cb, alpha = .05)
  expect_true(length(calls) == 3L)
  expect_true(identical(calls[[1L]]$lower, -Inf) && identical(calls[[1L]]$upper, Inf))
})

register_test("probability: invalid callback outputs raise informative errors", function() {
  X <- matrix(seq_len(16L), ncol = 1L)
  expect_error(beta_tree_gof_fit(X, function(lower, upper) 2), "probability")
  expect_error(beta_tree_gof_fit(X, function(lower, upper) c(.2, .3)), "one finite")
  expect_error(beta_tree_gof_fit(X, function(lower, upper) NA_real_), "one finite")
})

register_test("probability: mvtnorm mixture helper equals independent weighted calculation", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  means <- rbind(c(-1, .5), c(2, -2))
  sds <- rbind(c(.7, 1.2), c(1.5, .4))
  covs <- lapply(seq_len(2L), function(k) diag(sds[k, ]^2))
  weights <- c(.3, .7)
  lo <- c(-.5, -1); hi <- c(1, .25)
  manual <- sum(weights * vapply(seq_len(2L), function(k)
    normal_independent_probability(lo, hi, means[k, ], sds[k, ]), numeric(1L)))
  got <- beta_tree_mixture_probability(means, covs, weights, lo, hi)
  expect_true(abs(got - manual) < 1e-8)
  expect_true(all(beta_tree_mixture_components(means, covs, weights, lo, hi) >= 0))
})

