# SPDX-License-Identifier: AGPL-3.0-only
register_test("intervals: non-root Beta quantiles and alpha match direct qbeta", function() {
  X <- make_ragged_1d()
  alpha <- .07
  fit <- beta_tree_gof_fit(X, function(lower, upper) 1, alpha = alpha)
  nt <- fit$node_table
  nonroot <- nt$depth > 0L
  expected_lo <- qbeta(nt$alpha_node[nonroot] / 2,
                       nt$n_observations[nonroot] + 1,
                       nrow(X) - nt$n_observations[nonroot])
  expected_hi <- qbeta(1 - nt$alpha_node[nonroot] / 2,
                       nt$n_observations[nonroot] + 1,
                       nrow(X) - nt$n_observations[nonroot])
  expect_equal(nt$ci_lower[nonroot], expected_lo)
  expect_equal(nt$ci_upper[nonroot], expected_hi)
  expect_true(all(nt$ci_lower[nonroot] <= nt$ci_upper[nonroot]))
  expect_true(all(nt$ci_lower[nonroot] >= 0 & nt$ci_upper[nonroot] <= 1))
})

register_test("intervals: legacy and reusable non-root intervals agree", function() {
  X <- make_uniform_2d(100L, 303L)
  a <- BuildHist(X, alpha = .05)
  b <- .legacy_beta_tree$BuildHist(X, alpha = .05)
  d <- ncol(X)
  depth_col <- 2L * d + 5L
  expect_equal(a[a[, depth_col] > 0, , drop = FALSE],
               b[b[, depth_col] > 0, , drop = FALSE], tolerance = 0)
})

register_test("intervals: root alpha zero and public root CI is exactly [1,1]", function() {
  X <- make_ragged_1d()
  fit <- beta_tree_gof_fit(X, function(lower, upper) 1, alpha = .05)
  root <- fit$node_table[fit$node_table$depth == 0L, ]
  expect_true(nrow(root) == 1L && root$alpha_node == 0)
  expect_true(root$ci_lower == 1 && root$ci_upper == 1)
  expect_true(root$null_probability == 1 && root$compatible)
})

register_test("multiplicity: weighted allocation matches independent depth formula", function() {
  X <- make_ragged_1d()
  alpha <- .08
  B <- BuildHist(X, alpha = alpha)
  depth_col <- 7L
  alpha_col <- 8L
  counts <- table(factor(B[, depth_col], levels = 0:max(B[, depth_col])))
  D <- max(B[, depth_col])
  wsum <- sum(1 / (2:(D + 1L)))
  expected <- numeric(nrow(B))
  for (i in seq_len(nrow(B))) {
    h <- B[i, depth_col]
    if (h > 0) expected[i] <- alpha / ((D - h + 2) * counts[as.character(h)] * wsum)
  }
  expect_equal(B[, alpha_col], expected)
  expect_true(B[1L, alpha_col] == 0)
  expect_true(abs(sum(B[, alpha_col]) - alpha) < 1e-12)
})

register_test("multiplicity: same-depth nodes get equal weighted allocations", function() {
  B <- BuildHist(make_uniform_2d(100L, 404L), alpha = .05)
  for (h in unique(B[, 9L])) {
    vals <- B[B[, 9L] == h, 10L]
    expect_true(length(unique(vals)) == 1L)
  }
})

register_test("multiplicity: ordinary Bonferroni allocation", function() {
  X <- make_ragged_1d()
  B <- BuildHist(X, alpha = .06, method = "bonferroni")
  tested_depths <- sort(unique(B[, 7L][B[, 7L] > 0]))
  nlevels <- length(tested_depths)
  for (h in tested_depths) {
    at_h <- B[, 7L] == h
    expect_true(all(abs(B[at_h, 8L] - .06 / (nlevels * sum(at_h))) < 1e-14))
  }
  expect_true(B[1L, 8L] == 0 && abs(sum(B[, 8L]) - .06) < 1e-12)
})

register_test("multiplicity: root-only allocation is zero", function() {
  expect_equal(ConfLevel(1L, .05, "weighted_bonferroni"), 0)
})

register_test("multiplicity: leaf-only weighted allocation totals alpha", function() {
  path <- "simulations/tree_sensitivity/tree_sensitivity_adapter.R"
  expressions <- parse(path)
  needed <- c("validate_tree_variant", "allocate_sensitivity_alpha")
  env <- new.env(parent = globalenv())
  for (expr in expressions) if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      deparse(expr[[2L]]) %in% needed) eval(expr, envir = env)
  nodes <- data.frame(depth = c(0L, 1L, 1L, 2L, 2L, 2L),
                      is_leaf = c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE))
  ans <- env$allocate_sensitivity_alpha(nodes, .12, "leaves_only")
  expect_true(ans$local_alpha[1L] == 0)
  expect_true(abs(ans$allocated_alpha - .12) < 1e-14)
  expect_true(abs(ans$local_alpha[2L] - .048) < 1e-14)
  expect_true(all(abs(ans$local_alpha[4:6] - .024) < 1e-14))
})

register_test("GOF: interval endpoints are compatible and score denominator includes root", function() {
  X <- make_ragged_1d()
  B <- BuildHist(X, alpha = .05)
  i <- 0L
  cb <- function(lower, upper) {
    i <<- i + 1L
    if (i == 1L) 1 else B[i, 4L]
  }
  fit <- beta_tree_gof_fit(X, cb, alpha = .05)
  expect_true(all(fit$node_table$compatible))
  expect_true(nrow(fit$node_table) == nrow(B))
  expect_true(fit$score == 1 && !fit$reject)
})

register_test("GOF: one incompatible non-root node causes rejection", function() {
  X <- matrix(seq_len(16L), ncol = 1L)
  fit <- beta_tree_gof_fit(X, function(lower, upper) if (is.infinite(lower[1L])) 1 else 0,
                           alpha = .05)
  expect_true(fit$reject)
  expect_true(fit$score < 1)
  expect_equal(fit$score, mean(fit$node_table$compatible))
  expect_true(fit$score == 1 / nrow(fit$node_table))
  expect_true(all(fit$node_table$compatible[fit$node_table$depth == 0L]))
})

register_test("GOF: structured output fields are present", function() {
  fit <- beta_tree_gof_fit(make_uniform_2d(30L), uniform_square_probability)
  required <- c("tree", "node_table", "score", "reject", "alpha", "method",
                "significant_rectangles", "minimal_significant_rectangles")
  expect_true(all(required %in% names(fit)))
  expect_true(all(c("null_probability", "ci_lower", "ci_upper", "alpha_node",
                    "compatible", "depth", "n_observations") %in% names(fit$node_table)))
})

