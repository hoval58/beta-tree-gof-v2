# SPDX-License-Identifier: AGPL-3.0-only
register_test("Monte Carlo: alpha is split equally and each weighted family sums", function() {
  X <- make_uniform_2d(64L, 601L)
  set.seed(777L)
  S <- matrix(runif(400L), ncol = 2L)
  fit <- beta_tree_gof_mc_fit(X, function(n) S, m = nrow(S), alpha = .10)
  mc <- fit$monte_carlo
  expect_true(mc$beta_tree_family_alpha == .05 && mc$cp_family_alpha == .05)
  expect_true(abs(sum(mc$beta_tree_node_alpha) - .05) < 1e-12)
  expect_true(abs(sum(mc$cp_node_alpha) - .05) < 1e-12)
  expect_equal(mc$beta_tree_node_alpha, mc$cp_node_alpha)
})

register_test("Monte Carlo: counts and estimates match fixed sample", function() {
  X <- matrix(seq(-2, 2, length.out = 32L), ncol = 1L)
  S <- matrix(seq(-3, 3, length.out = 100L), ncol = 1L)
  fit <- beta_tree_gof_mc_fit(X, function(n) S, m = 100L, alpha = .05)
  B <- BuildHist(X, alpha = .025)
  expected <- numeric(nrow(B))
  tree <- attr(B, "kdtree")
  count <- function(node, ids) {
    value <- length(ids)
    if (!node$leaf) {
      p <- (node$depth %% ncol(S)) + 1L
      cut <- node$leftchild$up[p]
      z <- S[ids, p]
      value <- c(value, count(node$leftchild, ids[z <= cut]),
                 count(node$rightchild, ids[z >= cut]))
    }
    value
  }
  expected <- count(tree, seq_len(nrow(S)))
  expect_equal(fit$monte_carlo$successes, expected)
  expect_equal(fit$monte_carlo$probability_estimate, expected / nrow(S))
})

register_test("Monte Carlo: CP edge and interior cases agree with binom.test", function() {
  for (successes in c(0L, 4L, 10L)) {
    got <- beta_tree_cp_interval(successes, 10L, .04)
    reference <- binom.test(successes, 10L, conf.level = .96)$conf.int
    expect_equal(unname(got), unname(reference), tolerance = 1e-12)
    expect_true(all(is.finite(got)) && all(got >= 0 & got <= 1))
  }
  expect_true(beta_tree_cp_interval(0L, 10L, .04)[1L] == 0)
  expect_true(beta_tree_cp_interval(10L, 10L, .04)[2L] == 1)
})

register_test("Monte Carlo: root CP and Beta intervals are explicitly [1,1]", function() {
  X <- matrix(seq_len(20L), ncol = 1L)
  S <- matrix(seq_len(100L), ncol = 1L)
  fit <- beta_tree_gof_mc_fit(X, function(n) S, 100L, alpha = .10)
  root <- fit$node_table$depth == 0L
  expect_true(all(fit$node_table$ci_lower[root] == 1 & fit$node_table$ci_upper[root] == 1))
  expect_true(all(fit$monte_carlo$cp_lower[root] == 1 & fit$monte_carlo$cp_upper[root] == 1))
  expect_true(all(fit$node_table$alpha_node[root] == 0))
})

register_test("Monte Carlo: legacy corrected implementation agrees off root", function() {
  path <- "simulation_mc_sensitivity_corrected_alpha/scripts/corrected_alpha_utils.R"
  expressions <- parse(path)
  needed <- c("rectangle_levels", "count_tree_nodes", "evaluate_mc_gof")
  ref <- new.env(parent = globalenv())
  ref$BuildHist <- .legacy_beta_tree$BuildHist
  for (expr in expressions) if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      deparse(expr[[2L]]) %in% needed) eval(expr, envir = ref)
  X <- make_uniform_2d(80L, 602L)
  set.seed(603L); S <- matrix(runif(500L), ncol = 2L)
  old_hist <- ref$BuildHist(X, alpha = .05, method = "weighted_bonferroni")
  old <- ref$evaluate_mc_gof(old_hist, S, nrow(S))
  new <- beta_tree_gof_mc_fit(X, function(n) S, nrow(S), alpha = .10)
  root <- old_hist[, 2L * ncol(X) + 5L] == 0L
  expect_equal(old$successes, new$monte_carlo$successes)
  expect_equal(old$mc_lower[!root], new$monte_carlo$cp_lower[!root])
  expect_equal(old$mc_upper[!root], new$monte_carlo$cp_upper[!root])
  expect_true(identical(old$intersects, new$monte_carlo$overlap))
  expect_true(old$rejected == new$reject)
})

register_test("Monte Carlo: seed makes sampler stream distinct from observed stream", function() {
  X <- matrix(seq_len(40L), ncol = 1L)
  observed_seed <- 71L
  mc_seed <- 902L
  set.seed(observed_seed); X_random <- matrix(rnorm(40L), ncol = 1L)
  captured <- NULL
  sampler <- function(n) { captured <<- matrix(rnorm(n), ncol = 1L); captured }
  fit <- beta_tree_gof_mc_fit(X_random, sampler,
                              100L, alpha = .05, seed = mc_seed)
  set.seed(mc_seed); expected_again <- matrix(rnorm(100L), ncol = 1L)
  expect_equal(captured, expected_again, tolerance = 0)
  expect_true(nrow(fit$node_table) > 1L)
  # This checks reproducible reseeding only; statistical independence is a design assumption.
})

register_test("Monte Carlo: interval endpoint contact is compatible", function() {
  # Confirm the production expression uses strict separation tests. The public
  # API does not expose an injected-interval seam for a direct endpoint fixture.
  expression <- paste(deparse(body(beta_tree_gof_mc_fit)), collapse = " ")
  expect_true(grepl("data_upper < cp", expression) &&
              grepl("cp.*< data_lower", expression))
  overlap <- function(a_lo, a_hi, b_lo, b_hi) !(a_hi < b_lo || b_hi < a_lo)
  expect_true(overlap(.2, .4, .4, .7))
  expect_true(!overlap(.2, .39, .4, .7))
})

