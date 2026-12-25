# SPDX-License-Identifier: AGPL-3.0-only
register_test("mixture: deterministic score selector uses first score-one candidate", function() {
  scores <- data.frame(candidate = c(2L, 3L, 4L), score = c(.8, 1, 1))
  got <- beta_tree_select_candidate(scores, c(2L, 3L, 4L))
  expect_true(got$selected == 3L && got$reason == "first_score_one")
})

register_test("mixture: no score one selects the smallest maximizing candidate", function() {
  scores <- data.frame(candidate = c(2L, 5L, 8L), score = c(.8, .9, .9))
  got <- beta_tree_select_candidate(scores, c(2L, 5L, 8L))
  expect_true(got$selected == 5L && got$reason == "maximum_score_smallest_tie")
})

register_test("mixture: nonconsecutive candidate sets are handled", function() {
  scores <- data.frame(candidate = c(2L, 4L, 7L), score = c(.7, .9, .8))
  got <- beta_tree_select_candidate(scores, c(2L, 4L, 7L))
  expect_true(got$selected == 4L)
})

register_test("mixture: kmeans settings match original call and R defaults", function() {
  f <- formals(stats::kmeans)
  expect_true(identical(f$nstart, 1L) || identical(f$nstart, 1))
  expect_true(identical(f$iter.max, 10L) || identical(f$iter.max, 10))
  expect_true(identical(eval(f$algorithm), c("Hartigan-Wong", "Lloyd", "Forgy", "MacQueen")))
  original <- paste(readLines("mixture_example.R", warn = FALSE), collapse = "\n")
  expect_true(grepl("kmeans\\(X, centers = k,nstart=25\\)", original))
  expect_true(grepl("kmeans\\(X, centers = k, nstart = 25\\)",
                    paste(readLines("simulations/mixture_candidate_sensitivity/mixture_candidate_sensitivity_utils.R"), collapse = "\n")))
  body_text <- paste(deparse(body(stats::kmeans)), collapse = " ")
  expect_true(grepl("sample.int", body_text))
})

register_test("mixture: selected fit and score belong to selected candidate", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(1001L)
  X <- rbind(matrix(rnorm(80L, mean = -1), ncol = 2L),
             matrix(rnorm(80L, mean = 1), ncol = 2L))
  set.seed(902L)
  fit <- beta_tree_mixture_select(X, candidates = 2L, alpha = .1)
  expect_true(fit$selected_components == 2L)
  expect_true(nrow(fit$candidate_scores) == 1L && fit$candidate_scores$candidate == 2L)
  expect_true(length(fit$selected_fit$weights) == 2L)
  expect_true(fit$selected_score == fit$candidate_scores$score[1L])
  expect_true(identical(fit$achieved_score_one, any(fit$candidate_scores$score == 1)))
  expect_true(is.na(fit$recovery))
})

register_test("mixture: 3D RNG-consuming candidate order matches original baseline", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  util <- "simulations/mixture_candidate_sensitivity/mixture_candidate_sensitivity_utils.R"
  expressions <- parse(util)
  needed <- c("fit_candidate", "score_mixture_from_tree", "score_mixture_original",
              "run_original_baseline")
  ref <- new.env(parent = globalenv())
  ref$BuildHist <- .legacy_beta_tree$BuildHist
  for (expr in expressions) if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      deparse(expr[[2L]]) %in% needed) eval(expr, envir = ref)
  set.seed(9901L)
  X <- rbind(matrix(rnorm(90L, mean = -1), ncol = 3L),
             matrix(rnorm(90L, mean = 1), ncol = 3L))
  set.seed(9902L)
  old <- ref$run_original_baseline(X)
  old_rng <- .Random.seed
  set.seed(9902L)
  new <- beta_tree_mixture_select(X, candidates = 2:10, alpha = .1)
  new_rng <- .Random.seed
  expect_equal(new$candidate_scores$candidate, old$scores$candidate)
  expect_equal(new$candidate_scores$score, old$scores$score, tolerance = 0)
  expect_true(new$selected_components == old$selected)
  expect_identical(new_rng, old_rng)
})

register_test("mixture: one-component perfect fit is selected for candidates including k=1", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(2026L)
  X <- matrix(rnorm(160L), ncol = 2L)
  one <- beta_tree_mixture_select(X, candidates = 1L, alpha = .1)
  set.seed(40L)
  all <- beta_tree_mixture_select(X, candidates = 1:3, alpha = .1)
  expect_true(one$selected_score == 1)
  expect_true(all$selected_components == 1L)
  expect_equal(all$evaluated_candidates, 1L)
  expect_equal(all$candidate_scores$candidate, 1L)
  expect_true(all$maximum_score == 1 && all$achieved_score_one)
})

register_test("mixture: candidates including k=1 are evaluated in Algorithm 1 order", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(2026L)
  X <- matrix(rnorm(160L), ncol = 2L)
  set.seed(40L)
  fit <- beta_tree_mixture_select(X, candidates = 1:3, alpha = .1)
  expect_true(fit$candidate_scores$candidate[1L] == 1L)
})

register_test("mixture: candidate 1 fails and candidate 2 passes", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(1001L)
  X <- rbind(matrix(rnorm(80L, mean = -1), ncol = 2L),
             matrix(rnorm(80L, mean = 1), ncol = 2L))
  set.seed(902L)
  fit <- beta_tree_mixture_select(X, candidates = 1:3, alpha = .95)
  expect_equal(fit$evaluated_candidates, c(1L, 2L))
  expect_true(fit$candidate_scores$score[1L] < 1)
  expect_true(fit$candidate_scores$score[2L] == 1)
  expect_true(fit$selected_components == 2L)
})

register_test("mixture: recovery is distinct from score-one status", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(1001L)
  X <- rbind(matrix(rnorm(80L, mean = -1), ncol = 2L),
             matrix(rnorm(80L, mean = 1), ncol = 2L))
  set.seed(902L)
  fit <- beta_tree_mixture_select(X, candidates = 2L, alpha = .1, true_components = 3L)
  expect_true(is.logical(fit$recovery) && length(fit$recovery) == 1L)
  expect_true(fit$recovery == (fit$selected_components == 3L))
  expect_true(is.logical(fit$achieved_score_one) && length(fit$achieved_score_one) == 1L)
})

register_test("mixture: empty and nonpositive candidate sets are rejected", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  X <- matrix(seq_len(40L), ncol = 2L)
  expect_error(beta_tree_mixture_select(X, integer(0)), "candidate")
  expect_error(beta_tree_mixture_select(X, 0L), "candidate")
})

register_test("mixture: NA candidate is rejected with a useful message", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  X <- matrix(seq_len(40L), ncol = 2L)
  expect_error(beta_tree_mixture_select(X, NA_integer_), "candidate")
})

register_test("mixture: fractional candidate is rejected rather than truncated", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  X <- matrix(seq_len(40L), ncol = 2L)
  expect_error(beta_tree_mixture_select(X, 2.5), "candidate")
})

register_test("mixture: non-numeric, non-finite, and out-of-range candidates are rejected", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  X <- matrix(seq_len(40L), ncol = 2L)
  expect_error(beta_tree_mixture_select(X, "2"), "numeric")
  expect_error(beta_tree_mixture_select(X, NaN), "finite")
  expect_error(beta_tree_mixture_select(X, Inf), "finite")
  expect_error(beta_tree_mixture_select(X, -1), "positive")
  expect_error(beta_tree_mixture_select(X, 21), "observations")
})

register_test("mixture: duplicated candidate inputs are sorted and evaluated once", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(1001L)
  X <- rbind(matrix(rnorm(80L, mean = -1), ncol = 2L),
             matrix(rnorm(80L, mean = 1), ncol = 2L))
  set.seed(902L)
  fit <- beta_tree_mixture_select(X, candidates = c(3, 2, 2), alpha = .1)
  expect_true(identical(fit$evaluated_candidates, c(2L)))
  expect_true(nrow(fit$candidate_scores) == 1L)
})

register_test("mixture: candidates beyond distinct rows are rejected", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  X <- rbind(matrix(rep(c(0, 0), 8L), ncol = 2L),
             matrix(rep(c(1, 1), 8L), ncol = 2L))
  expect_error(beta_tree_mixture_select(X, 3L), "distinct observations")
})

register_test("mixture: covariance validation identifies invalid entries and dimensions", function() {
  means <- matrix(c(0, 0), nrow = 1L)
  weights <- 1
  expect_error(beta_tree_validate_mixture_parameters(means,
    list(matrix(NA_real_, 2L, 2L)), weights), "component 1.*non-finite")
  expect_error(beta_tree_validate_mixture_parameters(means,
    list(diag(3L)), weights), "component 1.*2 by 2")
  expect_error(beta_tree_validate_mixture_parameters(means,
    list(matrix(c(1, 0, .2, 1), 2L)), weights), "component 1.*symmetric")
  expect_error(beta_tree_validate_mixture_parameters(means,
    list(matrix(c(1, 2, 2, 1), 2L)), weights), "component 1.*positive semidefinite")
})

register_test("mixture: rank-deficient PSD covariance with positive diagonal remains supported", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  Sigma <- matrix(c(1, 1, 1, 1), nrow = 2L)
  got <- beta_tree_mixture_probability(matrix(c(0, 0), nrow = 1L), list(Sigma), 1,
                                       c(-1, -1), c(1, 1))
  expect_true(abs(got - (pnorm(1) - pnorm(-1))) < 1e-8)
})

register_test("mixture: singleton fitted component reports candidate and component", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  set.seed(1007L)
  X <- cbind(seq_len(12L), c(0, 2, 1, 4, 3, 5, 7, 6, 9, 8, 10, 11))
  expect_error(beta_tree_mixture_select(X, 11L, alpha = .1),
               "Candidate 11, component")
})

