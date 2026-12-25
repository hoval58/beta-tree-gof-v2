# SPDX-License-Identifier: AGPL-3.0-only
register_test("tree: 1D even median split excludes the median observation", function() {
  tr <- BuildKDTree(matrix(seq_len(16L), ncol = 1L))$kdtree
  expect_true(tr$depth == 0 && tr$ndat == 16L)
  expect_true(tr$leftchild$ndat == 7L && tr$rightchild$ndat == 8L)
  expect_true(tr$leftchild$up[1L] == 8 && tr$rightchild$low[1L] == 8)
  expect_true(tr$leftchild$leaf && tr$rightchild$leaf)
})

register_test("tree: odd split sizes and median boundary", function() {
  tr <- BuildKDTree(matrix(seq_len(17L), ncol = 1L))$kdtree
  expect_true(tr$leftchild$ndat == 8L && tr$rightchild$ndat == 8L)
  expect_true(tr$leftchild$up[1L] == 9 && tr$rightchild$low[1L] == 9)
  expect_true(tr$leftchild$ndat + tr$rightchild$ndat == tr$ndat - 1L)
})

register_test("tree: coordinate cycling through dimensions 1, 2, and 3", function() {
  X <- cbind(seq_len(100L), rev(seq_len(100L)), seq_len(100L) %% 17L)
  tr <- BuildKDTree(X)$kdtree
  expect_true(!is.na(tr$leftchild$up[1L]) && !is.na(tr$rightchild$low[1L]))
  depth1 <- tr$leftchild
  expect_true(!is.na(depth1$leftchild$up[2L]) && !is.na(depth1$rightchild$low[2L]))
  depth2 <- depth1$leftchild
  expect_true(!is.na(depth2$leftchild$up[3L]) && !is.na(depth2$rightchild$low[3L]))
})

register_test("tree: split rectangles stay inside parent", function() {
  X <- cbind(seq_len(100L), cos(seq_len(100L)), sin(seq_len(100L)))
  tr <- BuildKDTree(X)$kdtree
  check <- function(parent, child) {
    for (j in seq_along(parent$low)) {
      plo <- if (is.na(parent$low[j])) -Inf else parent$low[j]
      phi <- if (is.na(parent$up[j])) Inf else parent$up[j]
      clo <- if (is.na(child$low[j])) -Inf else child$low[j]
      chi <- if (is.na(child$up[j])) Inf else child$up[j]
      expect_true(clo >= plo && chi <= phi)
    }
    if (!child$leaf) { check(child, child$leftchild); check(child, child$rightchild) }
  }
  check(tr, tr$leftchild); check(tr, tr$rightchild)
})

register_test("tree: strict 4*log(n) stopping and unequal-depth preorder", function() {
  tr <- BuildKDTree(make_ragged_1d())$kdtree
  flat <- node_counts_from_tree(tr)
  threshold <- 4 * log(28)
  expect_equal(flat$depth, c(0, 1, 1, 2, 2))
  expect_equal(flat$n, c(28, 13, 14, 6, 7))
  expect_true(all(flat$n[flat$leaf] < threshold))
  expect_true(all(flat$n[!flat$leaf] >= threshold))
  expect_true(max(flat$depth) == 2L)
})

register_test("tree: recursive node order is root, left subtree, right subtree", function() {
  tr <- BuildKDTree(make_ragged_1d())$kdtree
  B <- BuildHist(make_ragged_1d())
  expect_equal(B[, 7L], c(0, 1, 1, 2, 2))
  expect_equal(B[, 6L], c(28, 13, 14, 6, 7))
  expect_true(identical(tr$leftchild$ndat, 13L) || tr$leftchild$ndat == 13L)
})

register_test("tree: root-only tree in one dimension", function() {
  X <- matrix(c(-1, 1), ncol = 1L)
  fit <- beta_tree_gof_fit(X, function(lower, upper) 1, alpha = 0.05)
  expect_true(nrow(fit$node_table) == 1L)
  expect_true(fit$tree$depth == 0 && fit$tree$ndat == 2L && fit$tree$leaf)
  expect_true(fit$score == 1 && !fit$reject)
})

register_test("tree: root node represents the whole sample space", function() {
  X <- cbind(seq_len(32L), rev(seq_len(32L)))
  tr <- BuildKDTree(X)$kdtree
  expect_true(tr$depth == 0L && tr$ndat == nrow(X))
  expect_true(all(is.na(tr$low)) && all(is.na(tr$up)))
  fit <- beta_tree_gof_fit(X, uniform_square_probability)
  root <- fit$node_table[fit$node_table$depth == 0L, ]
  # NA is the preserved node-table sentinel; callback-boundary conversion to
  # +/-Inf is exercised by the probability callback test.
  expect_true(all(is.na(root$lower1) & is.na(root$lower2) &
                  is.na(root$upper1) & is.na(root$upper2)))
})

register_test("tree: ties are deterministic but retain shared-boundary convention", function() {
  X <- matrix(rep(0, 16L), ncol = 1L)
  tr <- BuildKDTree(X)$kdtree
  expect_true(tr$leftchild$ndat == 7L && tr$rightchild$ndat == 8L)
  expect_true(tr$leftchild$up[1L] == 0 && tr$rightchild$low[1L] == 0)
  # With ties, geometric child sets overlap at the boundary; no new convention is asserted.
})

