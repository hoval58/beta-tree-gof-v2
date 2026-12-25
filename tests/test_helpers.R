# SPDX-License-Identifier: AGPL-3.0-only
register_test <- function(name, fun) {
  if (!is.function(fun) || name %in% names(.test_registry)) stop("Bad or duplicate test: ", name)
  .test_registry[[name]] <<- fun
}

expect_true <- function(x, message = "Expected condition to be TRUE.") {
  if (length(x) != 1L || is.na(x) || !isTRUE(x)) stop(message, call. = FALSE)
  invisible(TRUE)
}

expect_equal <- function(x, y, tolerance = 1e-10, message = NULL) {
  result <- all.equal(x, y, tolerance = tolerance, check.attributes = FALSE)
  if (!isTRUE(result)) stop(message %||% paste(result, collapse = "; "), call. = FALSE)
  invisible(TRUE)
}

expect_identical <- function(x, y, message = "Objects are not identical.") {
  if (!identical(x, y)) stop(message, call. = FALSE)
  invisible(TRUE)
}

`%||%` <- function(x, y) if (is.null(x)) y else x

expect_error <- function(expr, pattern = NULL) {
  caught <- tryCatch({ force(expr); NULL }, error = identity)
  if (is.null(caught)) stop("Expected an error, but expression succeeded.", call. = FALSE)
  if (!is.null(pattern) && !grepl(pattern, conditionMessage(caught), ignore.case = TRUE)) {
    stop("Error did not match /", pattern, "/: ", conditionMessage(caught), call. = FALSE)
  }
  invisible(conditionMessage(caught))
}

skip_test <- function(reason) {
  condition <- structure(list(message = reason, call = NULL),
                         class = c("beta_tree_test_skip", "condition"))
  stop(condition)
}

uniform_square_probability <- function(lower, upper) {
  prod(pmax(0, pmin(upper, 1) - pmax(lower, 0)))
}

normal_independent_probability <- function(lower, upper, mean, sd) {
  prod(pnorm((upper - mean) / sd) - pnorm((lower - mean) / sd))
}

make_ragged_1d <- function() matrix(seq_len(28L), ncol = 1L)

make_uniform_2d <- function(n = 64L, seed = 1201L) {
  set.seed(seed)
  matrix(runif(2L * n), ncol = 2L)
}

node_counts_from_tree <- function(node) {
  out <- data.frame(depth = node$depth, n = node$ndat, leaf = node$leaf)
  if (!node$leaf) out <- rbind(out, node_counts_from_tree(node$leftchild),
                               node_counts_from_tree(node$rightchild))
  out
}

