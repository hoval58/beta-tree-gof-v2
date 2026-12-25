# SPDX-License-Identifier: AGPL-3.0-only
# Common method interface for global GOF simulations.
# A method receives X and alpha and returns at least reject, score, and runtime.

null_standard_normal_2d <- function(lower, upper, params = NULL) {
  prod(pnorm(upper) - pnorm(lower))
}

run_beta_tree <- function(X, alpha) {
  start <- proc.time()[["elapsed"]]
  B <- BuildHist(X, alpha = alpha, method = "weighted_bonferroni")
  d <- ncol(X)

  probabilities <- apply(B, 1L, function(row) {
    lower <- as.numeric(row[seq_len(d)])
    upper <- as.numeric(row[d + seq_len(d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    null_standard_normal_2d(lower, upper)
  })

  lower_bounds <- B[, 2L * d + 2L]
  upper_bounds <- B[, 2L * d + 3L]
  accepted <- lower_bounds <= probabilities & probabilities <= upper_bounds
  elapsed <- proc.time()[["elapsed"]] - start

  list(
    reject = any(!accepted),
    score = mean(accepted),
    number_of_nodes = nrow(B),
    number_of_significant_regions = sum(!accepted),
    runtime_seconds = unname(elapsed)
  )
}

method_registry <- list(
  BetaTree = run_beta_tree
)
