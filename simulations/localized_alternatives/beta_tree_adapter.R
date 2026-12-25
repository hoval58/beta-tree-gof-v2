# SPDX-License-Identifier: AGPL-3.0-only
# A thin diagnostic wrapper around the repository's unchanged Beta-tree method.

uniform_unit_square_probability <- function(lower, upper, params = NULL) {
  lower <- pmax(lower, 0)
  upper <- pmin(upper, 1)
  prod(pmax(upper - lower, 0))
}

# This is the paper's existing definition: among significant rectangles, remove
# rectangle i when it strictly contains another significant rectangle j.
extract_minimal_significant_rectangles <- function(failing_rectangles) {
  failing_rectangles <- as.matrix(unique(failing_rectangles))
  if (!nrow(failing_rectangles)) return(failing_rectangles)
  d <- ncol(failing_rectangles) / 2L
  lows <- failing_rectangles[, seq_len(d), drop = FALSE]
  ups <- failing_rectangles[, d + seq_len(d), drop = FALSE]
  keep <- rep(TRUE, nrow(failing_rectangles))
  for (i in seq_len(nrow(failing_rectangles))) {
    for (j in seq_len(nrow(failing_rectangles))) {
      if (i == j) next
      nonstrict <- all(lows[i, ] <= lows[j, ]) && all(ups[i, ] >= ups[j, ])
      strict <- nonstrict &&
        (any(lows[i, ] < lows[j, ]) || any(ups[i, ] > ups[j, ]))
      if (strict) {
        keep[[i]] <- FALSE
        break
      }
    }
  }
  failing_rectangles[keep, , drop = FALSE]
}

run_beta_tree_localized <- function(X, alpha = 0.05) {
  started <- proc.time()[["elapsed"]]
  B <- BuildHist(X, alpha = alpha, method = "weighted_bonferroni")
  d <- ncol(X)
  probabilities <- apply(B, 1L, function(row) {
    lower <- as.numeric(row[seq_len(d)])
    upper <- as.numeric(row[d + seq_len(d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    uniform_unit_square_probability(lower, upper)
  })
  lower_bounds <- B[, 2L * d + 2L]
  upper_bounds <- B[, 2L * d + 3L]
  accepted <- lower_bounds <= probabilities & probabilities <= upper_bounds
  fail_idx <- which(!accepted)

  if (!length(fail_idx)) {
    minimal <- matrix(numeric(), nrow = 0L, ncol = 2L * d)
  } else {
    lows <- as.matrix(B[fail_idx, seq_len(d), drop = FALSE])
    ups <- as.matrix(B[fail_idx, d + seq_len(d), drop = FALSE])
    lows[is.na(lows)] <- -Inf
    ups[is.na(ups)] <- Inf
    minimal <- extract_minimal_significant_rectangles(cbind(lows, ups))
  }

  if (d == 2L) {
    colnames(minimal) <- c("xmin", "ymin", "xmax", "ymax")
    minimal_on_support <- clip_rectangles(minimal)
  } else {
    minimal_on_support <- minimal
  }
  elapsed <- proc.time()[["elapsed"]] - started

  list(
    reject = any(!accepted),
    beta_tree_score = mean(accepted),
    number_of_tree_nodes = nrow(B),
    number_of_significant_regions = sum(!accepted),
    minimal_significant_rectangles = minimal_on_support,
    number_of_minimal_significant_regions = nrow(minimal_on_support),
    runtime_seconds = unname(elapsed),
    node_table = B,
    accepted = accepted,
    null_probabilities = probabilities
  )
}
