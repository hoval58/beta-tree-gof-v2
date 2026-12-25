# SPDX-License-Identifier: AGPL-3.0-only
# Reusable Beta-tree GOF implementation.
# Derived in part from BetaTree code by Qian Zhao; see NOTICE and LICENSE.
# Algorithms are extracted from beta_tree_functions.R. The manuscript's
# explicit root convention is handled in beta_tree_gof_fit(): [1, 1].

BuildKDTree <- function(X, bounded = FALSE, ...) {
  n <- nrow(X)
  d <- ncol(X)
  if (bounded) {
    params <- list(...)
    if (is.null(params$option)) stop("Please define bounding box (option = 'ndat' or 'qt')")
    if (is.null(params$q)) stop("Please input number/quantile of points excluded in the bounding box")
    option <- params$option
    q <- params$q
    Xinside <- X
    nn <- n
    bounds <- matrix(NA_real_, nrow = d, ncol = 2L)
    for (i in seq_len(d)) {
      Xsorted <- Xinside[order(Xinside[, i]), , drop = FALSE]
      bounds[i, 1L] <- switch(option,
        ndat = Xsorted[q[i], i], qt = Xsorted[ceiling(nn * q[i]), i])
      bounds[i, 2L] <- switch(option,
        ndat = Xsorted[nn - q[i] + 1L, i],
        qt = Xsorted[nn - ceiling(nn * q[i]) + 1L, i])
      Xinside <- switch(option,
        ndat = Xsorted[(q[i] + 1L):(nn - q[i]), , drop = FALSE],
        qt = Xsorted[(ceiling(nn * q[i]) + 1L):(nn - ceiling(nn * q[i])), , drop = FALSE])
      nn <- nrow(Xinside)
    }
    rootnode <- list(leftchild = NULL, rightchild = NULL,
      ndat = nrow(Xinside), depth = 0, low = bounds[, 1L], up = bounds[, 2L],
      lower = NA, upper = NA, leaf = FALSE, bounded = TRUE)
  } else {
    rootnode <- list(leftchild = NULL, rightchild = NULL, ndat = n, depth = 0,
      low = rep(NA, d), up = rep(NA, d), lower = NULL,
      upper = NULL, leaf = FALSE, bounded = FALSE)
    Xinside <- X
  }
  nd <- integer(0)
  add_node <- function(x, node, n, d) {
    depth <- node$depth
    if (length(nd) < depth + 1L) nd <<- c(nd, rep(0L, depth + 1L - length(nd)))
    nd[depth + 1L] <<- nd[depth + 1L] + 1L
    if (node$ndat < 4 * log(n)) {
      node$leaf <- TRUE
      return(node)
    }
    p <- (depth %% d) + 1L
    x_sorted <- x[order(x[, p]), , drop = FALSE]
    m <- node$ndat
    left_n <- ceiling(m / 2) - 1L
    right_n <- m - ceiling(m / 2)
    xleft <- x_sorted[seq_len(left_n), , drop = FALSE]
    xright <- x_sorted[(ceiling(m / 2) + 1L):m, , drop = FALSE]
    leftnode <- node
    leftnode$depth <- depth + 1L
    leftnode$ndat <- left_n
    rightnode <- node
    rightnode$depth <- depth + 1L
    rightnode$ndat <- right_n
    split_value <- x_sorted[ceiling(m / 2), p]
    leftnode$up[p] <- split_value
    rightnode$low[p] <- split_value
    node$leftchild <- add_node(xleft, leftnode, n, d)
    node$rightchild <- add_node(xright, rightnode, n, d)
    node
  }
  kdtree <- add_node(Xinside, rootnode, n, d)
  list(kdtree = kdtree, nd = nd)
}

ConfLevel <- function(nd, alpha, method = "weighted_bonferroni") {
  if (length(nd) == 1L) return(0)
  DmaxP1 <- length(nd)
  DminP1 <- max(min(which(nd > 0L)), 2L)
  ahat <- numeric(DmaxP1)
  for (l in seq.int(DminP1, DmaxP1)) {
    ahat[l] <- switch(method,
      bonferroni = alpha / ((DmaxP1 - DminP1 + 1L) * nd[l]),
      weighted_bonferroni = {
        wsum <- sum(1 / (2:(DmaxP1 - DminP1 + 2L)))
        alpha / ((DmaxP1 - l + 2L) * nd[l] * wsum)
      }, stop("Unknown multiplicity correction: ", method))
  }
  ahat
}

SelectNodes <- function(node, B, ahat, n) {
  depth <- node$depth
  alpha_hat <- ahat[depth + 1L]
  lower_mass <- qbeta(alpha_hat / 2, node$ndat + 1, n - node$ndat)
  upper_mass <- qbeta(1 - alpha_hat / 2, node$ndat + 1, n - node$ndat)
  B <- rbind(B, c(node$low, node$up, (node$ndat + 1) / n,
                  lower_mass, upper_mass, node$ndat, depth, alpha_hat))
  if (!node$leaf) {
    B <- SelectNodes(node$leftchild, B, ahat, n)
    B <- SelectNodes(node$rightchild, B, ahat, n)
  }
  B
}

SetBounds <- function(node, ahat, n) {
  lower <- qbeta(ahat[node$depth + 1L] / 2, node$ndat + 1, n - node$ndat)
  upper <- qbeta(1 - ahat[node$depth + 1L] / 2, node$ndat + 1, n - node$ndat)
  if (node$leaf) {
    if (node$bounded) { node$lower <- lower; node$upper <- upper }
  } else {
    node$leftchild <- SetBounds(node$leftchild, ahat, n)
    node$rightchild <- SetBounds(node$rightchild, ahat, n)
    if (node$bounded) {
      node$lower <- max(lower, node$leftchild$lower, node$rightchild$lower)
      node$upper <- min(upper, node$leftchild$upper, node$rightchild$upper)
    }
  }
  node
}

BuildHist <- function(X, alpha = 0.05, method = "weighted_bonferroni") {
  n <- nrow(X)
  kdt <- BuildKDTree(X)
  ahat <- ConfLevel(kdt$nd, alpha, method)
  kdt$kdtree <- SetBounds(kdt$kdtree, ahat, n)
  B <- matrix(nrow = 0L, ncol = 2L * ncol(X) + 6L)
  B <- SelectNodes(kdt$kdtree, B, ahat, n)
  attr(B, "kdtree") <- kdt$kdtree
  attr(B, "xrange") <- apply(X, 2L, range, na.rm = TRUE)
  B
}

beta_tree_validate_data <- function(X) {
  if (!(is.matrix(X) || is.data.frame(X)) || !is.numeric(as.matrix(X)))
    stop("X must be a numeric matrix or data frame.")
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  if (nrow(X) < 2L || ncol(X) < 1L || any(!is.finite(X)))
    stop("X must have at least two rows, one column, and only finite values.")
  X
}

beta_tree_probability <- function(null_probability, lower, upper) {
  p <- null_probability(lower = lower, upper = upper)
  if (length(p) != 1L || !is.numeric(p) || !is.finite(p) || p < 0 || p > 1)
    stop("null_probability must return one finite numeric value in [0, 1].")
  as.numeric(p)
}

beta_tree_null_norm <- function(lower, upper, params) {
  if (!requireNamespace("mvtnorm", quietly = TRUE))
    stop("Package 'mvtnorm' is required for multivariate Normal probabilities.")
  mean <- params[[1L]]
  covariance <- params[[2L]]
  as.numeric(mvtnorm::pmvnorm(lower = lower, upper = upper,
                              mean = mean, sigma = covariance))
}

beta_tree_validate_mixture_parameters <- function(means, covariances, weights,
                                                  context = "Gaussian mixture") {
  if (!is.matrix(means) || !is.numeric(means) || any(!is.finite(means)))
    stop(context, ": component means must be a finite numeric matrix.", call. = FALSE)
  K <- nrow(means)
  d <- ncol(means)
  if (K < 1L || d < 1L || length(covariances) != K || length(weights) != K)
    stop(context, ": means, covariance matrices, and weights have inconsistent dimensions.", call. = FALSE)
  if (!is.numeric(weights) || any(!is.finite(weights)) || any(weights < 0) ||
      abs(sum(weights) - 1) > 1e-10)
    stop(context, ": mixture weights must be finite, nonnegative, and sum to one.", call. = FALSE)
  for (j in seq_len(K)) {
    Sigma <- covariances[[j]]
    prefix <- paste0(context, ", component ", j, ": ")
    if (!is.matrix(Sigma) || !is.numeric(Sigma) ||
        !identical(dim(Sigma), c(d, d)))
      stop(prefix, "covariance must be a numeric ", d, " by ", d, " matrix.", call. = FALSE)
    if (any(!is.finite(Sigma)))
      stop(prefix, "covariance contains missing or non-finite entries.", call. = FALSE)
    scale <- max(1, max(abs(Sigma)))
    if (max(abs(Sigma - t(Sigma))) > sqrt(.Machine$double.eps) * scale)
      stop(prefix, "covariance matrix is not symmetric.", call. = FALSE)
    if (any(diag(Sigma) <= 0))
      stop(prefix, "covariance must have strictly positive marginal variances for mvtnorm.", call. = FALSE)
    eigenvalues <- eigen((Sigma + t(Sigma)) / 2, symmetric = TRUE,
                         only.values = TRUE)$values
    if (min(eigenvalues) < -1e-10 * scale)
      stop(prefix, "covariance matrix is not positive semidefinite.", call. = FALSE)
    # Rank-deficient positive-semidefinite matrices with positive diagonal
    # entries are intentionally allowed; mvtnorm supports these inputs.
  }
  invisible(TRUE)
}

beta_tree_mixture_components <- function(theo_means, theo_covariances,
                                          theo_weights, lower, upper) {
  if (!requireNamespace("mvtnorm", quietly = TRUE))
    stop("Package 'mvtnorm' is required for Gaussian mixture probabilities.")
  if (length(theo_weights) != nrow(theo_means) ||
      length(theo_covariances) != length(theo_weights) ||
      ncol(theo_means) != length(lower) || length(upper) != length(lower))
    stop("Mixture means, covariances, weights, and rectangle dimensions disagree.")
  beta_tree_validate_mixture_parameters(theo_means, theo_covariances, theo_weights)
  vapply(seq_along(theo_weights), function(k) {
    probability <- tryCatch(as.numeric(mvtnorm::pmvnorm(
      lower = lower, upper = upper, mean = theo_means[k, ],
      sigma = theo_covariances[[k]])), error = function(e) {
        stop("Gaussian mixture component ", k,
             " probability calculation failed: ", conditionMessage(e), call. = FALSE)
      })
    theo_weights[k] * probability
  }, numeric(1L))
}

beta_tree_mixture_probability <- function(theo_means, theo_covariances,
                                          theo_weights, lower, upper) {
  sum(beta_tree_mixture_components(theo_means, theo_covariances,
                                   theo_weights, lower, upper))
}

beta_tree_extract_rectangles <- function(node_table, significant = NULL) {
  d <- (ncol(node_table) - 8L) / 2L
  if (!is.null(significant)) node_table <- node_table[significant, , drop = FALSE]
  if (!nrow(node_table)) return(matrix(numeric(), 0L, 2L * d))
  out <- node_table[, c(seq_len(d), d + seq_len(d)), drop = FALSE]
  for (j in seq_len(d)) {
    out[is.na(out[, j]), j] <- -Inf
    out[is.na(out[, d + j]), d + j] <- Inf
  }
  colnames(out) <- c(paste0("lower", seq_len(d)), paste0("upper", seq_len(d)))
  out
}

beta_tree_minimal_rectangles <- function(rectangles) {
  rectangles <- as.matrix(rectangles)
  if (!nrow(rectangles)) return(rectangles)
  # Match the localized-experiment convention: remove identical geometries
  # before strict containment filtering, preserving first-occurrence order.
  rectangles <- unique(rectangles)
  d <- ncol(rectangles) / 2L
  lo <- rectangles[, seq_len(d), drop = FALSE]
  hi <- rectangles[, d + seq_len(d), drop = FALSE]
  keep <- rep(TRUE, nrow(rectangles))
  for (i in seq_len(nrow(rectangles))) for (j in seq_len(nrow(rectangles))) {
    if (i == j) next
    contains <- all(lo[i, ] <= lo[j, ]) && all(hi[i, ] >= hi[j, ])
    strict <- any(lo[i, ] < lo[j, ]) || any(hi[i, ] > hi[j, ])
    if (contains && strict) { keep[i] <- FALSE; break }
  }
  rectangles[keep, , drop = FALSE]
}

beta_tree_clip_rectangles <- function(rectangles,
                                      window = c(xmin = 0, ymin = 0, xmax = 1, ymax = 1)) {
  rectangles <- as.matrix(rectangles)
  if (!ncol(rectangles) && !nrow(rectangles))
    return(matrix(numeric(), nrow = 0L, ncol = 4L,
                  dimnames = list(NULL, c("xmin", "ymin", "xmax", "ymax"))))
  if (ncol(rectangles) != 4L) stop("2D rectangles must have columns lower-x, lower-y, upper-x, upper-y.")
  window <- as.numeric(window[c("xmin", "ymin", "xmax", "ymax")])
  if (length(window) != 4L || any(!is.finite(window)) ||
      window[1L] >= window[3L] || window[2L] >= window[4L])
    stop("window must be a finite, ordered rectangle.")
  colnames(rectangles) <- c("xmin", "ymin", "xmax", "ymax")
  rectangles[, "xmin"] <- pmax(rectangles[, "xmin"], window[1L])
  rectangles[, "ymin"] <- pmax(rectangles[, "ymin"], window[2L])
  rectangles[, "xmax"] <- pmin(rectangles[, "xmax"], window[3L])
  rectangles[, "ymax"] <- pmin(rectangles[, "ymax"], window[4L])
  rectangles[rectangles[, "xmax"] > rectangles[, "xmin"] &
               rectangles[, "ymax"] > rectangles[, "ymin"], , drop = FALSE]
}

beta_tree_interval_union_length <- function(intervals) {
  if (!nrow(intervals)) return(0)
  intervals <- intervals[order(intervals[, 1L], intervals[, 2L]), , drop = FALSE]
  total <- 0
  left <- intervals[1L, 1L]
  right <- intervals[1L, 2L]
  if (nrow(intervals) > 1L) for (i in 2:nrow(intervals)) {
    if (intervals[i, 1L] <= right) right <- max(right, intervals[i, 2L])
    else { total <- total + right - left; left <- intervals[i, 1L]; right <- intervals[i, 2L] }
  }
  total + right - left
}

beta_tree_rectangle_union_area <- function(rectangles) {
  rectangles <- as.matrix(rectangles)
  if (!nrow(rectangles)) return(0)
  if (ncol(rectangles) != 4L || any(!is.finite(rectangles)))
    stop("Area calculation requires finite 2D rectangles in lower/lower/upper/upper order.")
  colnames(rectangles) <- c("xmin", "ymin", "xmax", "ymax")
  rectangles <- rectangles[rectangles[, "xmax"] > rectangles[, "xmin"] &
    rectangles[, "ymax"] > rectangles[, "ymin"], , drop = FALSE]
  if (!nrow(rectangles)) return(0)
  x_breaks <- sort(unique(c(rectangles[, "xmin"], rectangles[, "xmax"])))
  area <- 0
  for (i in seq_len(length(x_breaks) - 1L)) {
    left <- x_breaks[i]; right <- x_breaks[i + 1L]
    middle <- (left + right) / 2
    active <- rectangles[, "xmin"] < middle & rectangles[, "xmax"] > middle
    if (any(active)) area <- area + (right - left) *
      beta_tree_interval_union_length(rectangles[active, c("ymin", "ymax"), drop = FALSE])
  }
  as.numeric(area)
}

beta_tree_localization_metrics <- function(rectangles, target,
                                            window = c(xmin = 0, ymin = 0, xmax = 1, ymax = 1)) {
  if (is.null(names(target)) || !all(c("xmin", "xmax", "ymin", "ymax") %in% names(target)))
    stop("target must have named xmin, xmax, ymin, and ymax entries.")
  target <- as.numeric(target[c("xmin", "xmax", "ymin", "ymax")])
  if (length(target) != 4L || any(!is.finite(target)) ||
      target[1L] >= target[2L] || target[3L] >= target[4L])
    stop("target must have named xmin, xmax, ymin, ymax with positive area.")
  names(target) <- c("xmin", "xmax", "ymin", "ymax")
  window <- as.numeric(window[c("xmin", "ymin", "xmax", "ymax")])
  names(window) <- c("xmin", "ymin", "xmax", "ymax")
  if (target["xmin"] < window[1L] || target["ymin"] < window[2L] ||
      target["xmax"] > window[3L] || target["ymax"] > window[4L])
    stop("target must be contained in the localization window.")
  clipped <- beta_tree_clip_rectangles(rectangles, window)
  area_target <- (target["xmax"] - target["xmin"]) * (target["ymax"] - target["ymin"])
  area_detected <- beta_tree_rectangle_union_area(clipped)
  intersected <- clipped
  if (nrow(intersected)) {
    intersected[, "xmin"] <- pmax(intersected[, "xmin"], target["xmin"])
    intersected[, "ymin"] <- pmax(intersected[, "ymin"], target["ymin"])
    intersected[, "xmax"] <- pmin(intersected[, "xmax"], target["xmax"])
    intersected[, "ymax"] <- pmin(intersected[, "ymax"], target["ymax"])
    intersected <- intersected[intersected[, "xmax"] > intersected[, "xmin"] &
      intersected[, "ymax"] > intersected[, "ymin"], , drop = FALSE]
  }
  area_intersection <- beta_tree_rectangle_union_area(intersected)
  area_union <- area_target + area_detected - area_intersection
  c(area_detected = unname(area_detected),
    intersection_area = unname(area_intersection),
    precision = if (area_detected > 0) unname(area_intersection / area_detected) else NA_real_,
    recall = unname(area_intersection / area_target),
    IoU = unname(area_intersection / area_union))
}

beta_tree_finish_result <- function(B, probabilities, accepted, alpha, method,
                                    mc = NULL) {
  d <- (ncol(B) - 6L) / 2L
  tree <- attr(B, "kdtree")
  root <- which(B[, 2L * d + 5L] == 0L)
  if (length(root) != 1L) stop("Expected exactly one root node.")
  # Explicit manuscript convention. This changes only the root diagnostic CI;
  # the root null content is one and its compatibility decision remains TRUE.
  B[root, 2L * d + 2L] <- 1
  B[root, 2L * d + 3L] <- 1
  B <- as.data.frame(B, check.names = FALSE)
  B <- cbind(B, null_probability = probabilities,
             compatible = as.logical(accepted))
  significant <- !accepted
  all_rectangles <- beta_tree_extract_rectangles(B, significant)
  minimal <- beta_tree_minimal_rectangles(all_rectangles)
  colnames(B) <- c(paste0("lower", seq_len(d)), paste0("upper", seq_len(d)),
    "empirical_mass", "ci_lower", "ci_upper", "n_observations", "depth",
    "alpha_node", "null_probability", "compatible")
  result <- list(node_table = B, tree = tree,
    score = mean(accepted), reject = any(significant), alpha = alpha,
    method = method, significant_rectangles = all_rectangles,
    minimal_significant_rectangles = minimal)
  if (!is.null(mc)) result$monte_carlo <- mc
  class(result) <- "beta_tree_gof_fit"
  result
}

beta_tree_gof_fit <- function(X, null_probability, alpha = 0.05,
                              method = "weighted_bonferroni") {
  X <- beta_tree_validate_data(X)
  if (!is.function(null_probability)) stop("null_probability must be a function.")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be strictly between zero and one.")
  B <- BuildHist(X, alpha = alpha, method = method)
  d <- ncol(X)
  probabilities <- apply(B, 1L, function(row) {
    lower <- as.numeric(row[seq_len(d)])
    upper <- as.numeric(row[d + seq_len(d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    beta_tree_probability(null_probability, lower, upper)
  })
  lower <- B[, 2L * d + 2L]
  upper <- B[, 2L * d + 3L]
  root <- B[, 2L * d + 5L] == 0L
  if (any(abs(probabilities[root] - 1) > 1e-10))
    stop("null_probability must return one for the full-space root rectangle.")
  lower[root] <- upper[root] <- 1
  accepted <- lower <= probabilities & probabilities <= upper
  accepted[root] <- probabilities[root] == 1
  beta_tree_finish_result(B, probabilities, accepted, alpha, method)
}

beta_tree_cp_interval <- function(successes, m, alpha_level) {
  if (length(successes) != 1L || length(m) != 1L || successes < 0 ||
      m < 1 || successes > m || successes != as.integer(successes) ||
      m != as.integer(m)) stop("successes and m must be valid integer counts.")
  if (length(alpha_level) != 1L || !is.finite(alpha_level) ||
      alpha_level < 0 || alpha_level >= 1) stop("Invalid CP significance level.")
  if (alpha_level == 0) return(c(lower = 0, upper = 1))
  lower <- if (successes == 0L) 0 else
    qbeta(alpha_level / 2, successes, m - successes + 1L)
  upper <- if (successes == m) 1 else
    qbeta(1 - alpha_level / 2, successes + 1L, m - successes)
  c(lower = lower, upper = upper)
}

beta_tree_gof_mc_fit <- function(X, sampler, m, alpha = 0.05,
                                 seed = NULL, method = "weighted_bonferroni") {
  X <- beta_tree_validate_data(X)
  if (!is.function(sampler)) stop("sampler must be a function accepting n.")
  if (length(m) != 1L || !is.finite(m) || m < 1L || m != as.integer(m))
    stop("m must be a positive integer.")
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1)
    stop("alpha must be strictly between zero and one.")
  B <- BuildHist(X, alpha = alpha / 2, method = method)
  if (!is.null(seed)) set.seed(seed)
  mc_samples <- sampler(as.integer(m))
  mc_samples <- beta_tree_validate_data(mc_samples)
  if (nrow(mc_samples) != m || ncol(mc_samples) != ncol(X))
    stop("sampler(m) must return an m-by-d numeric matrix matching X's dimension.")
  d <- ncol(X)
  tree <- attr(B, "kdtree")
  count_nodes <- function(node, indices) {
    counts <- length(indices)
    if (!node$leaf) {
      p <- (node$depth %% d) + 1L
      split <- node$leftchild$up[[p]]
      z <- mc_samples[indices, p]
      left <- indices[z <= split]
      right <- indices[z >= split]
      counts <- c(counts, count_nodes(node$leftchild, left),
                  count_nodes(node$rightchild, right))
    }
    counts
  }
  successes <- count_nodes(tree, seq_len(as.integer(m)))
  if (length(successes) != nrow(B)) stop("Monte Carlo node ordering mismatch.")
  levels <- as.numeric(B[, 2L * d + 6L])
  root <- B[, 2L * d + 5L] == 0L
  if (any(successes[root] != m)) stop("The root must contain every Monte Carlo draw.")
  cp <- t(vapply(seq_len(nrow(B)), function(i)
    beta_tree_cp_interval(successes[i], m, levels[i]), numeric(2L)))
  data_lower <- B[, 2L * d + 2L]
  data_upper <- B[, 2L * d + 3L]
  data_lower[root] <- data_upper[root] <- 1
  cp[root, ] <- c(1, 1)
  overlap <- !(data_upper < cp[, 1L] | cp[, 2L] < data_lower)
  overlap[root] <- TRUE
  B[, 2L * d + 2L] <- data_lower
  B[, 2L * d + 3L] <- data_upper
  mc <- list(sample_size = as.integer(m), successes = successes,
    probability_estimate = successes / m, cp_lower = cp[, 1L],
    cp_upper = cp[, 2L], overlap = overlap,
    beta_tree_family_alpha = alpha / 2, cp_family_alpha = alpha / 2,
    beta_tree_node_alpha = levels, cp_node_alpha = levels,
    samples = NULL)
  beta_tree_finish_result(B, successes / m, overlap, alpha, method, mc)
}

beta_tree_print <- function(x, ...) {
  cat("Beta-tree GOF score:", format(x$score), "\n")
  cat("Reject:", x$reject, "\n")
  cat("Tree nodes:", nrow(x$node_table), "\n")
  cat("Significant rectangles:", nrow(x$significant_rectangles), "\n")
  invisible(x)
}

print.beta_tree_gof_fit <- function(x, ...) beta_tree_print(x, ...)

beta_tree_select_candidate <- function(scores, candidates) {
  scores <- scores[order(scores$candidate), , drop = FALSE]
  eligible <- scores[scores$candidate %in% candidates, , drop = FALSE]
  if (!nrow(eligible)) stop("No requested candidate has a score.")
  ones <- eligible$candidate[eligible$score == 1]
  if (length(ones)) return(list(selected = min(ones), reason = "first_score_one"))
  best <- max(eligible$score)
  list(selected = min(eligible$candidate[eligible$score == best]),
       reason = "maximum_score_smallest_tie")
}

plot_beta_tree_rectangles <- function(fit, X = NULL, xlim = NULL, ylim = NULL,
                                      col = "firebrick", lwd = 2, ...) {
  if (is.null(xlim)) xlim <- if (!is.null(X)) range(X[, 1L]) else c(0, 1)
  if (is.null(ylim)) ylim <- if (!is.null(X)) range(X[, 2L]) else c(0, 1)
  if (!is.null(X)) plot(X[, 1L], X[, 2L], xlim = xlim, ylim = ylim,
                        xlab = "x1", ylab = "x2", pch = 16, cex = .5, ...)
  else plot(NA_real_, NA_real_, xlim = xlim, ylim = ylim,
            xlab = "x1", ylab = "x2", ...)
  rects <- fit$minimal_significant_rectangles
  if (nrow(rects)) for (i in seq_len(nrow(rects))) {
    rect(rects[i, 1L], rects[i, 2L], rects[i, 3L], rects[i, 4L],
         border = col, lwd = lwd)
  }
  invisible(fit)
}

beta_tree_mixture_select <- function(X, candidates = 2:10, alpha = 0.1,
                                     true_components = NULL) {
  X <- beta_tree_validate_data(X)
  if (!requireNamespace("mvtnorm", quietly = TRUE))
    stop("Package 'mvtnorm' is required for Gaussian mixture rectangle probabilities.")
  if (!is.numeric(candidates) || is.complex(candidates))
    stop("candidates must be a non-empty numeric vector of positive integers.", call. = FALSE)
  if (!length(candidates))
    stop("candidates must be a non-empty numeric vector of positive integers.", call. = FALSE)
  if (anyNA(candidates) || any(!is.finite(candidates)) || any(candidates < 1) ||
      any(candidates != floor(candidates)))
    stop("candidates must contain only finite positive integer values.", call. = FALSE)
  if (any(candidates > nrow(X)))
    stop("A candidate cannot exceed the number of observations.", call. = FALSE)
  candidates <- sort(unique(as.integer(candidates)))
  distinct_rows <- nrow(unique(X))
  unsupported <- candidates[candidates >= 2L & candidates > distinct_rows]
  if (length(unsupported))
    stop("Candidate ", unsupported[1L], " exceeds the number of distinct observations available to k-means.",
         call. = FALSE)
  B <- BuildHist(X, alpha = alpha, method = "weighted_bonferroni")
  score_fit <- function(fit) {
    d <- ncol(X)
    probs <- apply(B, 1L, function(row) {
      lo <- as.numeric(row[seq_len(d)]); hi <- as.numeric(row[d + seq_len(d)])
      lo[is.na(lo)] <- -Inf; hi[is.na(hi)] <- Inf
      value <- 0
      for (j in seq_along(fit$weights)) {
        probability <- tryCatch(as.numeric(mvtnorm::pmvnorm(
          lower = lo, upper = hi, mean = fit$means[j, ],
          sigma = fit$covariances[[j]])), error = function(e) {
            stop("Gaussian mixture candidate component ", j,
                 " probability calculation failed: ", conditionMessage(e), call. = FALSE)
          })
        value <- value + fit$weights[j] * probability
      }
      value
    })
    lo <- B[, 2L * d + 2L]; hi <- B[, 2L * d + 3L]
    root <- B[, 2L * d + 5L] == 0L; lo[root] <- hi[root] <- 1
    mean(lo <= probs & probs <= hi)
  }
  fit_candidate <- function(k) {
    if (k == 1L) return(list(weights = 1, means = matrix(colMeans(X), 1L),
      covariances = list(stats::cov(X)), fit = NULL))
    km <- tryCatch(suppressWarnings(stats::kmeans(X, centers = k, nstart = 25L)),
      error = function(e) stop("Candidate ", k, " k-means fitting failed: ",
                               conditionMessage(e), call. = FALSE))
    covs <- lapply(seq_len(max(km$cluster)), function(j) {
      observations <- X[km$cluster == j, , drop = FALSE]
      if (nrow(observations) < 2L)
        stop("Candidate ", k, ", component ", j,
             ": at least two observations are required for sample covariance.", call. = FALSE)
      stats::cov(observations)
    })
    list(weights = km$size / sum(km$size), means = km$centers,
         covariances = covs, fit = km)
  }
  # The public interface follows Algorithm 1 in increasing candidate order.
  # For sets beginning at 2 this preserves the original RNG-consuming sequence.
  rows <- list(); fits <- list()
  for (k in candidates) {
    fit <- fit_candidate(k)
    beta_tree_validate_mixture_parameters(fit$means, fit$covariances, fit$weights,
                                          context = paste0("Candidate ", k))
    score <- tryCatch(score_fit(fit), error = function(e) {
      stop("Candidate ", k, " GOF scoring failed: ", conditionMessage(e), call. = FALSE)
    })
    rows[[length(rows) + 1L]] <- data.frame(candidate = k, score = score)
    fits[[as.character(k)]] <- fit
    if (score == 1) break
  }
  scores <- do.call(rbind, rows)
  eligible <- scores[scores$candidate %in% candidates, , drop = FALSE]
  choice <- beta_tree_select_candidate(eligible, candidates)
  selected <- choice$selected
  reason <- choice$reason
  list(selected_components = selected, selected_score =
         eligible$score[match(selected, eligible$candidate)],
       achieved_score_one = any(eligible$score == 1), maximum_score = max(eligible$score),
       evaluated_candidates = scores$candidate,
       recovery = if (is.null(true_components)) NA else selected == true_components,
       selection_reason = reason, candidate_scores = scores,
       selected_fit = fits[[as.character(selected)]])
}
