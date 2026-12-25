# SPDX-License-Identifier: AGPL-3.0-only
# Isolated adapter for tree-construction sensitivity. The manuscript defaults
# remain in beta_tree_functions.R and are not changed here.

validate_tree_variant <- function(tree_variant) {
  match.arg(tree_variant, c("full", "leaves_only"))
}

build_sensitivity_tree <- function(X, min_node_multiplier = 4) {
  if (!is.matrix(X) || !is.numeric(X) || nrow(X) < 2L || ncol(X) < 1L ||
      any(!is.finite(X))) stop("X must be a finite numeric matrix.")
  if (length(min_node_multiplier) != 1L || !is.finite(min_node_multiplier) ||
      min_node_multiplier <= 0) stop("min_node_multiplier must be positive.")

  n <- nrow(X)
  d <- ncol(X)
  threshold <- min_node_multiplier * log(n)
  root <- list(
    leftchild = NULL, rightchild = NULL, ndat = n, depth = 0L,
    low = rep(NA_real_, d), up = rep(NA_real_, d), leaf = FALSE,
    bounded = FALSE
  )
  nodes_per_depth <- integer(0)

  add_node <- function(x, node) {
    depth <- node$depth
    if (length(nodes_per_depth) < depth + 1L) {
      nodes_per_depth <<- c(
        nodes_per_depth,
        rep(0L, depth + 1L - length(nodes_per_depth))
      )
    }
    nodes_per_depth[[depth + 1L]] <<- nodes_per_depth[[depth + 1L]] + 1L

    # This is exactly the existing strict stopping rule, parameterized by c.
    if (node$ndat < threshold) {
      node$leaf <- TRUE
      return(node)
    }

    split_coordinate <- (depth %% d) + 1L
    x_sorted <- x[order(x[, split_coordinate]), , drop = FALSE]
    m <- node$ndat
    median_index <- ceiling(m / 2)
    left_n <- median_index - 1L
    right_n <- m - median_index

    left_x <- x_sorted[seq_len(left_n), , drop = FALSE]
    right_x <- x_sorted[seq.int(median_index + 1L, m), , drop = FALSE]
    left <- node
    right <- node
    left$depth <- depth + 1L
    right$depth <- depth + 1L
    left$ndat <- left_n
    right$ndat <- right_n
    left$up[[split_coordinate]] <- x_sorted[median_index, split_coordinate]
    right$low[[split_coordinate]] <- x_sorted[median_index, split_coordinate]
    node$leftchild <- add_node(left_x, left)
    node$rightchild <- add_node(right_x, right)
    node
  }

  tree <- add_node(X, root)
  list(
    kdtree = tree,
    nodes_per_depth = nodes_per_depth,
    min_node_multiplier = min_node_multiplier,
    min_node_size = threshold
  )
}

flatten_sensitivity_tree <- function(tree, d) {
  rows <- list()
  visit <- function(node) {
    rows[[length(rows) + 1L]] <<- c(
      node$low, node$up, ndat = node$ndat, depth = node$depth,
      is_leaf = as.integer(isTRUE(node$leaf))
    )
    if (!isTRUE(node$leaf)) {
      visit(node$leftchild)
      visit(node$rightchild)
    }
  }
  visit(tree)
  out <- as.data.frame(do.call(rbind, rows))
  names(out) <- c(
    paste0("low_", seq_len(d)), paste0("up_", seq_len(d)),
    "ndat", "depth", "is_leaf"
  )
  out$ndat <- as.integer(out$ndat)
  out$depth <- as.integer(out$depth)
  out$is_leaf <- as.logical(out$is_leaf)
  out
}

allocate_sensitivity_alpha <- function(nodes, alpha, tree_variant) {
  tree_variant <- validate_tree_variant(tree_variant)
  if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must lie strictly between zero and one.")
  }
  tested <- nodes$depth > 0L
  if (tree_variant == "leaves_only") tested <- tested & nodes$is_leaf
  tested_depths <- sort(unique(nodes$depth[tested]))
  maximum_depth <- max(nodes$depth)

  # Manuscript depth preference: depth h has unnormalized weight
  # 1/(Dmax-h+2). Full-tree use exactly reproduces ConfLevel(). For leaves,
  # the same preference is renormalized over depths containing tested leaves.
  depth_weights <- 1 / (maximum_depth - tested_depths + 2)
  if (tree_variant == "full" && identical(tested_depths, seq_len(maximum_depth))) {
    # Sum in the same order as ConfLevel() for exact default reproduction.
    normalizer <- sum(1 / (2:(maximum_depth + 1L)))
  } else {
    normalizer <- sum(depth_weights)
  }
  depth_weights <- depth_weights / normalizer
  names(depth_weights) <- as.character(tested_depths)
  local_alpha <- numeric(nrow(nodes))
  for (h in tested_depths) {
    at_depth <- which(tested & nodes$depth == h)
    if (tree_variant == "full") {
      # Preserve ConfLevel()'s operation order as well as its formula.
      local_alpha[at_depth] <- alpha /
        ((maximum_depth - h + 2) * length(at_depth) * normalizer)
    } else {
      local_alpha[at_depth] <- alpha * depth_weights[[as.character(h)]] /
        length(at_depth)
    }
  }
  list(
    local_alpha = local_alpha,
    tested = tested,
    depth_weights = depth_weights,
    allocated_alpha = sum(local_alpha)
  )
}

build_sensitivity_histogram <- function(X, alpha = 0.05, tree_variant = "full",
                                        min_node_multiplier = 4) {
  tree_variant <- validate_tree_variant(tree_variant)
  n <- nrow(X)
  d <- ncol(X)
  built <- build_sensitivity_tree(X, min_node_multiplier)
  nodes <- flatten_sensitivity_tree(built$kdtree, d)
  allocation <- allocate_sensitivity_alpha(nodes, alpha, tree_variant)
  a <- allocation$local_alpha

  nodes$mass_hat <- (nodes$ndat + 1) / n
  nodes$lower_mass <- stats::qbeta(a / 2, nodes$ndat + 1, n - nodes$ndat)
  nodes$upper_mass <- stats::qbeta(1 - a / 2, nodes$ndat + 1, n - nodes$ndat)
  nodes$local_alpha <- a
  nodes$tested <- allocation$tested
  attr(nodes, "kdtree") <- built$kdtree
  attr(nodes, "nodes_per_depth") <- built$nodes_per_depth
  attr(nodes, "depth_weights") <- allocation$depth_weights
  attr(nodes, "allocated_alpha") <- allocation$allocated_alpha
  attr(nodes, "min_node_size") <- built$min_node_size
  nodes
}

normal_rectangle_probability <- function(lower, upper) {
  prod(stats::pnorm(upper) - stats::pnorm(lower))
}

uniform_rectangle_probability <- function(lower, upper) {
  lower <- pmax(lower, 0)
  upper <- pmin(upper, 1)
  prod(pmax(upper - lower, 0))
}

evaluate_sensitivity_tree <- function(X, null_distribution = c("normal", "uniform"),
                                      alpha = 0.05, tree_variant = "full",
                                      min_node_multiplier = 4) {
  null_distribution <- match.arg(null_distribution)
  started <- proc.time()[["elapsed"]]
  nodes <- build_sensitivity_histogram(
    X, alpha = alpha, tree_variant = tree_variant,
    min_node_multiplier = min_node_multiplier
  )
  d <- ncol(X)
  tested_indices <- which(nodes$tested)
  probabilities <- vapply(tested_indices, function(i) {
    lower <- as.numeric(nodes[i, paste0("low_", seq_len(d)), drop = TRUE])
    upper <- as.numeric(nodes[i, paste0("up_", seq_len(d)), drop = TRUE])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    if (null_distribution == "normal") {
      normal_rectangle_probability(lower, upper)
    } else {
      uniform_rectangle_probability(lower, upper)
    }
  }, numeric(1))
  accepted <- nodes$lower_mass[tested_indices] <= probabilities &
    probabilities <= nodes$upper_mass[tested_indices]
  elapsed <- proc.time()[["elapsed"]] - started

  significant_indices <- tested_indices[!accepted]
  maximum_depth <- max(nodes$depth)
  internal_depths <- sort(unique(nodes$depth[!nodes$is_leaf]))
  split_coordinates <- sort(unique((internal_depths %% d) + 1L))
  list(
    reject = any(!accepted),
    # Preserve the repository's legacy score convention, which includes the
    # untested root as an accepted row. The decision still uses non-root tested
    # nodes only. tested_beta_tree_score is the collection-only diagnostic.
    beta_tree_score = (1 + sum(accepted)) / (1 + length(accepted)),
    tested_beta_tree_score = mean(accepted),
    number_of_nodes = nrow(nodes),
    number_of_tested_nodes = length(tested_indices),
    number_of_leaves = sum(nodes$is_leaf),
    maximum_depth = maximum_depth,
    number_of_significant_regions = length(significant_indices),
    number_of_minimal_significant_regions = NA_integer_,
    runtime_seconds = unname(elapsed),
    significant_indices = significant_indices,
    tested_indices = tested_indices,
    accepted = accepted,
    null_probabilities = probabilities,
    node_table = nodes,
    allocated_alpha = attr(nodes, "allocated_alpha"),
    split_coordinates = split_coordinates
  )
}

evaluate_localized_sensitivity <- function(X, alpha = 0.05,
                                           tree_variant = "full",
                                           min_node_multiplier = 4) {
  started <- proc.time()[["elapsed"]]
  result <- evaluate_sensitivity_tree(
    X, null_distribution = "uniform", alpha = alpha,
    tree_variant = tree_variant,
    min_node_multiplier = min_node_multiplier
  )
  nodes <- result$node_table
  d <- ncol(X)
  if (!length(result$significant_indices)) {
    minimal <- matrix(numeric(), nrow = 0L, ncol = 2L * d)
  } else {
    lows <- as.matrix(nodes[
      result$significant_indices, paste0("low_", seq_len(d)), drop = FALSE
    ])
    ups <- as.matrix(nodes[
      result$significant_indices, paste0("up_", seq_len(d)), drop = FALSE
    ])
    lows[is.na(lows)] <- -Inf
    ups[is.na(ups)] <- Inf
    minimal <- extract_minimal_significant_rectangles(cbind(lows, ups))
  }
  if (d == 2L) {
    colnames(minimal) <- c("xmin", "ymin", "xmax", "ymax")
    minimal <- clip_rectangles(minimal)
  }
  result$minimal_significant_rectangles <- minimal
  result$number_of_minimal_significant_regions <- nrow(minimal)
  result$runtime_seconds <- unname(proc.time()[["elapsed"]] - started)
  result
}

