# SPDX-License-Identifier: AGPL-3.0-only
# Utilities for the isolated Beta-tree dimension/orientation study.
# The statistical procedure itself remains in beta_tree_functions.R.

standard_normal_rectangle_probability <- function(lower, upper, params = NULL) {
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  if (length(lower) != length(upper) || !length(lower)) {
    stop("lower and upper must have the same positive length.")
  }
  if (anyNA(lower) || anyNA(upper) || any(lower > upper)) {
    stop("Rectangle bounds must be nonmissing and lower <= upper.")
  }
  widths <- stats::pnorm(upper) - stats::pnorm(lower)
  prod(widths)
}

axis_mean <- function(d, delta, coordinate = 1L) {
  if (d < 1L || coordinate < 1L || coordinate > d) stop("Invalid coordinate.")
  mu <- numeric(d)
  mu[[coordinate]] <- delta
  mu
}

diagonal_mean <- function(d, delta) rep(delta / sqrt(d), d)

rotation_mean <- function(delta, theta) delta * c(cos(theta), sin(theta))

generate_shifted_normal <- function(n, mu) {
  matrix(stats::rnorm(n * length(mu)), nrow = n, ncol = length(mu)) +
    matrix(mu, nrow = n, ncol = length(mu), byrow = TRUE)
}

stable_integer_seed <- function(...) {
  key <- paste(..., sep = "|")
  hash <- 104729
  for (value in utf8ToInt(key)) hash <- (hash * 131 + value) %% 2147483646
  as.integer(hash + 1)
}

dimension_orientation_seed <- function(experiment, d, delta, replicate) {
  # The seed deliberately excludes orientation/signal position so alternatives
  # within a comparison use the same underlying standard-normal innovations.
  stable_integer_seed("dimension_orientation_v1", experiment, d,
                      sprintf("%.8f", delta), replicate)
}

configuration_slug <- function(task) {
  fields <- c(
    task$experiment, paste0("d", task$d), paste0("delta", sprintf("%.2f", task$delta)),
    if (!is.na(task$orientation)) task$orientation else NULL,
    if (!is.na(task$signal_position)) task$signal_position else NULL,
    if (!is.na(task$theta_if_applicable)) {
      paste0("theta", gsub("[.]", "p", sprintf("%.5f", task$theta_if_applicable)))
    } else NULL
  )
  gsub("[^A-Za-z0-9_-]", "_", paste(fields, collapse = "_"))
}

run_beta_tree_nd <- function(X, alpha = 0.05) {
  started <- Sys.time()
  B <- BuildHist(X, alpha = alpha, method = "weighted_bonferroni")
  d <- ncol(X)
  probabilities <- apply(B, 1L, function(row) {
    lower <- as.numeric(row[seq_len(d)])
    upper <- as.numeric(row[d + seq_len(d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    standard_normal_rectangle_probability(lower, upper)
  })
  lower_bounds <- B[, 2L * d + 2L]
  upper_bounds <- B[, 2L * d + 3L]
  accepted <- lower_bounds <= probabilities & probabilities <= upper_bounds
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  depths <- as.integer(B[, 2L * d + 5L])

  list(
    reject = any(!accepted), beta_tree_score = mean(accepted),
    number_of_tree_nodes = nrow(B), maximum_tree_depth = max(depths),
    number_of_significant_regions = sum(!accepted),
    runtime_seconds = elapsed
  )
}

mean_for_task <- function(task) {
  if (task$experiment == "null") return(numeric(task$d))
  if (task$experiment == "orientation") {
    if (task$orientation == "axis") return(axis_mean(task$d, task$delta, 1L))
    if (task$orientation == "diagonal") return(diagonal_mean(task$d, task$delta))
  }
  if (task$experiment == "ordering") {
    return(axis_mean(task$d, task$delta, task$signal_coordinate))
  }
  if (task$experiment == "rotation") {
    return(rotation_mean(task$delta, task$theta_if_applicable))
  }
  stop("Unknown task specification.")
}

failed_beta_tree_result <- function(message, started) {
  list(
    reject = NA, beta_tree_score = NA_real_, number_of_tree_nodes = NA_integer_,
    maximum_tree_depth = NA_integer_, number_of_significant_regions = NA_integer_,
    runtime_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
    error_message = message
  )
}

result_row <- function(result, replicate, seed, n, alpha, task,
                       signal_position = task$signal_position,
                       signal_coordinate = task$signal_coordinate) {
  data.frame(
    replicate = replicate, seed = seed, n = n, d = task$d, alpha = alpha,
    delta = task$delta, experiment = task$experiment,
    orientation = task$orientation, signal_position = signal_position,
    signal_coordinate = signal_coordinate,
    theta_if_applicable = task$theta_if_applicable,
    reject = result$reject, beta_tree_score = result$beta_tree_score,
    number_of_tree_nodes = result$number_of_tree_nodes,
    maximum_tree_depth = result$maximum_tree_depth,
    number_of_significant_regions = result$number_of_significant_regions,
    runtime_seconds = result$runtime_seconds,
    error_message = if (is.null(result$error_message)) "" else result$error_message,
    stringsAsFactors = FALSE
  )
}

simulate_standard_replicate <- function(replicate, task, n, alpha) {
  seed <- dimension_orientation_seed(task$experiment, task$d, task$delta, replicate)
  set.seed(seed)
  X <- generate_shifted_normal(n, mean_for_task(task))
  started <- Sys.time()
  result <- tryCatch(
    run_beta_tree_nd(X, alpha),
    error = function(e) failed_beta_tree_result(conditionMessage(e), started)
  )
  result_row(result, replicate, seed, n, alpha, task)
}

permutation_order <- function(d, signal_position) {
  noise <- seq.int(2L, d)
  append(noise, 1L, after = signal_position - 1L)
}

simulate_permutation_replicate <- function(replicate, task, n, alpha) {
  seed <- dimension_orientation_seed("permutation", task$d, task$delta, replicate)
  set.seed(seed)
  base_X <- generate_shifted_normal(n, axis_mean(task$d, task$delta, 1L))
  rows <- vector("list", task$d)
  for (position in seq_len(task$d)) {
    order <- permutation_order(task$d, position)
    X <- base_X[, order, drop = FALSE]
    started <- Sys.time()
    result <- tryCatch(
      run_beta_tree_nd(X, alpha),
      error = function(e) failed_beta_tree_result(conditionMessage(e), started)
    )
    rows[[position]] <- result_row(
      result, replicate, seed, n, alpha, task,
      signal_position = paste0("position_", position),
      signal_coordinate = position
    )
  }
  do.call(rbind, rows)
}
