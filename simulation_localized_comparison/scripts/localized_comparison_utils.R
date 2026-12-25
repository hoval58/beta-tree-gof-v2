# SPDX-License-Identifier: AGPL-3.0-only
# Shared utilities for the paired global-power comparison under localized alternatives.

find_project_root <- function() {
  file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  starts <- c(if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))), getwd())
  for (start in unique(starts)) {
    candidate <- normalizePath(start, winslash = "/", mustWork = TRUE)
    repeat {
      if (file.exists(file.path(candidate, "beta_tree_functions.R")) &&
          dir.exists(file.path(candidate, "simulations", "gof_comparison"))) return(candidate)
      parent <- dirname(candidate)
      if (identical(parent, candidate)) break
      candidate <- parent
    }
  }
  stop("Could not locate project root.")
}

PROJECT_ROOT <- find_project_root()
STUDY_ROOT <- file.path(PROJECT_ROOT, "simulation_localized_comparison")
RESULTS_ROOT <- file.path(STUDY_ROOT, "results")
FIGURES_ROOT <- file.path(STUDY_ROOT, "figures")
COMPARISON_DIR <- file.path(PROJECT_ROOT, "simulations", "gof_comparison")
GLOBAL_DIR <- file.path(PROJECT_ROOT, "simulations", "global_gof")
LOCALIZED_DIR <- file.path(PROJECT_ROOT, "simulations", "localized_alternatives")

.libPaths(c(file.path(COMPARISON_DIR, "library"), .libPaths()))
source(file.path(PROJECT_ROOT, "beta_tree_functions.R"), local = FALSE)
source(file.path(GLOBAL_DIR, "methods.R"), local = FALSE)
source(file.path(COMPARISON_DIR, "config.R"), local = FALSE)
source(file.path(COMPARISON_DIR, "competitor_methods.R"), local = FALSE)
source(file.path(LOCALIZED_DIR, "config.R"), local = FALSE)
source(file.path(LOCALIZED_DIR, "localized_utils.R"), local = FALSE)
source(file.path(LOCALIZED_DIR, "beta_tree_adapter.R"), local = FALSE)

LOCALIZED_COMPARISON_N <- 500L
LOCALIZED_COMPARISON_EPSILONS <- c(0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10)
LOCALIZED_COMPARISON_ALPHA <- 0.05
LOCALIZED_COMPARISON_METHODS <- c("Beta-tree", "Projection-CvM", "KSD", "Energy")
LOCALIZED_COMPARISON_KSD_BOOTSTRAPS <- 1000L
LOCALIZED_COMPARISON_CALIBRATION_LABEL <- "final_M9999"
LOCALIZED_COMPARISON_CALIBRATION_SIZE <- 9999L
LOCALIZED_COMPARISON_REGION <- c(xmin = 0.65, xmax = 0.85, ymin = 0.65, ymax = 0.85)

localized_comparison_seed <- function(epsilon, replicate_id) {
  deterministic_localized_seed(
    LOCALIZED_COMPARISON_N, epsilon, "medium", replicate_id, "fixed"
  )
}

localized_comparison_method_seed <- function(dataset_seed) {
  comparison_method_seed(dataset_seed, "KSD")
}

localized_dataset_fingerprint <- function(X) {
  n <- nrow(X)
  weights <- seq_len(n) / n
  sum(X[, 1L] * weights + X[, 2L] * rev(weights))
}

load_localized_comparison_calibration <- function() {
  path <- file.path(
    PROJECT_ROOT, "results", "gof_comparison", "calibration",
    LOCALIZED_COMPARISON_CALIBRATION_LABEL,
    paste0("null_calibration_", LOCALIZED_COMPARISON_CALIBRATION_LABEL, ".rds")
  )
  if (!file.exists(path)) stop("Missing final calibration bank: ", path)
  all <- readRDS(path)
  x <- all[all$n == LOCALIZED_COMPARISON_N, , drop = FALSE]
  if (nrow(x) != LOCALIZED_COMPARISON_CALIBRATION_SIZE ||
      any(!is.finite(x$Projection_CvM)) || any(!is.finite(x$Energy))) {
    stop("The existing n=500 calibration bank is incompatible.")
  }
  list(Projection_CvM = x$Projection_CvM, Energy = x$Energy, path = path)
}

load_previous_localized_beta <- function(B = 1000L) {
  path <- file.path(
    PROJECT_ROOT, "results", "localized_alternatives", "raw", "final_B1000",
    "localized_raw_final_B1000.rds"
  )
  if (!file.exists(path)) stop("Missing existing localized Beta-tree results: ", path)
  all <- readRDS(path)
  x <- all[
    all$n == LOCALIZED_COMPARISON_N & all$region_label == "medium" &
      all$epsilon %in% LOCALIZED_COMPARISON_EPSILONS & all$replicate <= B,
    , drop = FALSE
  ]
  expected <- B * length(LOCALIZED_COMPARISON_EPSILONS)
  if (nrow(x) != expected || anyDuplicated(x[c("epsilon", "replicate")]) ||
      any(is.na(x$reject)) || any(nzchar(x$error_message))) {
    stop("Existing localized Beta-tree results are incomplete or incompatible.")
  }
  expected_seeds <- mapply(localized_comparison_seed, x$epsilon, x$replicate)
  if (!all(x$seed == expected_seeds)) stop("Existing localized seeds do not reconstruct exactly.")
  attr(x, "source_path") <- path
  x
}

safe_localized_method <- function(expression, started = proc.time()[["elapsed"]]) {
  tryCatch({
    value <- force(expression)
    value$error_message <- ""
    value
  }, error = function(e) list(
    statistic = NA_real_, p_value = NA_real_, score = NA_real_, reject = NA,
    runtime_seconds = unname(proc.time()[["elapsed"]] - started),
    inner_replicates = NA_integer_, tuning = "", number_of_nodes = NA_integer_,
    number_of_significant_regions = NA_integer_, error_message = conditionMessage(e)
  ))
}

check_and_transform_uniform <- function(X) {
  below_or_equal_zero <- sum(X <= 0)
  above_or_equal_one <- sum(X >= 1)
  if (below_or_equal_zero || above_or_equal_one) {
    stop(sprintf(
      "qnorm endpoint encountered: %d values <=0 and %d values >=1; no clipping applied.",
      below_or_equal_zero, above_or_equal_one
    ))
  }
  Z <- stats::qnorm(X)
  if (any(!is.finite(Z))) stop("qnorm produced a non-finite value; no clipping applied.")
  dimnames(Z) <- dimnames(X)
  Z
}

beta_tree_scale_diagnostic <- function(X, scale = c("uniform", "gaussian")) {
  scale <- match.arg(scale)
  started <- proc.time()[["elapsed"]]
  B <- BuildHist(X, alpha = LOCALIZED_COMPARISON_ALPHA, method = "weighted_bonferroni")
  d <- ncol(X)
  probabilities <- apply(B, 1L, function(row) {
    lower <- as.numeric(row[seq_len(d)])
    upper <- as.numeric(row[d + seq_len(d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    if (scale == "uniform") {
      uniform_unit_square_probability(lower, upper)
    } else {
      null_standard_normal_2d(lower, upper)
    }
  })
  lower_bounds <- B[, 2L * d + 2L]
  upper_bounds <- B[, 2L * d + 3L]
  accepted <- lower_bounds <= probabilities & probabilities <= upper_bounds
  list(
    B = B, probabilities = probabilities, accepted = accepted,
    reject = any(!accepted), score = mean(accepted),
    number_of_nodes = nrow(B), number_of_significant_regions = sum(!accepted),
    runtime_seconds = unname(proc.time()[["elapsed"]] - started)
  )
}

max_abs_difference <- function(x, y) {
  if (!identical(dim(x), dim(y)) && length(x) != length(y)) return(Inf)
  x <- as.numeric(x)
  y <- as.numeric(y)
  if (!identical(is.na(x), is.na(y))) return(Inf)
  ok <- !is.na(x) & !is.na(y)
  if (!any(ok)) 0 else max(abs(x[ok] - y[ok]))
}

validate_beta_tree_invariance <- function(X, reused_beta_row) {
  Z <- check_and_transform_uniform(X)
  uniform <- beta_tree_scale_diagnostic(X, "uniform")
  gaussian <- beta_tree_scale_diagnostic(Z, "gaussian")
  d <- ncol(X)
  bound_columns <- seq_len(2L * d)
  other_columns <- setdiff(seq_len(ncol(uniform$B)), bound_columns)
  expected_gaussian_bounds <- stats::qnorm(uniform$B[, bound_columns, drop = FALSE])
  gaussian_bounds <- gaussian$B[, bound_columns, drop = FALSE]
  structure_match <- nrow(uniform$B) == nrow(gaussian$B) &&
    identical(is.na(expected_gaussian_bounds), is.na(gaussian_bounds)) &&
    max_abs_difference(expected_gaussian_bounds, gaussian_bounds) < 1e-12 &&
    max_abs_difference(uniform$B[, other_columns, drop = FALSE],
                       gaussian$B[, other_columns, drop = FALSE]) < 1e-14
  data.frame(
    tree_structure_match = structure_match,
    node_count_match = uniform$number_of_nodes == gaussian$number_of_nodes,
    region_counts_match = identical(uniform$B[, 2L * d + 4L], gaussian$B[, 2L * d + 4L]),
    max_transformed_boundary_difference = max_abs_difference(expected_gaussian_bounds, gaussian_bounds),
    max_nonboundary_tree_difference = max_abs_difference(
      uniform$B[, other_columns, drop = FALSE], gaussian$B[, other_columns, drop = FALSE]
    ),
    max_null_probability_difference = max_abs_difference(uniform$probabilities, gaussian$probabilities),
    accepted_regions_match = identical(uniform$accepted, gaussian$accepted),
    score_difference = uniform$score - gaussian$score,
    rejection_match = identical(uniform$reject, gaussian$reject),
    significant_region_count_match =
      uniform$number_of_significant_regions == gaussian$number_of_significant_regions,
    saved_seed_match = reused_beta_row$seed[[1L]] == localized_comparison_seed(
      reused_beta_row$epsilon[[1L]], reused_beta_row$replicate[[1L]]
    ),
    saved_score_difference = uniform$score - reused_beta_row$beta_tree_score[[1L]],
    saved_rejection_match = identical(uniform$reject, reused_beta_row$reject[[1L]]),
    stringsAsFactors = FALSE
  )
}

localized_method_row <- function(method, result, replicate_id, seed, X, Z, epsilon,
                                 endpoint_zero, endpoint_one, source_label) {
  p_value <- if (is.null(result$p_value)) NA_real_ else result$p_value
  reject <- if (method == "Beta-tree") result$reject else
    if (is.finite(p_value)) p_value <= LOCALIZED_COMPARISON_ALPHA else NA
  data.frame(
    replicate = replicate_id, seed = seed,
    method_seed = if (method == "KSD") localized_comparison_method_seed(seed) else NA_integer_,
    uniform_fingerprint = localized_dataset_fingerprint(X),
    transformed_fingerprint = localized_dataset_fingerprint(Z),
    n = LOCALIZED_COMPARISON_N, epsilon = epsilon, alpha = LOCALIZED_COMPARISON_ALPHA,
    A_xmin = LOCALIZED_COMPARISON_REGION[["xmin"]],
    A_xmax = LOCALIZED_COMPARISON_REGION[["xmax"]],
    A_ymin = LOCALIZED_COMPARISON_REGION[["ymin"]],
    A_ymax = LOCALIZED_COMPARISON_REGION[["ymax"]],
    method = method, reject = reject, p_value = p_value,
    statistic = if (is.null(result$statistic)) NA_real_ else result$statistic,
    beta_tree_score = if (is.null(result$score)) NA_real_ else result$score,
    runtime_seconds = result$runtime_seconds,
    inner_calibration_replicates = if (is.null(result$inner_replicates)) NA_integer_ else result$inner_replicates,
    tuning = if (is.null(result$tuning)) "Existing uniform-null weighted-Bonferroni Beta-tree" else result$tuning,
    calibration_label = if (method %in% c("Projection-CvM", "Energy"))
      LOCALIZED_COMPARISON_CALIBRATION_LABEL else if (method == "KSD") "bootstrap" else "not_applicable",
    number_of_tree_nodes = if (is.null(result$number_of_nodes)) NA_integer_ else result$number_of_nodes,
    number_of_significant_regions = if (is.null(result$number_of_significant_regions)) NA_integer_ else result$number_of_significant_regions,
    qnorm_values_le_zero = endpoint_zero, qnorm_values_ge_one = endpoint_one,
    transform = if (method == "Beta-tree") "original uniform scale" else "coordinate-wise qnorm; no clipping",
    result_source = source_label,
    error_message = if (is.null(result$error_message)) "" else result$error_message,
    stringsAsFactors = FALSE
  )
}

simulate_localized_comparison_replicate <- function(replicate_id, epsilon, calibration,
                                                     reused_beta_row, nboot,
                                                     check_invariance = FALSE) {
  seed <- localized_comparison_seed(epsilon, replicate_id)
  set.seed(seed)
  X <- generate_localized_mixture(
    LOCALIZED_COMPARISON_N, epsilon, LOCALIZED_COMPARISON_REGION
  )
  localized_component <- attr(X, "localized_component")
  localized_points_inside <- if (any(localized_component)) all(
    X[localized_component, 1L] >= LOCALIZED_COMPARISON_REGION[["xmin"]] &
      X[localized_component, 1L] <= LOCALIZED_COMPARISON_REGION[["xmax"]] &
      X[localized_component, 2L] >= LOCALIZED_COMPARISON_REGION[["ymin"]] &
      X[localized_component, 2L] <= LOCALIZED_COMPARISON_REGION[["ymax"]]
  ) else TRUE
  endpoint_zero <- sum(X <= 0)
  endpoint_one <- sum(X >= 1)
  Z_result <- tryCatch(check_and_transform_uniform(X), error = identity)
  if (inherits(Z_result, "error")) {
    Z <- matrix(NA_real_, nrow(X), ncol(X))
    transform_error <- conditionMessage(Z_result)
  } else {
    Z <- Z_result
    transform_error <- ""
  }

  beta <- list(
    reject = reused_beta_row$reject[[1L]], score = reused_beta_row$beta_tree_score[[1L]],
    statistic = reused_beta_row$beta_tree_score[[1L]],
    runtime_seconds = reused_beta_row$runtime_seconds[[1L]],
    number_of_nodes = reused_beta_row$number_of_tree_nodes[[1L]],
    number_of_significant_regions = reused_beta_row$number_of_significant_regions[[1L]],
    tuning = "Existing uniform-null weighted-Bonferroni Beta-tree",
    error_message = ""
  )
  if (nzchar(transform_error)) {
    failed <- list(statistic = NA_real_, p_value = NA_real_, runtime_seconds = 0,
                   inner_replicates = NA_integer_, tuning = "", error_message = transform_error)
    projection <- ksd <- energy <- failed
  } else {
    projection <- safe_localized_method(run_projection_cvm(Z, calibration))
    ksd <- safe_localized_method(run_ksd(
      Z, nboot = nboot, method_seed = localized_comparison_method_seed(seed)
    ))
    energy <- safe_localized_method(run_energy_fixed(Z, calibration))
  }

  rows <- rbind(
    localized_method_row("Beta-tree", beta, replicate_id, seed, X, Z, epsilon,
                         endpoint_zero, endpoint_one, "reused_localized_Beta_tree"),
    localized_method_row("Projection-CvM", projection, replicate_id, seed, X, Z, epsilon,
                         endpoint_zero, endpoint_one, "new_transformed_comparison"),
    localized_method_row("KSD", ksd, replicate_id, seed, X, Z, epsilon,
                         endpoint_zero, endpoint_one, "new_transformed_comparison"),
    localized_method_row("Energy", energy, replicate_id, seed, X, Z, epsilon,
                         endpoint_zero, endpoint_one, "new_transformed_comparison")
  )
  validation <- data.frame(
    replicate = replicate_id, epsilon = epsilon, seed = seed,
    generated_seed_matches_saved = reused_beta_row$seed[[1L]] == seed,
    qnorm_values_le_zero = endpoint_zero, qnorm_values_ge_one = endpoint_one,
    minimum_uniform_value = min(X), maximum_uniform_value = max(X),
    transformed_all_finite = !nzchar(transform_error), transform_error = transform_error,
    localized_component_count = sum(localized_component),
    localized_component_points_inside_A = localized_points_inside,
    max_qnorm_roundtrip_difference = if (nzchar(transform_error)) NA_real_ else max(abs(stats::pnorm(Z) - X)),
    stringsAsFactors = FALSE
  )
  if (check_invariance && !nzchar(transform_error)) {
    validation <- cbind(validation, validate_beta_tree_invariance(X, reused_beta_row))
  }
  list(rows = rows, validation = validation)
}
