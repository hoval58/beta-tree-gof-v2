# SPDX-License-Identifier: AGPL-3.0-only
# Shared utilities for the contiguous Gaussian location-alternative study.
# Existing method implementations are sourced unchanged.

find_project_root <- function() {
  command_args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", command_args, value = TRUE)
  starts <- c(
    if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))),
    getwd()
  )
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
STUDY_ROOT <- file.path(PROJECT_ROOT, "simulation_contiguous_alternatives")
RESULTS_ROOT <- file.path(STUDY_ROOT, "results")
FIGURES_ROOT <- file.path(STUDY_ROOT, "figures")
COMPARISON_DIR <- file.path(PROJECT_ROOT, "simulations", "gof_comparison")
GLOBAL_DIR <- file.path(PROJECT_ROOT, "simulations", "global_gof")

.libPaths(c(file.path(COMPARISON_DIR, "library"), .libPaths()))
source(file.path(PROJECT_ROOT, "beta_tree_functions.R"), local = FALSE)
source(file.path(GLOBAL_DIR, "data_generators.R"), local = FALSE)
source(file.path(GLOBAL_DIR, "methods.R"), local = FALSE)
source(file.path(COMPARISON_DIR, "config.R"), local = FALSE)
source(file.path(COMPARISON_DIR, "competitor_methods.R"), local = FALSE)

CONTIGUOUS_SAMPLE_SIZES <- c(250L, 500L, 1000L)
CONTIGUOUS_C_GRID <- c(0, 1, 2, 3, 4)
CONTIGUOUS_ALPHA <- 0.05
CONTIGUOUS_METHODS <- c("Beta-tree", "Projection-CvM", "KSD", "Energy")
CONTIGUOUS_KSD_BOOTSTRAPS <- 1000L
CONTIGUOUS_CALIBRATION_LABEL <- "final_M9999"
CONTIGUOUS_CALIBRATION_SIZE <- 9999L

contiguous_tasks <- function() {
  tasks <- expand.grid(
    n = CONTIGUOUS_SAMPLE_SIZES,
    c = CONTIGUOUS_C_GRID,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  tasks$n_index <- match(tasks$n, CONTIGUOUS_SAMPLE_SIZES)
  tasks$c_index <- match(tasks$c, CONTIGUOUS_C_GRID)
  tasks$delta <- tasks$c / sqrt(tasks$n)
  tasks[order(tasks$c_index, tasks$n_index), ]
}

contiguous_seed <- function(c_value, n, replicate_id) {
  n_index <- match(n, CONTIGUOUS_SAMPLE_SIZES)
  if (is.na(n_index)) stop("Unknown sample size.")
  if (c_value == 0) {
    deterministic_seed("null", 1L, n_index, replicate_id)
  } else {
    c_index_positive <- match(c_value, CONTIGUOUS_C_GRID[CONTIGUOUS_C_GRID > 0])
    if (is.na(c_index_positive)) stop("Unknown positive c value.")
    deterministic_seed("location", c_index_positive, n_index, replicate_id)
  }
}

contiguous_method_seed <- function(dataset_seed, method) {
  comparison_method_seed(dataset_seed, method)
}

dataset_fingerprint <- function(X) {
  n <- nrow(X)
  weights <- seq_len(n) / n
  sum(X[, 1L] * weights + X[, 2L] * rev(weights))
}

generate_contiguous_location <- function(n, c_value) {
  delta <- c_value / sqrt(n)
  generate_location(n, delta)
}

safe_result <- function(expression, started = proc.time()[["elapsed"]]) {
  tryCatch(
    {
      value <- force(expression)
      value$error_message <- ""
      value
    },
    error = function(e) list(
      reject = NA, statistic = NA_real_, p_value = NA_real_, score = NA_real_,
      runtime_seconds = unname(proc.time()[["elapsed"]] - started),
      inner_replicates = NA_integer_, tuning = "",
      number_of_nodes = NA_integer_, number_of_significant_regions = NA_integer_,
      error_message = conditionMessage(e)
    )
  )
}

method_row <- function(method, result, replicate_id, seed, fingerprint, n, c_value,
                       delta, calibration_label, source_label) {
  p_value <- if (is.null(result$p_value)) NA_real_ else result$p_value
  reject <- if (method == "Beta-tree") {
    result$reject
  } else if (is.finite(p_value)) {
    p_value <= CONTIGUOUS_ALPHA
  } else {
    NA
  }
  data.frame(
    replicate = replicate_id,
    seed = seed,
    method_seed = if (method == "KSD") contiguous_method_seed(seed, "KSD") else NA_integer_,
    dataset_fingerprint = fingerprint,
    n = n,
    c = c_value,
    delta = delta,
    alpha = CONTIGUOUS_ALPHA,
    method = method,
    reject = reject,
    p_value = p_value,
    statistic = if (is.null(result$statistic)) NA_real_ else result$statistic,
    beta_tree_score = if (is.null(result$score)) NA_real_ else result$score,
    runtime_seconds = result$runtime_seconds,
    inner_calibration_replicates = if (is.null(result$inner_replicates)) NA_integer_ else result$inner_replicates,
    tuning = if (is.null(result$tuning)) "Existing weighted-Bonferroni Beta-tree procedure" else result$tuning,
    calibration_label = calibration_label,
    number_of_tree_nodes = if (is.null(result$number_of_nodes)) NA_integer_ else result$number_of_nodes,
    number_of_significant_regions = if (is.null(result$number_of_significant_regions)) NA_integer_ else result$number_of_significant_regions,
    result_source = source_label,
    error_message = if (is.null(result$error_message)) "" else result$error_message,
    stringsAsFactors = FALSE
  )
}

simulate_contiguous_replicate <- function(replicate_id, n, c_value, calibration, nboot) {
  delta <- c_value / sqrt(n)
  seed <- contiguous_seed(c_value, n, replicate_id)
  set.seed(seed)
  X <- generate_contiguous_location(n, c_value)
  fingerprint <- dataset_fingerprint(X)

  beta_started <- proc.time()[["elapsed"]]
  beta <- safe_result(run_beta_tree(X, CONTIGUOUS_ALPHA), beta_started)
  projection <- safe_result(run_projection_cvm(X, calibration))
  ksd <- safe_result(run_ksd(
    X, nboot = nboot,
    method_seed = contiguous_method_seed(seed, "KSD")
  ))
  energy <- safe_result(run_energy_fixed(X, calibration))

  rows <- list(
    method_row("Beta-tree", beta, replicate_id, seed, fingerprint, n, c_value,
               delta, "not_applicable", "new_contiguous_simulation"),
    method_row("Projection-CvM", projection, replicate_id, seed, fingerprint, n, c_value,
               delta, CONTIGUOUS_CALIBRATION_LABEL, "new_contiguous_simulation"),
    method_row("KSD", ksd, replicate_id, seed, fingerprint, n, c_value,
               delta, "bootstrap", "new_contiguous_simulation"),
    method_row("Energy", energy, replicate_id, seed, fingerprint, n, c_value,
               delta, CONTIGUOUS_CALIBRATION_LABEL, "new_contiguous_simulation")
  )
  do.call(rbind, rows)
}

standardize_reused_null <- function(previous_raw, B) {
  x <- previous_raw[
    previous_raw$alternative == "null" & previous_raw$alpha == CONTIGUOUS_ALPHA &
      previous_raw$replicate <= B & previous_raw$n %in% CONTIGUOUS_SAMPLE_SIZES,
    , drop = FALSE
  ]
  data.frame(
    replicate = x$replicate,
    seed = x$seed,
    method_seed = x$method_seed,
    dataset_fingerprint = x$dataset_fingerprint,
    n = x$n,
    c = 0,
    delta = 0,
    alpha = x$alpha,
    method = x$method,
    reject = x$reject,
    p_value = x$p_value,
    statistic = x$statistic,
    beta_tree_score = x$beta_tree_score,
    runtime_seconds = x$runtime_seconds,
    inner_calibration_replicates = x$inner_calibration_replicates,
    tuning = x$tuning,
    calibration_label = x$calibration_label,
    number_of_tree_nodes = x$number_of_tree_nodes,
    number_of_significant_regions = x$number_of_significant_regions,
    result_source = "reused_previous_null",
    error_message = x$error_message,
    stringsAsFactors = FALSE
  )
}

load_final_calibration <- function() {
  path <- file.path(
    PROJECT_ROOT, "results", "gof_comparison", "calibration",
    CONTIGUOUS_CALIBRATION_LABEL,
    paste0("null_calibration_", CONTIGUOUS_CALIBRATION_LABEL, ".rds")
  )
  calibration <- readRDS(path)
  counts <- table(calibration$n)
  if (!identical(as.integer(names(counts)), CONTIGUOUS_SAMPLE_SIZES) ||
      any(counts != CONTIGUOUS_CALIBRATION_SIZE)) {
    stop("Existing calibration bank is incompatible.")
  }
  calibration
}

load_previous_comparison <- function() {
  path <- file.path(
    PROJECT_ROOT, "results", "gof_comparison", "raw", "final_B1000",
    "gof_comparison_raw_final_B1000.rds"
  )
  readRDS(path)
}

