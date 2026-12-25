# SPDX-License-Identifier: AGPL-3.0-only
# Utilities for the corrected-alpha Monte Carlo sensitivity study.
# All core Beta-tree construction is sourced unchanged from the project root.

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
          file.exists(file.path(candidate, "mc_example.R"))) return(candidate)
      parent <- dirname(candidate)
      if (identical(parent, candidate)) break
      candidate <- parent
    }
  }
  stop("Could not locate the project root.")
}

PROJECT_ROOT <- find_project_root()
STUDY_ROOT <- file.path(PROJECT_ROOT, "simulation_mc_sensitivity_corrected_alpha")
RESULTS_DIR <- file.path(STUDY_ROOT, "results")
PREVIOUS_STUDY_ROOT <- file.path(PROJECT_ROOT, "simulation_mc_sensitivity")
PREVIOUS_RESULTS_DIR <- file.path(PREVIOUS_STUDY_ROOT, "results")

source(file.path(PROJECT_ROOT, "beta_tree_functions.R"), local = FALSE)

load_existing_beta_sampler <- function(path = file.path(PROJECT_ROOT, "mc_example.R")) {
  expressions <- parse(path, keep.source = TRUE)
  is_sampler <- vapply(expressions, function(expr) {
    is.call(expr) && identical(as.character(expr[[1L]]), "<-") &&
      identical(as.character(expr[[2L]]), "beta_sampler")
  }, logical(1L))
  if (sum(is_sampler) != 1L) stop("Expected exactly one beta_sampler definition.")
  sampler_env <- new.env(parent = globalenv())
  eval(expressions[[which(is_sampler)]], envir = sampler_env)
  sampler_env$beta_sampler
}

beta_sampler <- load_existing_beta_sampler()

N_OBS <- 2000L
GLOBAL_ALPHA <- 0.10
BETA_TREE_FAMILY_ALPHA <- GLOBAL_ALPHA / 2
CP_FAMILY_ALPHA <- GLOBAL_ALPHA / 2
GUARANTEED_GLOBAL_BOUND <- BETA_TREE_FAMILY_ALPHA + CP_FAMILY_ALPHA
M_GRID <- c(2000L, 10000L, 20000L, 50000L, 100000L)
RATIO_GRID <- M_GRID / N_OBS
BASE_MC_SIZE <- 10000L
BUDGET_TOLERANCE <- 1e-12

# Parameter order in mc_example.R: alpha1, alpha2, beta1, beta2, mu, sigma.
PARAM_BETA2_3 <- c(5, 1, 10, 3, 0, 0.8)
PARAM_BETA2_38 <- c(5, 1, 10, 3.8, 0, 0.8)

CONDITIONS <- list(
  type_I = list(
    data_params = PARAM_BETA2_3,
    reference_params = PARAM_BETA2_3,
    data_model = "beta2=3",
    reference_model = "beta2=3"
  ),
  power = list(
    data_params = PARAM_BETA2_3,
    reference_params = PARAM_BETA2_38,
    data_model = "beta2=3",
    reference_model = "beta2=3.8"
  )
)

data_seed <- function(replicate_id) as.integer(replicate_id)
mc_base_seed <- function(replicate_id) as.integer(100000L + replicate_id)
mc_extension_seed <- function(replicate_id, segment_id) {
  as.integer(1000000L + 100000L * segment_id + replicate_id)
}

build_corrected_histogram <- function(X) {
  BuildHist(
    X,
    alpha = BETA_TREE_FAMILY_ALPHA,
    method = "weighted_bonferroni"
  )
}

build_previous_histogram <- function(X) {
  BuildHist(X, alpha = GLOBAL_ALPHA, method = "weighted_bonferroni")
}

rectangle_levels <- function(histogram) {
  d <- (ncol(histogram) - 6L) / 2L
  as.numeric(histogram[, 2L * d + 6L])
}

check_family_budgets <- function(histogram, tolerance = BUDGET_TOLERANCE) {
  beta_levels <- rectangle_levels(histogram)
  cp_levels <- beta_levels
  beta_sum <- sum(beta_levels)
  cp_sum <- sum(cp_levels)
  combined <- beta_sum + cp_sum
  checks <- c(
    beta_tree_sum_0.05 = abs(beta_sum - BETA_TREE_FAMILY_ALPHA) <= tolerance,
    cp_sum_0.05 = abs(cp_sum - CP_FAMILY_ALPHA) <= tolerance,
    combined_sum_0.10 = abs(combined - GLOBAL_ALPHA) <= tolerance,
    identical_rectangle_levels = identical(beta_levels, cp_levels)
  )
  list(
    beta_levels = beta_levels,
    cp_levels = cp_levels,
    beta_sum = beta_sum,
    cp_sum = cp_sum,
    combined = combined,
    checks = checks
  )
}

# Preserve the previous study's exact nested sample construction and seeds.
make_nested_mc_pool <- function(params, replicate_id) {
  base_seed <- mc_base_seed(replicate_id)
  base_start <- proc.time()[["elapsed"]]
  pool <- beta_sampler(BASE_MC_SIZE, params, seed = base_seed)
  base_seconds <- proc.time()[["elapsed"]] - base_start

  extension_sizes <- c(10000L, 30000L, 50000L)
  extension_times <- numeric(length(extension_sizes))
  for (j in seq_along(extension_sizes)) {
    segment_start <- proc.time()[["elapsed"]]
    segment <- beta_sampler(
      extension_sizes[[j]], params,
      seed = mc_extension_seed(replicate_id, j)
    )
    extension_times[[j]] <- proc.time()[["elapsed"]] - segment_start
    pool <- rbind(pool, segment)
  }

  small_start <- proc.time()[["elapsed"]]
  invisible(beta_sampler(2000L, params, seed = base_seed))
  small_seconds <- proc.time()[["elapsed"]] - small_start

  sampling_seconds <- c(
    small_seconds,
    base_seconds,
    base_seconds + extension_times[[1L]],
    base_seconds + sum(extension_times[1:2]),
    base_seconds + sum(extension_times)
  )
  stopifnot(nrow(pool) == max(M_GRID))
  list(
    samples = pool,
    sampling_seconds = sampling_seconds,
    base_seed = base_seed,
    extension_seeds = vapply(seq_along(extension_sizes), function(j) {
      mc_extension_seed(replicate_id, j)
    }, integer(1L))
  )
}

# Same preorder as SelectNodes(); this changes only computational efficiency.
count_tree_nodes <- function(node, samples, indices) {
  counts <- length(indices)
  if (!node$leaf) {
    split_dimension <- (node$depth %% ncol(samples)) + 1L
    split_value <- node$leftchild$up[[split_dimension]]
    values <- samples[indices, split_dimension]
    left_indices <- indices[values <= split_value]
    right_indices <- indices[values >= split_value]
    counts <- c(
      counts,
      count_tree_nodes(node$leftchild, samples, left_indices),
      count_tree_nodes(node$rightchild, samples, right_indices)
    )
  }
  counts
}

evaluate_mc_gof <- function(histogram, mc_samples, m, cp_levels = rectangle_levels(histogram)) {
  d <- ncol(mc_samples)
  successes <- count_tree_nodes(
    attr(histogram, "kdtree"), mc_samples, seq_len(m)
  )
  if (length(successes) != nrow(histogram)) stop("Tree count length mismatch.")
  if (length(cp_levels) != nrow(histogram)) stop("CP level length mismatch.")

  mc_lower <- qbeta(cp_levels / 2, successes, m - successes + 1)
  mc_upper <- qbeta(1 - cp_levels / 2, successes + 1, m - successes)
  data_lower <- as.numeric(histogram[, 2L * d + 2L])
  data_upper <- as.numeric(histogram[, 2L * d + 3L])
  intersects <- !(data_upper < mc_lower | mc_upper < data_lower)
  fraction_accepted <- sum(intersects) / nrow(histogram)
  list(
    fraction_accepted = fraction_accepted,
    rejected = fraction_accepted < 1,
    successes = successes,
    data_lower = data_lower,
    data_upper = data_upper,
    mc_lower = mc_lower,
    mc_upper = mc_upper,
    intersects = intersects
  )
}

parameter_columns <- function(prefix, params) {
  out <- as.list(params)
  names(out) <- paste0(prefix, c(
    "alpha1", "alpha2", "beta1", "beta2", "mu", "sigma"
  ))
  out
}

hash_file <- function(path) unname(tools::md5sum(path))

