# SPDX-License-Identifier: AGPL-3.0-only
# Fixed-null competitor methods for H0: N_2(0, I_2).

projection_directions_2d <- function(number_of_directions = PROJECTION_CVM_DIRECTIONS) {
  if (number_of_directions < 2L) stop("At least two directions are required.")
  angles <- pi * (0:(number_of_directions - 1L)) / number_of_directions
  cbind(cos(angles), sin(angles))
}

univariate_cvm_uniform_statistic <- function(u) {
  n <- length(u)
  u <- sort(u)
  1 / (12 * n) + sum((u - (2 * seq_len(n) - 1) / (2 * n))^2)
}

# Numerical sphere integration of the average-projection CvM statistic of Cui
# (2002). Under the fixed N_2(0,I_2) null, Phi(u'X) is Uniform(0,1) for every
# unit direction u. Directions are fixed across every dataset and alternative.
projection_cvm_statistic <- function(X, number_of_directions = PROJECTION_CVM_DIRECTIONS) {
  X <- as.matrix(X)
  if (ncol(X) != 2L || any(!is.finite(X))) stop("Projection-CvM requires finite n x 2 data.")
  directions <- projection_directions_2d(number_of_directions)
  projected_uniforms <- stats::pnorm(X %*% t(directions))
  mean(apply(projected_uniforms, 2L, univariate_cvm_uniform_statistic))
}

# E||x-Y|| for Y ~ N_2(0,I_2), the mean of a Rice/noncentral-chi random
# variable. expon.scaled=TRUE evaluates exp(-z) I_nu(z) stably.
normal2_expected_distance <- function(radius_squared) {
  z <- pmax(as.numeric(radius_squared), 0) / 4
  sqrt(pi / 2) * ((1 + 2 * z) * besselI(z, nu = 0, expon.scaled = TRUE) +
                    2 * z * besselI(z, nu = 1, expon.scaled = TRUE))
}

# The established one-sample energy GOF statistic specialized to the known
# N_2(0,I_2) null. Unlike energy::mvnorm.e(), this deliberately does not center,
# standardize, or estimate parameters from X.
energy_fixed_normal_statistic <- function(X) {
  X <- as.matrix(X)
  if (ncol(X) != 2L || any(!is.finite(X))) stop("Energy requires finite n x 2 data.")
  n <- nrow(X)
  mean_x_to_null <- mean(normal2_expected_distance(rowSums(X^2)))
  mean_null_to_null <- sqrt(pi)
  mean_within_x <- 2 * sum(stats::dist(X)) / n^2
  n * (2 * mean_x_to_null - mean_null_to_null - mean_within_x)
}

monte_carlo_right_pvalue <- function(statistic, null_statistics) {
  null_statistics <- null_statistics[is.finite(null_statistics)]
  if (!is.finite(statistic) || !length(null_statistics)) return(NA_real_)
  (1 + sum(null_statistics >= statistic)) / (length(null_statistics) + 1)
}

run_projection_cvm <- function(X, calibration) {
  started <- proc.time()[["elapsed"]]
  statistic <- projection_cvm_statistic(X)
  p_value <- monte_carlo_right_pvalue(statistic, calibration$Projection_CvM)
  list(statistic = statistic, p_value = p_value,
       runtime_seconds = unname(proc.time()[["elapsed"]] - started),
       inner_replicates = length(calibration$Projection_CvM),
       tuning = sprintf("%d fixed directions; parametric-null calibration",
                        PROJECTION_CVM_DIRECTIONS))
}

run_energy_fixed <- function(X, calibration) {
  started <- proc.time()[["elapsed"]]
  statistic <- energy_fixed_normal_statistic(X)
  p_value <- monte_carlo_right_pvalue(statistic, calibration$Energy)
  list(statistic = statistic, p_value = p_value,
       runtime_seconds = unname(proc.time()[["elapsed"]] - started),
       inner_replicates = length(calibration$Energy),
       tuning = "analytic N2(0,I2) expectations; parametric-null calibration")
}

standard_normal_score <- function(X) -as.matrix(X)

run_ksd <- function(X, nboot = KSD_BOOTSTRAPS, method_seed) {
  if (!requireNamespace("steinsampling", quietly = TRUE)) {
    stop("The project-local steinsampling package is required.")
  }
  started <- proc.time()[["elapsed"]]
  set.seed(method_seed)
  result <- steinsampling::ksd_u_test(
    X = X, score_function = standard_normal_score,
    boot_method = "multinomial_centered", scaling = NULL,
    nboot = nboot, kernel = "gaussian_rbf", return_raw_boot = FALSE
  )
  list(
    statistic = unname(result$statistic), p_value = unname(result$p.value),
    runtime_seconds = unname(proc.time()[["elapsed"]] - started),
    inner_replicates = nboot,
    tuning = "Gaussian RBF; squared median distance; U-statistic; centered multinomial bootstrap"
  )
}
