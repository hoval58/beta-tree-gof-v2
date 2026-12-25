# SPDX-License-Identifier: AGPL-3.0-only
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "data_generators.R"))

diagnostic_n <- 200000L
checks <- list()

record_check <- function(name, X, target_correlation = NA_real_) {
  data.frame(
    distribution = name,
    mean_1 = mean(X[, 1L]), mean_2 = mean(X[, 2L]),
    variance_1 = var(X[, 1L]), variance_2 = var(X[, 2L]),
    covariance_12 = cov(X[, 1L], X[, 2L]),
    correlation_12 = cor(X[, 1L], X[, 2L]),
    target_correlation = target_correlation
  )
}

set.seed(910001L)
checks[[1L]] <- record_check("Gaussian", generate_null(diagnostic_n), 0)
for (rho in c(0.10, 0.20, 0.30, 0.40)) {
  set.seed(910000L + as.integer(100 * rho))
  checks[[length(checks) + 1L]] <- record_check(
    paste0("rho_", rho), generate_correlation(diagnostic_n, rho), rho
  )
}
for (nu in c(30, 10, 5, 3)) {
  set.seed(920000L + nu)
  checks[[length(checks) + 1L]] <- record_check(
    paste0("t_", nu), generate_heavy_tail(diagnostic_n, nu), 0
  )
}
for (a in c(0.25, 0.50, 0.70, 0.85)) {
  set.seed(930000L + as.integer(100 * a))
  checks[[length(checks) + 1L]] <- record_check(
    paste0("mixture_", a), generate_multimodal(diagnostic_n, a), 0
  )
}

diagnostics <- do.call(rbind, checks)
output_dir <- file.path(dirname(dirname(script_dir)), "results", "global_gof", "summaries")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
write.csv(diagnostics, file.path(output_dir, "generator_validation.csv"), row.names = FALSE)
print(diagnostics, row.names = FALSE, digits = 4)
