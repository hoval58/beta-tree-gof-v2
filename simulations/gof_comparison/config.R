# SPDX-License-Identifier: AGPL-3.0-only
# Configuration for the fully specified N_2(0, I_2) GOF comparison.

COMPARISON_SAMPLE_SIZES <- c(250L, 500L, 1000L)
COMPARISON_ALPHA_LEVELS <- c(0.05, 0.10)
PROJECTION_CVM_DIRECTIONS <- 64L
KSD_BOOTSTRAPS <- 1000L
PILOT_NULL_CALIBRATIONS <- 1999L
FINAL_NULL_CALIBRATIONS <- 9999L

comparison_tasks <- function(mode = c("null", "pilot", "full")) {
  mode <- match.arg(mode)
  grid <- simulation_grid()
  grid$grid_index <- seq_len(nrow(grid))
  tasks <- merge(
    grid, data.frame(n = COMPARISON_SAMPLE_SIZES,
                     n_index = seq_along(COMPARISON_SAMPLE_SIZES)),
    by = NULL, sort = FALSE
  )
  if (mode == "null") {
    tasks <- tasks[tasks$alternative == "null", ]
  } else if (mode == "pilot") {
    representative <-
      (tasks$alternative == "null") |
      (tasks$n == 500L & tasks$alternative == "location" & tasks$effect == 0.20) |
      (tasks$n == 500L & tasks$alternative == "correlation" & tasks$effect == 0.20) |
      (tasks$n == 500L & tasks$alternative == "heavy_tail" & tasks$effect == 5) |
      (tasks$n == 500L & tasks$alternative == "multimodality" & tasks$effect == 0.70)
    tasks <- tasks[representative, ]
  }
  tasks[order(tasks$grid_index, tasks$n), ]
}

comparison_calibration_seed <- function(n, calibration_replicate) {
  as.integer(700000000 + match(n, COMPARISON_SAMPLE_SIZES) * 10000000 +
               calibration_replicate)
}

comparison_method_seed <- function(dataset_seed, method) {
  offset <- switch(method, KSD = 600000000L, 0L)
  as.integer((as.double(dataset_seed) + offset) %% 2147483646 + 1)
}
