# SPDX-License-Identifier: AGPL-3.0-only
# Configuration for the Beta-tree dimension, orientation, and ordering study.

DO_SAMPLE_SIZE <- 1000L
DO_ALPHA <- 0.05
DO_DIMENSIONS <- c(2L, 5L, 10L, 20L)
DO_DELTAS <- c(0.10, 0.20, 0.30, 0.40)
DO_PERMUTATION_DIMENSION <- 10L
DO_PERMUTATION_DELTAS <- c(0.10, 0.20)
DO_ROTATION_DELTAS <- 0.20
DO_ROTATION_ANGLES <- c(0, pi / 8, pi / 4)

middle_coordinate <- function(d) as.integer(ceiling(d / 2))

standard_tasks <- function(mode = c("pilot", "null", "main")) {
  mode <- match.arg(mode)
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(...)

  if (mode %in% c("pilot", "null")) {
    for (d in DO_DIMENSIONS) {
      add(
        experiment = "null", orientation = NA_character_,
        signal_position = NA_character_, signal_coordinate = NA_integer_,
        theta_if_applicable = NA_real_, d = d, delta = 0,
        stringsAsFactors = FALSE
      )
    }
  }

  if (mode %in% c("pilot", "main")) {
    for (d in DO_DIMENSIONS) for (delta in DO_DELTAS) {
      add(
        experiment = "orientation", orientation = "axis",
        signal_position = NA_character_, signal_coordinate = 1L,
        theta_if_applicable = 0, d = d, delta = delta,
        stringsAsFactors = FALSE
      )
      add(
        experiment = "orientation", orientation = "diagonal",
        signal_position = NA_character_, signal_coordinate = NA_integer_,
        theta_if_applicable = NA_real_, d = d, delta = delta,
        stringsAsFactors = FALSE
      )

      positions <- if (d == 2L) {
        data.frame(signal_position = c("first", "last"),
                   signal_coordinate = c(1L, 2L))
      } else {
        data.frame(signal_position = c("first", "middle", "last"),
                   signal_coordinate = c(1L, middle_coordinate(d), d))
      }
      for (i in seq_len(nrow(positions))) {
        add(
          experiment = "ordering", orientation = NA_character_,
          signal_position = positions$signal_position[[i]],
          signal_coordinate = positions$signal_coordinate[[i]],
          theta_if_applicable = NA_real_, d = d, delta = delta,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  tasks <- do.call(rbind, rows)
  tasks$configuration_id <- seq_len(nrow(tasks))
  tasks[, c("configuration_id", setdiff(names(tasks), "configuration_id"))]
}

permutation_tasks <- function() {
  data.frame(
    configuration_id = seq_along(DO_PERMUTATION_DELTAS),
    experiment = "permutation", orientation = NA_character_,
    signal_position = NA_character_, signal_coordinate = NA_integer_,
    theta_if_applicable = NA_real_, d = DO_PERMUTATION_DIMENSION,
    delta = DO_PERMUTATION_DELTAS, stringsAsFactors = FALSE
  )
}

rotation_tasks <- function() {
  grid <- expand.grid(
    delta = DO_ROTATION_DELTAS, theta_if_applicable = DO_ROTATION_ANGLES,
    KEEP.OUT.ATTRS = FALSE
  )
  data.frame(
    configuration_id = seq_len(nrow(grid)), experiment = "rotation",
    orientation = sprintf("theta_%s", format(grid$theta_if_applicable, digits = 5)),
    signal_position = NA_character_, signal_coordinate = NA_integer_,
    theta_if_applicable = grid$theta_if_applicable, d = 2L,
    delta = grid$delta, stringsAsFactors = FALSE
  )
}
