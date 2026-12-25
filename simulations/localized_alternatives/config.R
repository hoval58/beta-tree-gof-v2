# SPDX-License-Identifier: AGPL-3.0-only
# Configuration for the spatially localized alternative experiment.

LOCALIZED_ALPHA <- 0.05
LOCALIZED_SAMPLE_SIZES <- c(250L, 500L, 1000L)
LOCALIZED_FIXED_EPSILON <- c(0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10)
LOCALIZED_C_VALUES <- c(0.5, 1, 2, 3)

# Define every affected rectangle in this one place.  The primary experiment
# uses A_medium.  All rectangles are interior and centered at (0.75, 0.75).
LOCALIZED_REGIONS <- data.frame(
  region_label = c("large", "medium", "small"),
  A_xmin = c(0.55, 0.65, 0.70),
  A_xmax = c(0.95, 0.85, 0.80),
  A_ymin = c(0.55, 0.65, 0.70),
  A_ymax = c(0.95, 0.85, 0.80),
  stringsAsFactors = FALSE
)
LOCALIZED_REGIONS$area_A <- with(
  LOCALIZED_REGIONS, (A_xmax - A_xmin) * (A_ymax - A_ymin)
)

localized_simulation_grid <- function(study = c("fixed", "region_size", "local_sqrt_n")) {
  study <- match.arg(study)
  if (study == "fixed") {
    grid <- expand.grid(
      n = LOCALIZED_SAMPLE_SIZES,
      epsilon = LOCALIZED_FIXED_EPSILON,
      region_label = "medium",
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    grid$c <- NA_real_
  } else if (study == "region_size") {
    grid <- expand.grid(
      n = LOCALIZED_SAMPLE_SIZES,
      epsilon = LOCALIZED_FIXED_EPSILON,
      region_label = LOCALIZED_REGIONS$region_label,
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    grid$c <- NA_real_
  } else {
    grid <- expand.grid(
      n = LOCALIZED_SAMPLE_SIZES,
      c = LOCALIZED_C_VALUES,
      region_label = "medium",
      KEEP.OUT.ATTRS = FALSE,
      stringsAsFactors = FALSE
    )
    grid$epsilon <- grid$c / sqrt(grid$n)
  }
  grid$study <- study
  merge(grid, LOCALIZED_REGIONS, by = "region_label", sort = FALSE)
}
