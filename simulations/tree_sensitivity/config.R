# SPDX-License-Identifier: AGPL-3.0-only
TS_ALPHA <- 0.05
TS_SAMPLE_SIZES <- c(500L, 1000L)
TS_TREE_VARIANTS <- c("full", "leaves_only")
TS_THRESHOLD_MULTIPLIERS <- c(2, 4, 8)
TS_GLOBAL_EFFECTS <- c(0.70, 0.85)
TS_LOCALIZED_EFFECTS <- c(0.04, 0.08)
TS_LOCALIZED_RECTANGLE <- c(xmin = 0.65, xmax = 0.85,
                            ymin = 0.65, ymax = 0.85)
TS_HD_N <- 1000L
TS_HD_D <- 10L
TS_HD_DELTA <- 0.20
TS_HD_COORDINATES <- c(1L, 5L, 10L)

tree_sensitivity_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  if (length(file_arg)) {
    return(normalizePath(file.path(dirname(sub("^--file=", "", file_arg[[1L]])),
                                   "..", ".."), mustWork = TRUE))
  }
  normalizePath(file.path(getwd(), "Clean code paper"), mustWork = TRUE)
}

