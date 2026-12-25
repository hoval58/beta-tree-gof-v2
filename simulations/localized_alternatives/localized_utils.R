# SPDX-License-Identifier: AGPL-3.0-only
# Data generation, deterministic seeds, and exact rectangle-union geometry.

validate_rectangle <- function(rectangle) {
  needed <- c("xmin", "xmax", "ymin", "ymax")
  if (is.data.frame(rectangle)) rectangle <- unlist(rectangle[1L, needed])
  if (is.null(names(rectangle)) || !all(needed %in% names(rectangle))) {
    stop("A rectangle must have named xmin, xmax, ymin, and ymax entries.")
  }
  rectangle <- as.numeric(rectangle[needed])
  names(rectangle) <- needed
  if (any(!is.finite(rectangle)) || rectangle[["xmin"]] >= rectangle[["xmax"]] ||
      rectangle[["ymin"]] >= rectangle[["ymax"]]) {
    stop("Rectangle bounds must be finite and strictly ordered.")
  }
  rectangle
}

region_row_to_rectangle <- function(region_row) {
  validate_rectangle(c(
    xmin = region_row$A_xmin, xmax = region_row$A_xmax,
    ymin = region_row$A_ymin, ymax = region_row$A_ymax
  ))
}

generate_uniform_null <- function(n) {
  matrix(stats::runif(2L * n), ncol = 2L,
         dimnames = list(NULL, c("x", "y")))
}

generate_localized_mixture <- function(n, epsilon, rectangle) {
  if (length(n) != 1L || n < 1L || n != as.integer(n)) stop("n must be positive.")
  if (length(epsilon) != 1L || !is.finite(epsilon) || epsilon < 0 || epsilon > 1) {
    stop("epsilon must lie in [0, 1].")
  }
  rectangle <- validate_rectangle(rectangle)
  if (rectangle[["xmin"]] < 0 || rectangle[["xmax"]] > 1 ||
      rectangle[["ymin"]] < 0 || rectangle[["ymax"]] > 1) {
    stop("The affected rectangle must be contained in [0,1]^2.")
  }

  # Special casing epsilon=0 makes the generator exactly identical, for the
  # same seed, to the null generator above.
  if (epsilon == 0) {
    X <- generate_uniform_null(n)
    attr(X, "localized_component") <- rep(FALSE, n)
    return(X)
  }

  localized <- stats::rbinom(n, size = 1L, prob = epsilon) == 1L
  X <- generate_uniform_null(n)
  m <- sum(localized)
  if (m > 0L) {
    X[localized, 1L] <- stats::runif(m, rectangle[["xmin"]], rectangle[["xmax"]])
    X[localized, 2L] <- stats::runif(m, rectangle[["ymin"]], rectangle[["ymax"]])
  }
  attr(X, "localized_component") <- localized
  X
}

deterministic_localized_seed <- function(n, epsilon, region_label, replicate, study) {
  key <- sprintf("%s|%s|%d|%.12f|%d", study, region_label, n, epsilon, replicate)
  bytes <- utf8ToInt(key)
  hash <- 104729
  for (value in bytes) hash <- (hash * 131 + value) %% 2147483646
  as.integer(hash + 1)
}

as_rectangle_matrix <- function(rectangles) {
  if (is.null(rectangles) || length(rectangles) == 0L) {
    return(matrix(numeric(), nrow = 0L, ncol = 4L,
                  dimnames = list(NULL, c("xmin", "ymin", "xmax", "ymax"))))
  }
  rectangles <- as.matrix(rectangles)
  if (ncol(rectangles) != 4L) stop("Rectangle matrix must have four columns.")
  storage.mode(rectangles) <- "double"
  colnames(rectangles) <- c("xmin", "ymin", "xmax", "ymax")
  rectangles
}

clip_rectangles <- function(rectangles, window = c(xmin = 0, ymin = 0, xmax = 1, ymax = 1)) {
  rectangles <- as_rectangle_matrix(rectangles)
  if (!nrow(rectangles)) return(rectangles)
  window <- as.numeric(window[c("xmin", "ymin", "xmax", "ymax")])
  rectangles[, "xmin"] <- pmax(rectangles[, "xmin"], window[[1L]])
  rectangles[, "ymin"] <- pmax(rectangles[, "ymin"], window[[2L]])
  rectangles[, "xmax"] <- pmin(rectangles[, "xmax"], window[[3L]])
  rectangles[, "ymax"] <- pmin(rectangles[, "ymax"], window[[4L]])
  rectangles[rectangles[, "xmax"] > rectangles[, "xmin"] &
               rectangles[, "ymax"] > rectangles[, "ymin"], , drop = FALSE]
}

interval_union_length <- function(intervals) {
  if (!nrow(intervals)) return(0)
  intervals <- intervals[order(intervals[, 1L], intervals[, 2L]), , drop = FALSE]
  total <- 0
  left <- intervals[1L, 1L]
  right <- intervals[1L, 2L]
  if (nrow(intervals) > 1L) {
    for (i in 2:nrow(intervals)) {
      if (intervals[i, 1L] <= right) {
        right <- max(right, intervals[i, 2L])
      } else {
        total <- total + right - left
        left <- intervals[i, 1L]
        right <- intervals[i, 2L]
      }
    }
  }
  total + right - left
}

# Exact Lebesgue area by an x-coordinate sweep.  Within every elementary
# x-slab, the active rectangles are constant and their y-interval union is exact.
rectangle_union_area <- function(rectangles) {
  rectangles <- as_rectangle_matrix(rectangles)
  rectangles <- rectangles[
    is.finite(rowSums(rectangles)) & rectangles[, "xmax"] > rectangles[, "xmin"] &
      rectangles[, "ymax"] > rectangles[, "ymin"], , drop = FALSE
  ]
  if (!nrow(rectangles)) return(0)
  x_breaks <- sort(unique(c(rectangles[, "xmin"], rectangles[, "xmax"])))
  area <- 0
  for (i in seq_len(length(x_breaks) - 1L)) {
    left <- x_breaks[[i]]
    right <- x_breaks[[i + 1L]]
    middle <- (left + right) / 2
    active <- rectangles[, "xmin"] < middle & rectangles[, "xmax"] > middle
    if (any(active)) {
      area <- area + (right - left) * interval_union_length(
        rectangles[active, c("ymin", "ymax"), drop = FALSE]
      )
    }
  }
  as.numeric(area)
}

intersect_rectangles_with <- function(rectangles, target) {
  target <- validate_rectangle(target)
  clip_rectangles(
    rectangles,
    c(xmin = target[["xmin"]], ymin = target[["ymin"]],
      xmax = target[["xmax"]], ymax = target[["ymax"]])
  )
}

localization_metrics <- function(rectangles, target) {
  target <- validate_rectangle(target)
  rectangles <- clip_rectangles(rectangles)
  area_A <- (target[["xmax"]] - target[["xmin"]]) *
    (target[["ymax"]] - target[["ymin"]])
  area_Ahat <- rectangle_union_area(rectangles)
  intersection_area <- rectangle_union_area(intersect_rectangles_with(rectangles, target))
  union_area <- area_A + area_Ahat - intersection_area
  precision <- if (area_Ahat > 0) intersection_area / area_Ahat else NA_real_
  recall <- intersection_area / area_A
  IoU <- intersection_area / union_area
  values <- c(
    area_Ahat = area_Ahat, intersection_area = intersection_area,
    precision = precision, recall = recall, IoU = IoU
  )
  finite_metrics <- values[c("recall", "IoU")]
  if (any(finite_metrics < -1e-12 | finite_metrics > 1 + 1e-12) ||
      (!is.na(precision) && (precision < -1e-12 || precision > 1 + 1e-12))) {
    stop("Invalid localization metric outside [0,1].")
  }
  values
}
