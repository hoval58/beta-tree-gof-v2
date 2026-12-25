# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "localized_utils.R"))
source(file.path(script_dir, "beta_tree_adapter.R"))

assert_close <- function(actual, expected, tolerance = 1e-12, label = "value") {
  if (length(actual) != length(expected) || any(abs(actual - expected) > tolerance)) {
    stop(sprintf("%s: expected %s; got %s", label,
                 paste(expected, collapse = ", "), paste(actual, collapse = ", ")))
  }
}

# Exact areas and overlap handling.
single <- matrix(c(0, 0, 1, 1), nrow = 1L)
overlap <- rbind(c(0, 0, 0.75, 1), c(0.25, 0, 1, 1))
disjoint <- rbind(c(0, 0, 0.25, 0.5), c(0.75, 0.5, 1, 1))
nested <- rbind(c(0, 0, 1, 1), c(0.25, 0.25, 0.75, 0.75))
assert_close(rectangle_union_area(single), 1, label = "single rectangle")
assert_close(rectangle_union_area(overlap), 1, label = "overlapping rectangles")
assert_close(rectangle_union_area(disjoint), 0.25, label = "disjoint rectangles")
assert_close(rectangle_union_area(nested), 1, label = "nested rectangles")

target <- c(xmin = 0.25, xmax = 0.75, ymin = 0.25, ymax = 0.75)
metrics <- localization_metrics(single, target)
assert_close(metrics[["area_Ahat"]], 1, label = "Ahat area")
assert_close(metrics[["intersection_area"]], 0.25, label = "intersection")
assert_close(metrics[["precision"]], 0.25, label = "precision")
assert_close(metrics[["recall"]], 1, label = "recall")
assert_close(metrics[["IoU"]], 0.25, label = "IoU")

# Minimality matches the paper's strict-containment definition.
failing <- rbind(c(0, 0, 1, 1), c(0, 0, 0.5, 1), c(0.5, 0, 1, 1))
minimal <- extract_minimal_significant_rectangles(failing)
if (nrow(minimal) != 2L || any(minimal[, 3L] - minimal[, 1L] != 0.5)) {
  stop("Minimal significant rectangle extraction failed.")
}

# Rectangle definitions and generator behavior.
assert_close(LOCALIZED_REGIONS$area_A, c(0.16, 0.04, 0.01),
             label = "configured region areas")
medium <- region_row_to_rectangle(LOCALIZED_REGIONS[LOCALIZED_REGIONS$region_label == "medium", ])
set.seed(2718)
null_direct <- generate_uniform_null(100L)
set.seed(2718)
null_mixture <- generate_localized_mixture(100L, 0, medium)
if (!identical(unclass(null_direct), unclass(null_mixture))) {
  # Ignore the component-label attribute while requiring identical coordinates.
  if (!identical(as.vector(null_direct), as.vector(null_mixture))) {
    stop("epsilon=0 does not exactly reproduce the null generator.")
  }
}
if (any(null_mixture < 0 | null_mixture > 1)) stop("Null sample left unit square.")
set.seed(31415)
inside <- generate_localized_mixture(1000L, 1, medium)
if (any(inside[, 1L] < medium[["xmin"]] | inside[, 1L] > medium[["xmax"]] |
        inside[, 2L] < medium[["ymin"]] | inside[, 2L] > medium[["ymax"]])) {
  stop("Uniform(A) sample left A.")
}
set.seed(1618)
mixture <- generate_localized_mixture(200000L, 0.2, medium)
observed_fraction <- mean(attr(mixture, "localized_component"))
if (abs(observed_fraction - 0.2) > 5 * sqrt(0.2 * 0.8 / 200000)) {
  stop("Observed mixture fraction is inconsistent with epsilon.")
}

# Adapter rejection and score reproduce beta_tree_gof exactly on a fixed sample.
set.seed(123)
X <- generate_localized_mixture(500L, 0.06, medium)
wrapped <- run_beta_tree_localized(X, LOCALIZED_ALPHA)
core_score <- beta_tree_gof(
  X, uniform_unit_square_probability, params = NULL,
  alpha = LOCALIZED_ALPHA, method = "weighted_bonferroni"
)
assert_close(wrapped$beta_tree_score, core_score, label = "core/wrapper score")
if (!identical(wrapped$reject, core_score < 1)) stop("Core/wrapper rejection mismatch.")
wrapped_metrics <- localization_metrics(wrapped$minimal_significant_rectangles, medium)
if (any(wrapped_metrics[c("precision", "recall", "IoU")] < 0, na.rm = TRUE) ||
    any(wrapped_metrics[c("precision", "recall", "IoU")] > 1, na.rm = TRUE)) {
  stop("Wrapper localization metric outside [0,1].")
}

validation_dir <- file.path(project_dir, "results", "localized_alternatives", "validation")
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c(
  "All localized-alternative validation tests passed.",
  sprintf("Mixture component fraction: %.6f (target 0.2)", observed_fraction),
  "Checked: null support, Uniform(A) support, epsilon=0 identity, region areas,",
  "overlapping/disjoint/nested union areas, localization metrics, minimality,",
  "and exact agreement of the wrapper with beta_tree_gof()."
), file.path(validation_dir, "validation_results.txt"))
message("All localized-alternative validation tests passed.")
