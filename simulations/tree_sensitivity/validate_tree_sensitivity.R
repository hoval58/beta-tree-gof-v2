# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)

source(file.path(paper_root, "beta_tree_functions.R"))
source(file.path(paper_root, "simulations", "localized_alternatives", "localized_utils.R"))
source(file.path(paper_root, "simulations", "localized_alternatives", "beta_tree_adapter.R"))
source(file.path(script_dir, "tree_sensitivity_adapter.R"))

check <- function(condition, message) {
  if (!isTRUE(condition)) stop(message, call. = FALSE)
  message("PASS: ", message)
}

set.seed(20261101)
X500 <- matrix(rnorm(1000L), ncol = 2L)
legacy <- BuildHist(X500, alpha = 0.05, method = "weighted_bonferroni")
current <- build_sensitivity_histogram(
  X500, alpha = 0.05, tree_variant = "full", min_node_multiplier = 4
)
d <- ncol(X500)
legacy_map <- cbind(
  legacy[, seq_len(2L * d), drop = FALSE],
  mass_hat = legacy[, 2L * d + 1L],
  lower_mass = legacy[, 2L * d + 2L],
  upper_mass = legacy[, 2L * d + 3L],
  ndat = legacy[, 2L * d + 4L], depth = legacy[, 2L * d + 5L],
  local_alpha = legacy[, 2L * d + 6L]
)
current_map <- cbind(
  as.matrix(current[, c(paste0("low_", seq_len(d)), paste0("up_", seq_len(d)))]),
  mass_hat = current$mass_hat, lower_mass = current$lower_mass,
  upper_mass = current$upper_mass, ndat = current$ndat,
  depth = current$depth, local_alpha = current$local_alpha
)
check(isTRUE(all.equal(legacy_map, current_map, tolerance = 0,
                       check.attributes = FALSE)),
      "threshold=4/full tree exactly reproduces the existing node table and intervals")

legacy_probs <- apply(legacy, 1L, function(row) {
  lo <- row[seq_len(d)]; hi <- row[d + seq_len(d)]
  lo[is.na(lo)] <- -Inf; hi[is.na(hi)] <- Inf
  prod(pnorm(hi) - pnorm(lo))
})
legacy_accepted <- legacy[, 2L * d + 2L] <= legacy_probs &
  legacy_probs <= legacy[, 2L * d + 3L]
fit <- evaluate_sensitivity_tree(X500, "normal", 0.05, "full", 4)
check(identical(any(!legacy_accepted), fit$reject),
      "full-tree threshold=4 rejection matches the existing implementation")
check(isTRUE(all.equal(mean(legacy_accepted), fit$beta_tree_score, tolerance = 0)),
      "full-tree threshold=4 legacy score matches the existing implementation")
check(!current$tested[[1L]] && all(current$tested[-1L]),
      "the root is excluded and every non-root full-tree node is tested")

leaves <- build_sensitivity_histogram(X500, 0.05, "leaves_only", 4)
check(identical(leaves$tested, leaves$is_leaf & leaves$depth > 0L),
      "leaves-only contains exactly terminal non-root nodes")
check(abs(attr(current, "allocated_alpha") - 0.05) < 1e-14 &&
        abs(attr(leaves, "allocated_alpha") - 0.05) < 1e-14,
      "weighted Bonferroni local levels sum to alpha in both variants")

depths <- vapply(c(2, 4, 8), function(multiplier) {
  max(build_sensitivity_histogram(X500, 0.05, "full", multiplier)$depth)
}, integer(1))
check(depths[[1L]] >= depths[[2L]] && depths[[2L]] >= depths[[3L]],
      "maximum depth is monotone as threshold changes 2 -> 4 -> 8")
check(nrow(current) == 63L && max(current$depth) == 5L,
      "n=500 threshold=4 reproduces 63 nodes and maximum depth 5")

set.seed(20261102)
X1000d10 <- matrix(rnorm(10000L), ncol = 10L)
tree1000 <- build_sensitivity_histogram(X1000d10, 0.05, "full", 4)
check(nrow(tree1000) == 127L && max(tree1000$depth) == 6L,
      "n=1000 threshold=4 reproduces 127 nodes and maximum depth 6")
fit1000 <- evaluate_sensitivity_tree(X1000d10, "normal", 0.05, "full", 4)
check(identical(fit1000$split_coordinates, 1:6),
      "depth-6 d=10 tree actually splits coordinates 1 through 6")

set.seed(20261103)
Xloc <- matrix(runif(1000L), ncol = 2L)
loc <- evaluate_localized_sensitivity(Xloc, 0.05, "full", 4)
target <- c(xmin = 0.65, xmax = 0.85, ymin = 0.65, ymax = 0.85)
metrics <- localization_metrics(loc$minimal_significant_rectangles, target)
bounded <- metrics[c("precision", "recall", "IoU")]
check(all(is.na(bounded) | (bounded >= 0 & bounded <= 1)),
      "localization metrics remain in [0,1]")

message("All tree-sensitivity implementation checks passed.")
