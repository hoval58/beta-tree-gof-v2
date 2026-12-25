# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
raw_path <- file.path(paper_root, "results", "tree_sensitivity", "raw", tag,
                      paste0("tree_sensitivity_raw_", tag, ".rds"))
out_dir <- file.path(paper_root, "results", "tree_sensitivity", "validation")
out_path <- file.path(out_dir, "validation_tree_sensitivity_v1.txt")
if (!file.exists(raw_path)) stop("Missing final raw results: ", raw_path)
if (file.exists(out_path)) stop("Refusing to overwrite existing validation report: ", out_path)
raw <- readRDS(raw_path)

messages <- character()
check <- function(condition, message) {
  if (!isTRUE(condition)) stop("VALIDATION FAILED: ", message, call. = FALSE)
  messages <<- c(messages, paste0("PASS: ", message))
}
required <- c(
  "replicate", "seed", "experiment", "null_distribution", "n", "d", "alpha",
  "tree_variant", "threshold_multiplier", "effect",
  "signal_coordinate_if_applicable", "reject", "beta_tree_score",
  "number_of_nodes", "number_of_tested_nodes", "number_of_leaves", "maximum_depth",
  "split_coordinates_used", "allocated_alpha", "number_of_significant_regions",
  "number_of_minimal_significant_regions", "runtime_seconds", "precision", "recall",
  "IoU", "area_Ahat", "error_message"
)
check(all(required %in% names(raw)), "all required raw columns are present")
check(nrow(raw) == 69000L, "the planned final grid contains exactly 69,000 rows")
check(!anyDuplicated(raw[c("replicate", "experiment", "n", "effect",
                           "signal_coordinate_if_applicable", "tree_variant",
                           "threshold_multiplier")]),
      "configuration/replicate identifiers are unique")
group_keys <- c("experiment", "n", "effect", "signal_coordinate_if_applicable",
                "tree_variant", "threshold_multiplier")
key_text <- do.call(paste, c(lapply(raw[group_keys], function(x) {
  x <- as.character(x); x[is.na(x)] <- "<NA>"; x
}), sep = "|"))
group_sizes <- table(key_text)
check(length(group_sizes) == 69L && all(group_sizes == 1000L),
      "all 69 configurations contain B=1000 rows")
check(all(raw$error_message == ""), "the final study contains no failed runs")
check(all(is.finite(raw$runtime_seconds) & raw$runtime_seconds >= 0),
      "every row has a finite nonnegative runtime")
check(all(abs(raw$allocated_alpha - raw$alpha) < 1e-12),
      "every simultaneous allocation sums to alpha")
check(all(raw$number_of_tested_nodes[raw$tree_variant == "leaves_only"] ==
            raw$number_of_leaves[raw$tree_variant == "leaves_only"]),
      "leaves-only tests exactly the terminal nodes")
check(all(raw$number_of_tested_nodes[raw$tree_variant == "full"] ==
            raw$number_of_nodes[raw$tree_variant == "full"] - 1L),
      "full-tree testing includes every non-root node and excludes the root")
localized <- raw$experiment == "localized"
for (metric in c("precision", "recall", "IoU")) {
  values <- raw[[metric]][localized]
  check(all(is.na(values) | (values >= 0 & values <= 1)),
        paste0(metric, " remains in [0,1]"))
}

structure_rows <- unique(raw[, c("n", "d", "threshold_multiplier",
                                 "number_of_nodes", "number_of_leaves",
                                 "maximum_depth", "split_coordinates_used")])
structure_key <- paste(structure_rows$n, structure_rows$d, sep = "|")
for (part in split(structure_rows, structure_key)) {
  part <- part[order(part$threshold_multiplier), ]
  check(all(diff(part$number_of_nodes) <= 0),
        sprintf("node count is monotone for n=%d, d=%d", part$n[[1L]], part$d[[1L]]))
  check(all(diff(part$maximum_depth) <= 0),
        sprintf("maximum depth is monotone for n=%d, d=%d", part$n[[1L]], part$d[[1L]]))
}

expected_structure <- data.frame(
  n = c(500L, 500L, 500L, 1000L, 1000L, 1000L),
  threshold_multiplier = rep(c(2, 4, 8), 2L),
  number_of_nodes = c(127L, 63L, 31L, 255L, 127L, 63L),
  number_of_leaves = c(64L, 32L, 16L, 128L, 64L, 32L),
  maximum_depth = c(6L, 5L, 4L, 7L, 6L, 5L)
)
observed_structure <- unique(raw[raw$d == 2L,
  c("n", "threshold_multiplier", "number_of_nodes", "number_of_leaves", "maximum_depth")])
observed_structure <- observed_structure[order(observed_structure$n,
                                                observed_structure$threshold_multiplier), ]
check(isTRUE(all.equal(observed_structure, expected_structure, check.attributes = FALSE)),
      "two-dimensional node, leaf, and depth counts match the deterministic construction")
hd <- unique(raw[raw$experiment == "hd_depth",
                 c("threshold_multiplier", "number_of_nodes", "number_of_leaves",
                   "maximum_depth", "split_coordinates_used")])
hd <- hd[order(hd$threshold_multiplier), ]
check(identical(hd$maximum_depth, c(7L, 6L, 5L)),
      "d=10 maximum depths are 7, 6, and 5 for c=2,4,8")
check(identical(hd$split_coordinates_used,
                c("1,2,3,4,5,6,7", "1,2,3,4,5,6", "1,2,3,4,5")),
      "d=10 split-coordinate sets are recorded from the implementation")
tracked <- system2("git", c("status", "--short", "--untracked-files=no"),
                   stdout = TRUE, stderr = TRUE)
check(identical(trimws(tracked), "M beta_tree_functions.R"),
      "tracked working-tree status matches the pre-experiment baseline")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
writeLines(c(
  paste0("Tree-sensitivity final validation: ", tag),
  paste0("Validated at: ", Sys.time()), paste0("Rows: ", nrow(raw)), messages,
  "PASS: no original tracked file was modified by this experiment; beta_tree_functions.R",
  "was already modified before this experiment and its tracked status is unchanged."
), out_path)
message("Wrote ", out_path)
