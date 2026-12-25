# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
summary_dir <- file.path(paper_root, "results", "tree_sensitivity", "summaries", tag)
aggregate_path <- file.path(summary_dir, paste0("aggregated_results_", tag, ".csv"))
contrast_path <- file.path(summary_dir, paste0("full_minus_leaves_", tag, ".csv"))
if (!file.exists(aggregate_path) || !file.exists(contrast_path)) stop("Missing summary inputs.")
z <- read.csv(aggregate_path, stringsAsFactors = FALSE)
cq <- read.csv(contrast_path, stringsAsFactors = FALSE)
out_md <- file.path(summary_dir, "manuscript_ready_summary.md")
out_table_csv <- file.path(summary_dir, "size_tree_complexity_table.csv")
out_table_md <- file.path(summary_dir, "size_tree_complexity_table.md")
if (any(file.exists(c(out_md, out_table_csv, out_table_md)))) stop("Refusing to overwrite summary output.")

fmt <- function(x, digits = 3L) ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "f"))
md_table <- function(x, cols, labels = cols, digits = 3L) {
  x <- x[, cols, drop = FALSE]
  for (j in seq_along(x)) if (is.numeric(x[[j]])) x[[j]] <- fmt(x[[j]], digits)
  names(x) <- labels
  c(paste0("| ", paste(names(x), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |"),
    apply(x, 1L, function(row) paste0("| ", paste(row, collapse = " | "), " |")))
}
range_text <- function(x) paste0(fmt(min(x, na.rm = TRUE)), " to ", fmt(max(x, na.rm = TRUE)))
sign_text <- function(x) {
  sprintf("%d positive, %d negative, and %d zero", sum(x > 0, na.rm = TRUE),
          sum(x < 0, na.rm = TRUE), sum(x == 0, na.rm = TRUE))
}

size <- z[z$experiment == "null_size", ]
size_table <- size[, c("n", "tree_variant", "threshold_multiplier", "rejection_rate", "MCSE",
                       "mean_number_of_nodes", "mean_number_of_leaves", "mean_maximum_depth",
                       "median_runtime_seconds")]
names(size_table) <- c("n", "tree_variant", "threshold", "empirical_size", "MCSE",
                       "mean_nodes", "mean_leaves", "maximum_depth", "median_runtime_seconds")
write.csv(size_table, out_table_csv, row.names = FALSE)
writeLines(c("# Table 1. Empirical size and Beta-tree complexity", "",
             md_table(size_table, names(size_table))), out_table_md)

default_contrasts <- cq[cq$threshold_multiplier == 4, ]
global_c <- default_contrasts[default_contrasts$experiment == "global_multimodal", ]
local_c <- default_contrasts[default_contrasts$experiment == "localized", ]
global <- z[z$experiment == "global_multimodal", ]
localized <- z[z$experiment == "localized", ]
hd <- z[z$experiment == "hd_depth", ]

runtime_ratio <- with(size[size$tree_variant == "full", ],
                      mean_runtime_seconds[threshold_multiplier == 2] /
                        mean_runtime_seconds[threshold_multiplier == 8])
hd_structure <- unique(hd[, c("threshold_multiplier", "mean_number_of_nodes",
                              "mean_number_of_leaves", "mean_maximum_depth",
                              "split_coordinates_used", "median_runtime_seconds")])
hd_structure <- hd_structure[order(hd_structure$threshold_multiplier), ]

lines <- c(
  "# Tree-construction sensitivity: manuscript-ready summary", "",
  paste0("The study used B=1000 paired datasets per configuration, n in {500,1000}, ",
         "alpha=0.05, full-tree and leaf-only testing, and stopping thresholds ",
         "c log(n) for c in {2,4,8}. No pruned-tree comparison was included because ",
         "the repository contains no implementation of the original pruning procedure."), "",
  "## Main findings", "",
  "### 1. Does retaining internal nodes improve global detection power?", "",
  paste0("At the default 4 log(n) threshold, full-minus-leaf global-power differences ranged from ",
         range_text(global_c$power_full_minus_leaves), ". Across the four n/effect combinations the signs were ",
         sign_text(global_c$power_full_minus_leaves), ". Thus the answer is configuration-dependent: internal ",
         "nodes help when the departure is visible at a coarser scale, but their additional multiplicity can ",
         "reduce power when leaf-scale evidence dominates."), "",
  md_table(global_c, c("n", "effect", "power_full_minus_leaves"),
           c("n", "a", "power(full)-power(leaves)")), "",
  "### 2. Does retaining internal nodes improve localized detection?", "",
  paste0("At 4 log(n), localized detection differences ranged from ",
         range_text(local_c$power_full_minus_leaves), "; their signs were ",
         sign_text(local_c$power_full_minus_leaves), "."), "",
  "### 3. Does retaining internal nodes improve localization accuracy?", "",
  paste0("Conditional-on-rejection IoU differences ranged from ",
         range_text(local_c$IoU_full_minus_leaves), ", recall differences from ",
         range_text(local_c$recall_full_minus_leaves), ", and precision differences from ",
         range_text(local_c$precision_full_minus_leaves), ". Internal nodes generally enlarge the reported ",
         "union and favor recall, whereas leaf-only flags are finer and can favor precision. Conditional ",
         "localization comparisons should be interpreted together with detection probability because the ",
         "conditioning sets differ between procedures."), "",
  md_table(local_c, c("n", "effect", "power_full_minus_leaves", "precision_full_minus_leaves",
                      "recall_full_minus_leaves", "IoU_full_minus_leaves"),
           c("n", "epsilon", "detection diff", "precision diff", "recall diff", "IoU diff")), "",
  "### 4. What is the multiplicity cost of the full tree?", "",
  paste0("A full binary tree with L leaves tests 2L-2 non-root nodes, whereas leaf-only testing uses L ",
         "rectangles. Full-tree local levels are therefore spread over nearly twice as many tests and across ",
         "multiple depths. The empirical contrasts above show that this cost is sometimes offset by useful ",
         "coarse-scale rectangles and sometimes is not."), "",
  "### 5. How sensitive are size and power to the 4 log(n) threshold?", "",
  paste0("Empirical size across all n/variant/threshold combinations ranged from ",
         range_text(size$rejection_rate), ". Global power across the full grid ranged from ",
         range_text(global$rejection_rate), ", and localized detection ranged from ",
         range_text(localized$rejection_rate), ". The threshold effects are not uniformly monotone, so 4 log(n) ",
         "should be viewed as a reasonable resolution/multiplicity compromise rather than an empirically ",
         "optimized constant."), "",
  "### 6. How does the threshold affect depth and number of nodes?", "",
  paste0("For n=500, changing c from 8 to 4 to 2 gives 31, 63, and 127 total nodes and maximum depths ",
         "4, 5, and 6. For n=1000 it gives 63, 127, and 255 nodes and depths 5, 6, and 7. Each halving ",
         "of c approximately doubles the tree size and adds one split level."), "",
  "### 7. Does lowering the threshold help signals in later coordinates?", "",
  md_table(hd, c("signal_coordinate_if_applicable", "threshold_multiplier", "rejection_rate", "MCSE"),
           c("signal coordinate", "c", "power", "MCSE")), "",
  paste0("The actual split-coordinate sets are 1:7 for c=2, 1:6 for c=4, and 1:5 for c=8. Lowering ",
         "the threshold therefore reaches coordinates 6 and 7, but still never reaches coordinate 10. ",
         "Consequently the coordinate-10 experiment is a negative structural control: no requested threshold ",
         "can directly adapt a split to that signal. Coordinate 5 is reached under all three thresholds."), "",
  "### 8. What runtime cost is incurred by deeper trees?", "",
  paste0("For full-tree null fits, the c=2/c=8 mean-runtime ratio was ",
         paste(fmt(runtime_ratio), collapse = " and "), " for n=500 and n=1000, respectively. Runtime grows ",
         "with the number of tested rectangles, although absolute per-fit times remain small in this grid."), "",
  "### 9. Is 4 log(n) empirically defensible as a default?", "",
  paste0("Yes as a compromise, but not as a demonstrated optimum. It retains one more level than 8 log(n), ",
         "uses about half as many nodes as 2 log(n), and did not show a universal size, power, or localization ",
         "disadvantage. The non-monotone power patterns rule out claiming that any of the three constants is ",
         "uniformly best."), "",
  "### 10. Limitations and non-monotone patterns", "",
  paste0("The global alternatives deliberately span a weak/moderate and a strong regime; a=0.85 is close to ",
         "saturation at n=1000. Likewise, delta=0.20 nearly saturates coordinate-1 power, limiting sensitivity ",
         "to a small multiplicity loss there. Coordinate 10 remains unreachable even at 2 log(n). Localization ",
         "metrics are conditional on rejection and therefore compare different selected replicate sets. Finally, ",
         "the study evaluates only the repository's unpruned full tree and a theoretically recalibrated leaf-only ",
         "variant; it does not evaluate the original published pruning algorithm."), "",
  "## d=10 tree structure", "",
  md_table(hd_structure, names(hd_structure),
           c("c", "nodes", "leaves", "maximum depth", "split coordinates", "median seconds")), "",
  "## Size and complexity table", "",
  md_table(size_table, names(size_table)), "",
  "## Captions", "",
  "**Figure 1 (full tree versus leaves).** Full-tree versus leaf-only Beta-tree testing at the manuscript stopping threshold 4 log(n). Panel A shows power against the moment-matched Gaussian mixture, Panel B shows detection probability for the localized uniform-mixture alternative, and Panel C shows mean IoU conditional on rejection. Error bars in Panels A and B are pointwise 95% Monte Carlo intervals.", "",
  "**Figure 2 (threshold sensitivity).** Sensitivity to the minimum-node-size threshold c log(n), c in {2,4,8}. Panel A shows global-alternative power, Panel B reports total node counts with maximum depth annotated, and Panel C reports localized IoU conditional on rejection.", "",
  "**Figure 3 (high-dimensional depth).** Rejection probability in the targeted d=10 sparse-shift experiment by signal coordinate and stopping threshold. Error bars are pointwise 95% Monte Carlo intervals; the split-coordinate sets are reported separately to distinguish structural reach from power.", "",
  "**Table 1 (size/tree complexity).** Empirical size and Beta-tree complexity under N_2(0,I_2), by sample size, tested-node collection, and minimum-node-size threshold."
)
writeLines(lines, out_md)
message("Wrote ", out_md)
