# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "pilot_B100"

raw_dir <- file.path(paper_root, "results", "tree_sensitivity", "raw", tag)
summary_dir <- file.path(paper_root, "results", "tree_sensitivity", "summaries", tag)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
raw <- readRDS(file.path(raw_dir, paste0("tree_sensitivity_raw_", tag, ".rds")))

safe_mean <- function(x) if (any(is.finite(x))) mean(x, na.rm = TRUE) else NA_real_
keys <- c("experiment", "null_distribution", "n", "d", "alpha", "tree_variant",
          "threshold_multiplier", "effect", "signal_coordinate_if_applicable")
group_fields <- lapply(raw[keys], function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "<NA>"
  x
})
group_id <- interaction(group_fields, drop = TRUE, lex.order = TRUE)
groups <- split(raw, group_id)

summarize_group <- function(x) {
  valid <- x$error_message == "" & !is.na(x$reject)
  rejected <- valid & x$reject
  p <- if (any(valid)) mean(x$reject[valid]) else NA_real_
  first <- x[1L, keys, drop = FALSE]
  cbind(first, data.frame(
    B = nrow(x), valid_replicates = sum(valid), number_of_failures = sum(!valid),
    rejection_rate = p,
    MCSE = if (is.finite(p)) sqrt(p * (1 - p) / sum(valid)) else NA_real_,
    mean_runtime_seconds = safe_mean(x$runtime_seconds[valid]),
    median_runtime_seconds = if (any(valid)) median(x$runtime_seconds[valid]) else NA_real_,
    mean_number_of_nodes = safe_mean(x$number_of_nodes[valid]),
    mean_number_of_tested_nodes = safe_mean(x$number_of_tested_nodes[valid]),
    mean_number_of_leaves = safe_mean(x$number_of_leaves[valid]),
    mean_maximum_depth = safe_mean(x$maximum_depth[valid]),
    split_coordinates_used = paste(sort(unique(x$split_coordinates_used[valid])), collapse = ";"),
    mean_number_significant_regions = safe_mean(x$number_of_significant_regions[valid]),
    mean_number_minimal_regions_conditional_on_rejection =
      safe_mean(x$number_of_minimal_significant_regions[rejected]),
    mean_precision_conditional_on_rejection = safe_mean(x$precision[rejected]),
    mean_recall_conditional_on_rejection = safe_mean(x$recall[rejected]),
    mean_IoU_conditional_on_rejection = safe_mean(x$IoU[rejected]),
    mean_area_Ahat_conditional_on_rejection = safe_mean(x$area_Ahat[rejected]),
    stringsAsFactors = FALSE
  ))
}

summary <- do.call(rbind, lapply(groups, summarize_group))
rownames(summary) <- NULL
summary <- summary[order(summary$experiment, summary$n, summary$effect,
                         summary$signal_coordinate_if_applicable,
                         summary$threshold_multiplier, summary$tree_variant,
                         na.last = TRUE), ]

contrast_keys <- c("experiment", "null_distribution", "n", "d", "alpha",
                   "threshold_multiplier", "effect", "signal_coordinate_if_applicable")
full <- summary[summary$tree_variant == "full" & summary$experiment != "hd_depth", ]
leaves <- summary[summary$tree_variant == "leaves_only", ]
contrasts <- merge(full, leaves, by = contrast_keys, suffixes = c("_full", "_leaves"))
contrasts$power_full_minus_leaves <- contrasts$rejection_rate_full - contrasts$rejection_rate_leaves
contrasts$IoU_full_minus_leaves <- contrasts$mean_IoU_conditional_on_rejection_full -
  contrasts$mean_IoU_conditional_on_rejection_leaves
contrasts$recall_full_minus_leaves <- contrasts$mean_recall_conditional_on_rejection_full -
  contrasts$mean_recall_conditional_on_rejection_leaves
contrasts$precision_full_minus_leaves <- contrasts$mean_precision_conditional_on_rejection_full -
  contrasts$mean_precision_conditional_on_rejection_leaves

write.csv(summary, file.path(summary_dir, paste0("aggregated_results_", tag, ".csv")),
          row.names = FALSE, na = "")
saveRDS(summary, file.path(summary_dir, paste0("aggregated_results_", tag, ".rds")))
write.csv(contrasts, file.path(summary_dir, paste0("full_minus_leaves_", tag, ".csv")),
          row.names = FALSE, na = "")

size <- summary[summary$experiment == "null_size", ]
global <- summary[summary$experiment == "global_multimodal", ]
localized <- summary[summary$experiment == "localized", ]
hd <- summary[summary$experiment == "hd_depth", ]
write.csv(size, file.path(summary_dir, paste0("size_tree_complexity_", tag, ".csv")),
          row.names = FALSE, na = "")
write.csv(global, file.path(summary_dir, paste0("global_power_", tag, ".csv")),
          row.names = FALSE, na = "")
write.csv(localized, file.path(summary_dir, paste0("localized_results_", tag, ".csv")),
          row.names = FALSE, na = "")
write.csv(hd, file.path(summary_dir, paste0("high_dimensional_depth_", tag, ".csv")),
          row.names = FALSE, na = "")
write.csv(raw[raw$error_message != "", ],
          file.path(summary_dir, paste0("failed_runs_", tag, ".csv")),
          row.names = FALSE, na = "")

fmt <- function(x, digits = 3L) ifelse(is.na(x), "NA", formatC(x, digits = digits, format = "f"))
md_table <- function(x, columns, labels = columns, digits = 3L) {
  x <- x[, columns, drop = FALSE]
  for (j in seq_along(x)) if (is.numeric(x[[j]])) x[[j]] <- fmt(x[[j]], digits)
  names(x) <- labels
  lines <- c(
    paste0("| ", paste(names(x), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(x)), collapse = " | "), " |")
  )
  body <- apply(x, 1L, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  c(lines, body)
}

run_label <- if (grepl("^final", tag)) "final study" else "pilot"
launch_note <- if (grepl("^final", tag)) {
  "This is the completed B=1000 final grid."
} else {
  "The final B=1000 grid has not been launched."
}
pilot_lines <- c(
  paste0("# Tree-construction sensitivity: ", tag), "",
  paste0("This report summarizes the paired B=", unique(summary$B), " ",
         run_label, ". ", launch_note), "",
  "## Empirical size and tree complexity", "",
  md_table(size,
           c("n", "tree_variant", "threshold_multiplier", "rejection_rate", "MCSE",
             "mean_number_of_nodes", "mean_number_of_tested_nodes",
             "mean_number_of_leaves", "mean_maximum_depth", "median_runtime_seconds"),
           c("n", "variant", "c", "size", "MCSE", "nodes", "tested", "leaves",
             "depth", "median sec")), "",
  "## Moment-matched multimodal power", "",
  md_table(global,
           c("n", "effect", "tree_variant", "threshold_multiplier", "rejection_rate",
             "MCSE", "mean_number_of_nodes", "mean_maximum_depth",
             "median_runtime_seconds"),
           c("n", "a", "variant", "c", "power", "MCSE", "nodes", "depth", "median sec")), "",
  "## Localized detection and localization", "",
  md_table(localized,
           c("n", "effect", "tree_variant", "threshold_multiplier", "rejection_rate",
             "MCSE", "mean_precision_conditional_on_rejection",
             "mean_recall_conditional_on_rejection", "mean_IoU_conditional_on_rejection",
             "mean_area_Ahat_conditional_on_rejection"),
           c("n", "epsilon", "variant", "c", "detection", "MCSE", "precision (rej)",
             "recall (rej)", "IoU (rej)", "area (rej)")), "",
  "## Targeted d=10 depth check", "",
  md_table(hd,
           c("signal_coordinate_if_applicable", "threshold_multiplier", "rejection_rate",
             "MCSE", "mean_number_of_nodes", "mean_maximum_depth", "split_coordinates_used",
             "median_runtime_seconds"),
           c("coordinate", "c", "power", "MCSE", "nodes", "depth", "split coordinates",
             "median sec")), "",
  "## Validation status", "",
  paste0("- Failures: ", sum(summary$number_of_failures), "."),
  "- Full-tree c=4 was separately verified to reproduce the existing implementation exactly.",
  "- Leaf-only local levels are recalibrated over leaves and sum to alpha.",
  "- The root is excluded from both testing collections.",
  "- Pruned-tree support was not found in the repository and was not implemented.",
  "- All datasets are paired across tree variants and thresholds by a documented deterministic seed.",
  ""
)
writeLines(pilot_lines, file.path(summary_dir, paste0("pilot_report_", tag, ".md")))
message("Wrote summaries to ", summary_dir)

