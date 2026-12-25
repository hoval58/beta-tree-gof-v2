# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
study_label <- if (length(args) >= 1L) args[[1L]] else "pilot_B100"
run_labels <- if (length(args) >= 2L) args[-1L] else study_label
if (any(!grepl("^[A-Za-z0-9_-]+$", c(study_label, run_labels)))) stop("Invalid label.")

read_run <- function(label) {
  raw_dir <- file.path(project_dir, "results", "dimension_orientation", "raw", label)
  raw_path <- file.path(raw_dir, paste0("dimension_orientation_raw_", label, ".rds"))
  metadata_path <- file.path(raw_dir, paste0("run_metadata_", label, ".rds"))
  if (!file.exists(raw_path) || !file.exists(metadata_path)) stop("Missing completed run: ", label)
  list(raw = readRDS(raw_path), metadata = readRDS(metadata_path))
}
runs <- lapply(run_labels, read_run)
raw <- do.call(rbind, lapply(runs, `[[`, "raw"))
row.names(raw) <- NULL
summary_dir <- file.path(project_dir, "results", "dimension_orientation", "summaries", study_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

as_group_text <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- "<NA>"
  x
}
keys <- c("n", "d", "alpha", "delta", "experiment", "orientation",
          "signal_position", "signal_coordinate", "theta_if_applicable")
group_id <- do.call(paste, c(lapply(raw[keys], as_group_text), sep = "\r"))
groups <- split(seq_len(nrow(raw)), group_id)

summarize_group <- function(index) {
  x <- raw[index, , drop = FALSE]
  valid <- !is.na(x$reject) & !nzchar(x$error_message)
  B_valid <- sum(valid)
  p_hat <- if (B_valid) mean(x$reject[valid]) else NA_real_
  runtimes <- x$runtime_seconds[is.finite(x$runtime_seconds)]
  data.frame(
    x[1L, keys], B = nrow(x), valid_replicates = B_valid,
    rejection_rate = p_hat,
    MCSE = if (B_valid) sqrt(p_hat * (1 - p_hat) / B_valid) else NA_real_,
    mean_runtime = if (length(runtimes)) mean(runtimes) else NA_real_,
    median_runtime = if (length(runtimes)) median(runtimes) else NA_real_,
    runtime_q25 = if (length(runtimes)) unname(stats::quantile(runtimes, 0.25)) else NA_real_,
    runtime_q75 = if (length(runtimes)) unname(stats::quantile(runtimes, 0.75)) else NA_real_,
    mean_tree_nodes = if (B_valid) mean(x$number_of_tree_nodes[valid]) else NA_real_,
    median_tree_nodes = if (B_valid) median(x$number_of_tree_nodes[valid]) else NA_real_,
    mean_maximum_tree_depth = if (B_valid) mean(x$maximum_tree_depth[valid]) else NA_real_,
    median_maximum_tree_depth = if (B_valid) median(x$maximum_tree_depth[valid]) else NA_real_,
    mean_significant_regions = if (B_valid) mean(x$number_of_significant_regions[valid]) else NA_real_,
    number_of_failures = sum(!valid), stringsAsFactors = FALSE
  )
}
summary <- do.call(rbind, lapply(groups, summarize_group))
summary <- summary[order(summary$experiment, summary$d, summary$delta,
                         summary$orientation, summary$signal_coordinate, na.last = TRUE), ]
row.names(summary) <- NULL
utils::write.csv(summary, file.path(summary_dir, "power_runtime_summary.csv"), row.names = FALSE)
saveRDS(summary, file.path(summary_dir, "power_runtime_summary.rds"))

failures <- raw[is.na(raw$reject) | nzchar(raw$error_message), , drop = FALSE]
utils::write.csv(failures, file.path(summary_dir, "failed_runs.csv"), row.names = FALSE)

type1 <- summary[summary$experiment == "null",
                 c("d", "B", "rejection_rate", "MCSE", "median_runtime",
                   "median_tree_nodes", "number_of_failures"), drop = FALSE]
names(type1) <- c("d", "B", "empirical_type1_error", "MCSE", "median_runtime_seconds",
                  "median_number_of_tree_nodes", "number_of_failures")
utils::write.csv(type1, file.path(summary_dir, "type1_error_table.csv"), row.names = FALSE)
writeLines(c(
  "| d | B | Empirical type-I error | MCSE | Median runtime (ms) | Median nodes |",
  "|---:|---:|---:|---:|---:|---:|",
  sprintf("| %d | %d | %.3f | %.4f | %.2f | %.0f |", type1$d, type1$B,
          type1$empirical_type1_error, type1$MCSE,
          1000 * type1$median_runtime_seconds, type1$median_number_of_tree_nodes)
), file.path(summary_dir, "type1_error_table.md"))

complexity_id <- paste(raw$experiment, raw$d, sep = "\r")
complexity_groups <- split(seq_len(nrow(raw)), complexity_id)
complexity <- do.call(rbind, lapply(complexity_groups, function(index) {
  x <- raw[index, , drop = FALSE]
  valid <- !is.na(x$reject) & !nzchar(x$error_message)
  data.frame(
    experiment = x$experiment[[1L]], d = x$d[[1L]], B_rows = nrow(x),
    mean_tree_nodes = mean(x$number_of_tree_nodes[valid]),
    median_tree_nodes = median(x$number_of_tree_nodes[valid]),
    mean_maximum_tree_depth = mean(x$maximum_tree_depth[valid]),
    median_maximum_tree_depth = median(x$maximum_tree_depth[valid]),
    mean_significant_regions = mean(x$number_of_significant_regions[valid]),
    stringsAsFactors = FALSE
  )
}))
row.names(complexity) <- NULL
utils::write.csv(complexity, file.path(summary_dir, "tree_complexity_by_dimension.csv"), row.names = FALSE)

runtime_table <- summary[
  summary$experiment == "null" |
    (summary$experiment == "orientation" & summary$orientation == "axis" & summary$delta == 0.20),
  c("experiment", "orientation", "delta", "d", "B", "mean_runtime",
    "median_runtime", "runtime_q25", "runtime_q75", "number_of_failures"), drop = FALSE
]
runtime_table$mean_runtime_milliseconds <- 1000 * runtime_table$mean_runtime
runtime_table$median_runtime_milliseconds <- 1000 * runtime_table$median_runtime
runtime_table$q25_milliseconds <- 1000 * runtime_table$runtime_q25
runtime_table$q75_milliseconds <- 1000 * runtime_table$runtime_q75
utils::write.csv(runtime_table, file.path(summary_dir, "runtime_table.csv"), row.names = FALSE)
runtime_label <- ifelse(runtime_table$experiment == "null", "Null", "Axis shift, norm 0.20")
writeLines(c(
  "| Setting | d | B | Mean (ms) | Median (ms) | Q25 (ms) | Q75 (ms) |",
  "|:--|---:|---:|---:|---:|---:|---:|",
  sprintf("| %s | %d | %d | %.2f | %.2f | %.2f | %.2f |", runtime_label,
          runtime_table$d, runtime_table$B, runtime_table$mean_runtime_milliseconds,
          runtime_table$median_runtime_milliseconds, runtime_table$q25_milliseconds,
          runtime_table$q75_milliseconds)
), file.path(summary_dir, "runtime_table.md"))

permutation <- raw[raw$experiment == "permutation", , drop = FALSE]
if (nrow(permutation)) {
  perm_summary <- summary[summary$experiment == "permutation", , drop = FALSE]
  utils::write.csv(perm_summary, file.path(summary_dir, "permutation_position_summary.csv"),
                   row.names = FALSE)
  dataset_id <- paste(permutation$delta, permutation$replicate, sep = "\r")
  dataset_groups <- split(seq_len(nrow(permutation)), dataset_id)
  paired <- do.call(rbind, lapply(dataset_groups, function(index) {
    x <- permutation[index, , drop = FALSE]
    valid <- !is.na(x$reject) & !nzchar(x$error_message)
    scores <- x$beta_tree_score[valid]
    decisions <- x$reject[valid]
    data.frame(
      delta = x$delta[[1L]], replicate = x$replicate[[1L]], seed = x$seed[[1L]],
      positions_completed = sum(valid),
      minimum_score = if (length(scores)) min(scores) else NA_real_,
      maximum_score = if (length(scores)) max(scores) else NA_real_,
      score_range = if (length(scores)) diff(range(scores)) else NA_real_,
      decision_range = if (length(decisions)) diff(range(as.integer(decisions))) else NA_integer_,
      decision_changes = if (length(decisions)) any(decisions) && any(!decisions) else NA,
      stringsAsFactors = FALSE
    )
  }))
  utils::write.csv(paired, file.path(summary_dir, "permutation_paired_dataset_results.csv"),
                   row.names = FALSE)
  paired_groups <- split(paired, paired$delta)
  paired_summary <- do.call(rbind, lapply(paired_groups, function(x) {
    complete <- x$positions_completed == 10L & !is.na(x$decision_changes)
    data.frame(
      delta = x$delta[[1L]], B_datasets = nrow(x), complete_datasets = sum(complete),
      mean_within_dataset_score_range = mean(x$score_range[complete]),
      median_within_dataset_score_range = median(x$score_range[complete]),
      mean_within_dataset_decision_range = mean(x$decision_range[complete]),
      proportion_decision_changes = mean(x$decision_changes[complete]),
      MCSE_decision_changes = sqrt(mean(x$decision_changes[complete]) *
        (1 - mean(x$decision_changes[complete])) / sum(complete)),
      stringsAsFactors = FALSE
    )
  }))
  row.names(paired_summary) <- NULL
  utils::write.csv(paired_summary, file.path(summary_dir, "permutation_paired_summary.csv"),
                   row.names = FALSE)
}

combined_raw_path <- file.path(summary_dir, paste0("combined_raw_", study_label, ".rds"))
saveRDS(raw, combined_raw_path)
writeLines(c(
  paste0("study_label: ", study_label), paste0("source_runs: ", paste(run_labels, collapse = ", ")),
  paste0("raw_rows: ", nrow(raw)), paste0("summary_rows: ", nrow(summary)),
  paste0("failures: ", nrow(failures))
), file.path(summary_dir, "summary_metadata.txt"))
message(sprintf("Summarized %d rows from %d run(s); %d failures.",
                nrow(raw), length(run_labels), nrow(failures)))
