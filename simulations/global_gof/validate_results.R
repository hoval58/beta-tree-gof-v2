# SPDX-License-Identifier: AGPL-3.0-only
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
raw_path <- file.path(project_dir, "results", "global_gof", "raw", run_label,
                      paste0("global_gof_raw_", run_label, ".rds"))
raw <- readRDS(raw_path)

dataset_key <- interaction(raw$alternative, raw$effect, raw$n, raw$replicate, drop = TRUE)
seed_counts <- tapply(raw$seed, dataset_key, function(z) length(unique(z)))
node_counts <- tapply(raw$number_of_nodes, dataset_key, function(z) length(unique(z)))
expected_datasets <- 17L * 3L * 1000L

checks <- c(
  sprintf("raw_rows=%d", nrow(raw)),
  sprintf("dataset_count=%d", length(seed_counts)),
  sprintf("expected_dataset_count=%d", expected_datasets),
  sprintf("datasets_with_alpha_dependent_seed=%d", sum(seed_counts != 1L)),
  sprintf("datasets_with_alpha_dependent_node_count=%d", sum(node_counts != 1L)),
  sprintf("failed_or_na_runs=%d", sum(is.na(raw$reject) | nzchar(raw$error_message))),
  sprintf("mean_method_runtime_seconds=%.6f", mean(raw$runtime_seconds)),
  sprintf("median_method_runtime_seconds=%.6f", median(raw$runtime_seconds)),
  sprintf("summed_method_runtime_seconds=%.3f", sum(raw$runtime_seconds))
)

if (nrow(raw) != 102000L || length(seed_counts) != expected_datasets ||
    any(seed_counts != 1L) || any(node_counts != 1L) ||
    any(is.na(raw$reject)) || any(nzchar(raw$error_message))) {
  stop("One or more final-result validation checks failed.\n", paste(checks, collapse = "\n"))
}

output_path <- file.path(project_dir, "results", "global_gof", "summaries",
                         run_label, "result_validation.txt")
writeLines(checks, output_path)
cat(paste(checks, collapse = "\n"), "\n")
