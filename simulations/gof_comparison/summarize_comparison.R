# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))

args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "pilot_B100"
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")

raw_path <- file.path(
  project_dir, "results", "gof_comparison", "raw", run_label,
  paste0("gof_comparison_raw_", run_label, ".rds")
)
metadata_path <- file.path(
  project_dir, "results", "gof_comparison", "raw", run_label,
  paste0("run_metadata_", run_label, ".rds")
)
if (!file.exists(raw_path) || !file.exists(metadata_path)) stop("Run output is incomplete.")
raw <- readRDS(raw_path)
metadata <- readRDS(metadata_path)
summary_dir <- file.path(project_dir, "results", "gof_comparison", "summaries", run_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

group_names <- c("alternative", "effect", "effect_label", "n", "alpha", "method")
group_key <- interaction(raw[group_names], drop = TRUE, lex.order = TRUE)
groups <- split(raw, group_key)

summarize_group <- function(x) {
  successful <- !is.na(x$reject) & (is.na(x$error_message) | x$error_message == "")
  rejections <- x$reject[successful]
  number_successful <- sum(successful)
  rejection_rate <- if (number_successful) mean(rejections) else NA_real_
  mcse <- if (number_successful) {
    sqrt(rejection_rate * (1 - rejection_rate) / number_successful)
  } else NA_real_
  data.frame(
    alternative = x$alternative[1L], effect = x$effect[1L],
    effect_label = x$effect_label[1L], n = x$n[1L], alpha = x$alpha[1L],
    method = x$method[1L], number_of_replicates = nrow(x),
    number_successful = number_successful,
    number_failed = nrow(x) - number_successful,
    rejection_rate = rejection_rate, MCSE = mcse,
    MC_interval_lower = max(0, rejection_rate - 1.96 * mcse),
    MC_interval_upper = min(1, rejection_rate + 1.96 * mcse),
    mean_runtime_seconds = if (number_successful) mean(x$runtime_seconds[successful]) else NA_real_,
    median_runtime_seconds = if (number_successful) stats::median(x$runtime_seconds[successful]) else NA_real_,
    stringsAsFactors = FALSE
  )
}

aggregated <- do.call(rbind, lapply(groups, summarize_group))
aggregated <- aggregated[order(
  aggregated$alternative, aggregated$effect, aggregated$n, aggregated$alpha,
  match(aggregated$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
), ]
row.names(aggregated) <- NULL
saveRDS(aggregated, file.path(summary_dir, paste0("aggregated_", run_label, ".rds")))
utils::write.csv(
  aggregated, file.path(summary_dir, paste0("aggregated_", run_label, ".csv")),
  row.names = FALSE
)

size_long <- aggregated[aggregated$alternative == "null", c(
  "n", "method", "alpha", "number_successful", "number_failed", "rejection_rate", "MCSE"
)]
size_05 <- size_long[size_long$alpha == 0.05, ]
size_10 <- size_long[size_long$alpha == 0.10, ]
size_table <- merge(
  size_05, size_10, by = c("n", "method"), suffixes = c("_alpha_05", "_alpha_10")
)
size_table <- size_table[order(
  size_table$n, match(size_table$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
), ]
utils::write.csv(size_table, file.path(summary_dir, paste0("empirical_size_", run_label, ".csv")), row.names = FALSE)
saveRDS(size_table, file.path(summary_dir, paste0("empirical_size_", run_label, ".rds")))

runtime_rows <- raw[raw$alternative == "null" & raw$alpha == 0.05 & raw$error_message == "", ]
runtime_groups <- split(runtime_rows, interaction(runtime_rows$method, runtime_rows$n, drop = TRUE))
runtime_table <- do.call(rbind, lapply(runtime_groups, function(x) data.frame(
  method = x$method[1L], n = x$n[1L], observations = nrow(x),
  mean_runtime_seconds = mean(x$runtime_seconds),
  median_runtime_seconds = stats::median(x$runtime_seconds),
  stringsAsFactors = FALSE
)))
runtime_table <- runtime_table[order(
  runtime_table$n, match(runtime_table$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
), ]
utils::write.csv(runtime_table, file.path(summary_dir, paste0("runtime_", run_label, ".csv")), row.names = FALSE)

validation_errors <- character()
expected_methods <- c("Beta-tree", "Projection-CvM", "KSD", "Energy")
if (any(raw$p_value[raw$method != "Beta-tree"] < 0 |
        raw$p_value[raw$method != "Beta-tree"] > 1, na.rm = TRUE)) {
  validation_errors <- c(validation_errors, "A competitor p-value is outside [0,1].")
}
p_rows <- raw$method != "Beta-tree" & is.finite(raw$p_value)
if (any(raw$reject[p_rows] != (raw$p_value[p_rows] <= raw$alpha[p_rows]))) {
  validation_errors <- c(validation_errors, "A p-value rejection decision is inconsistent with alpha.")
}
dataset_key <- interaction(
  raw$alternative, raw$effect, raw$n, raw$replicate, drop = TRUE, lex.order = TRUE
)
dataset_id <- match(dataset_key, unique(dataset_key))
first_dataset_row <- match(seq_len(max(dataset_id)), dataset_id)
if (any(raw$seed != raw$seed[first_dataset_row[dataset_id]]) ||
    any(raw$dataset_fingerprint != raw$dataset_fingerprint[first_dataset_row[dataset_id]])) {
  validation_errors <- c(validation_errors, "Methods do not share a dataset seed/fingerprint.")
}
alpha_id <- match(raw$alpha, c(0.05, 0.10))
method_id <- match(raw$method, expected_methods)
if (anyNA(alpha_id) || anyNA(method_id)) {
  validation_errors <- c(validation_errors, "An unexpected alpha level or method was found.")
} else {
  dataset_alpha_method_id <-
    ((dataset_id - 1L) * 2L + alpha_id - 1L) * length(expected_methods) + method_id
  coverage <- tabulate(
    dataset_alpha_method_id,
    nbins = max(dataset_id) * 2L * length(expected_methods)
  )
  if (any(coverage != 1L)) {
    validation_errors <- c(validation_errors, "A dataset/alpha does not contain all four methods.")
  }
}
configuration_key <- interaction(
  raw$alternative, raw$effect, raw$n, raw$alpha, raw$method,
  drop = TRUE, lex.order = TRUE
)
configuration_counts <- table(configuration_key)
if (any(configuration_counts != metadata$B)) {
  validation_errors <- c(validation_errors, "At least one configuration has the wrong replicate count.")
}
if (anyDuplicated(raw[c("alternative", "effect", "n", "replicate", "alpha", "method")])) {
  validation_errors <- c(validation_errors, "Duplicate replicate-level result keys were found.")
}

validation_lines <- c(
  sprintf("Run: %s", run_label),
  sprintf("Raw rows: %d", nrow(raw)),
  sprintf("Expected replicates per configuration: %d", metadata$B),
  sprintf("Failures recorded: %d", sum(raw$error_message != "" | is.na(raw$reject))),
  if (length(validation_errors)) paste("FAIL:", unique(validation_errors)) else "PASS: all paired-design and output checks passed."
)
writeLines(validation_lines, file.path(summary_dir, paste0("validation_", run_label, ".txt")))
if (length(validation_errors)) stop(paste(unique(validation_errors), collapse = " "))

markdown_table <- function(x, digits = 4L) {
  formatted <- x
  numeric_columns <- vapply(formatted, is.numeric, logical(1L))
  formatted[numeric_columns] <- lapply(formatted[numeric_columns], function(z) {
    ifelse(is.na(z), "NA", formatC(z, digits = digits, format = "f"))
  })
  header <- paste0("| ", paste(names(formatted), collapse = " | "), " |")
  rule <- paste0("| ", paste(rep("---", ncol(formatted)), collapse = " | "), " |")
  rows <- apply(formatted, 1L, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  c(header, rule, rows)
}

pilot_power <- aggregated[
  aggregated$alternative != "null" & aggregated$alpha == 0.05,
  c("alternative", "effect_label", "n", "method", "rejection_rate", "MCSE", "number_failed")
]
workers <- metadata$workers
estimated_cpu_seconds <- 0
for (n in c(250L, 500L, 1000L)) {
  for (method in c("Projection-CvM", "KSD", "Energy")) {
    observed <- runtime_table$median_runtime_seconds[
      runtime_table$n == n & runtime_table$method == method
    ]
    if (length(observed)) estimated_cpu_seconds <- estimated_cpu_seconds + 17 * 1000 * observed
  }
}
estimated_wall_hours <- estimated_cpu_seconds / max(workers, 1L) / 3600
pilot_lines <- c(
  "# GOF comparison pilot summary", "",
  sprintf("Run `%s` used B = %d paired outer replicates.", run_label, metadata$B),
  sprintf("KSD used %d centered-multinomial bootstrap replicates.", metadata$KSD_bootstraps),
  sprintf("Projection-CvM and Energy used calibration bank `%s`.", metadata$calibration_label),
  "", "## Empirical size", "",
  markdown_table(size_table[c(
    "n", "method", "rejection_rate_alpha_05", "MCSE_alpha_05",
    "rejection_rate_alpha_10", "MCSE_alpha_10"
  )]),
  "", "## Representative power at alpha = 0.05", "",
  markdown_table(pilot_power),
  "", "## Runtime", "", markdown_table(runtime_table), "",
  sprintf(
    "A full 17 x 3 x 1000 run is estimated at %.2f CPU-hours and approximately %.2f wall-hours with %d workers, based on null median method runtimes.",
    estimated_cpu_seconds / 3600, estimated_wall_hours, workers
  ),
  "", "## Validation", "", validation_lines
)
writeLines(pilot_lines, file.path(summary_dir, paste0("pilot_summary_", run_label, ".md")))
message("Wrote summaries to ", summary_dir)
