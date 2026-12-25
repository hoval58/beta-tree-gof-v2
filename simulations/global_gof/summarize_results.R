# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
raw_dir <- file.path(project_dir, "results", "global_gof", "raw", run_label)
summary_dir <- file.path(project_dir, "results", "global_gof", "summaries", run_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)

raw <- readRDS(file.path(raw_dir, paste0("global_gof_raw_", run_label, ".rds")))
metadata <- readRDS(file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))
keys <- c("alternative", "effect", "effect_label", "n", "alpha", "method")
groups <- split(raw, interaction(raw[keys], drop = TRUE, lex.order = TRUE))

expected_groups <- 17L * 3L * 2L * length(metadata$methods)
expected_rows <- expected_groups * metadata$B
if (length(groups) != expected_groups || nrow(raw) != expected_rows) {
  stop(sprintf(
    "Incomplete run: found %d groups/%d rows; expected %d groups/%d rows.",
    length(groups), nrow(raw), expected_groups, expected_rows
  ))
}
group_sizes <- vapply(groups, nrow, integer(1L))
if (any(group_sizes != metadata$B)) {
  stop("At least one configuration does not have the requested number of replicates.")
}

summarize_group <- function(x) {
  valid <- !is.na(x$reject)
  B_valid <- sum(valid)
  p_hat <- if (B_valid) mean(x$reject[valid]) else NA_real_
  ci <- if (B_valid) binom.test(sum(x$reject[valid]), B_valid)$conf.int else c(NA, NA)
  data.frame(
    x[1L, keys], number_of_replicates = nrow(x), valid_replicates = B_valid,
    failed_replicates = sum(!valid), rejection_rate = p_hat,
    Monte_Carlo_SE = sqrt(p_hat * (1 - p_hat) / B_valid),
    lower_MC_CI = unname(ci[[1L]]), upper_MC_CI = unname(ci[[2L]]),
    mean_runtime = mean(x$runtime_seconds[valid]),
    median_runtime = median(x$runtime_seconds[valid]),
    stringsAsFactors = FALSE
  )
}

summary_results <- do.call(rbind, lapply(groups, summarize_group))
row.names(summary_results) <- NULL
summary_results <- summary_results[order(summary_results$alternative,
                                          summary_results$effect,
                                          summary_results$n,
                                          summary_results$alpha), ]
write.csv(summary_results, file.path(summary_dir, "power_summary.csv"), row.names = FALSE)
saveRDS(summary_results, file.path(summary_dir, "power_summary.rds"))

size <- summary_results[summary_results$alternative == "null", ]
size_table <- reshape(
  size[, c("n", "method", "alpha", "rejection_rate", "Monte_Carlo_SE",
           "lower_MC_CI", "upper_MC_CI")],
  idvar = c("n", "method"), timevar = "alpha", direction = "wide"
)
write.csv(size_table, file.path(summary_dir, "empirical_size_table.csv"), row.names = FALSE)

failures <- raw[is.na(raw$reject) | nzchar(raw$error_message), ]
write.csv(failures, file.path(summary_dir, "failed_runs.csv"), row.names = FALSE)
cat(sprintf("Summary rows: %d; raw rows: %d; failures: %d\n",
            nrow(summary_results), nrow(raw), nrow(failures)))
