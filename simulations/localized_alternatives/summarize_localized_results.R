# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
if (!length(args)) stop("Usage: Rscript summarize_localized_results.R RUN_LABEL")
run_label <- args[[1L]]
raw_dir <- file.path(project_dir, "results", "localized_alternatives", "raw", run_label)
summary_dir <- file.path(project_dir, "results", "localized_alternatives", "summaries", run_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
raw <- readRDS(file.path(raw_dir, paste0("localized_raw_", run_label, ".rds")))

mean_se <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(c(mean = NA_real_, SE = NA_real_))
  c(mean = mean(x), SE = if (length(x) > 1L) stats::sd(x) / sqrt(length(x)) else NA_real_)
}

group_keys <- c("study", "n", "epsilon", "c", "region_label", "A_xmin", "A_xmax",
                "A_ymin", "A_ymax", "area_A", "alpha")
group_parts <- lapply(raw[group_keys], function(x) ifelse(is.na(x), "<NA>", format(x, digits = 15)))
group_id <- do.call(paste, c(group_parts, sep = "|"))
groups <- split(raw, group_id)
summaries <- lapply(groups, function(x) {
  valid <- !is.na(x$reject) & !nzchar(x$error_message)
  detected <- valid & x$reject
  B_total <- nrow(x)
  B_valid <- sum(valid)
  p_hat <- if (B_valid) mean(x$reject[valid]) else NA_real_
  precision <- mean_se(x$precision[detected])
  recall <- mean_se(x$recall[detected])
  IoU <- mean_se(x$IoU[detected])
  data.frame(
    x[1L, group_keys, drop = FALSE], number_of_replicates = B_total,
    valid_replicates = B_valid, failed_replicates = B_total - B_valid,
    number_rejections = sum(detected), rejection_rate = p_hat,
    MCSE_rejection_rate = if (B_valid) sqrt(p_hat * (1 - p_hat) / B_valid) else NA_real_,
    mean_precision_conditional_on_rejection = precision[["mean"]],
    SE_precision_conditional_on_rejection = precision[["SE"]],
    mean_recall_conditional_on_rejection = recall[["mean"]],
    SE_recall_conditional_on_rejection = recall[["SE"]],
    mean_IoU_conditional_on_rejection = IoU[["mean"]],
    SE_IoU_conditional_on_rejection = IoU[["SE"]],
    mean_area_Ahat_conditional_on_rejection = if (any(detected)) mean(x$area_Ahat[detected]) else NA_real_,
    mean_number_minimal_regions_conditional_on_rejection = if (any(detected))
      mean(x$number_of_minimal_significant_regions[detected]) else NA_real_,
    mean_number_minimal_regions_all_replicates = if (B_valid)
      mean(x$number_of_minimal_significant_regions[valid]) else NA_real_,
    mean_IoU_unconditional = if (B_valid) mean(x$IoU_unconditional[valid]) else NA_real_,
    median_runtime_seconds = if (B_valid) stats::median(x$runtime_seconds[valid]) else NA_real_,
    stringsAsFactors = FALSE
  )
})
summary <- do.call(rbind, summaries)
summary <- summary[order(summary$region_label, summary$n, summary$epsilon), ]
row.names(summary) <- NULL
summary_csv <- file.path(summary_dir, paste0("localized_summary_", run_label, ".csv"))
summary_rds <- file.path(summary_dir, paste0("localized_summary_", run_label, ".rds"))
utils::write.csv(summary, summary_csv, row.names = FALSE, na = "")
saveRDS(summary, summary_rds)

failures <- raw[is.na(raw$reject) | nzchar(raw$error_message), ]
utils::write.csv(failures, file.path(summary_dir, paste0("failed_runs_", run_label, ".csv")),
                 row.names = FALSE, na = "")

metadata <- readRDS(file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))
runtime_per_replicate <- stats::median(raw$runtime_seconds, na.rm = TRUE)
markdown <- c(
  paste0("# Localized-alternative run summary: `", run_label, "`"), "",
  sprintf("Study: `%s`; %d replicates per configuration; %d configurations.",
          metadata$study, metadata$B, metadata$configurations),
  sprintf("Total elapsed time: %.1f seconds; median method runtime: %.4f seconds.",
          metadata$elapsed_seconds, runtime_per_replicate),
  sprintf("Failures retained in raw output: %d.", nrow(failures)), "",
  "| n | epsilon | region | rejection | MCSE | precision (rejects) | recall (rejects) | IoU (rejects) |",
  "|---:|---:|:---|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(summary))) {
  z <- summary[i, ]
  markdown <- c(markdown, sprintf(
    "| %d | %.5f | %s | %.3f | %.3f | %s | %s | %s |",
    z$n, z$epsilon, z$region_label, z$rejection_rate, z$MCSE_rejection_rate,
    ifelse(is.na(z$mean_precision_conditional_on_rejection), "NA", sprintf("%.3f", z$mean_precision_conditional_on_rejection)),
    ifelse(is.na(z$mean_recall_conditional_on_rejection), "NA", sprintf("%.3f", z$mean_recall_conditional_on_rejection)),
    ifelse(is.na(z$mean_IoU_conditional_on_rejection), "NA", sprintf("%.3f", z$mean_IoU_conditional_on_rejection))
  ))
}
writeLines(markdown, file.path(summary_dir, paste0("run_summary_", run_label, ".md")))
message(sprintf("Wrote %d configuration summaries to %s", nrow(summary), summary_dir))
