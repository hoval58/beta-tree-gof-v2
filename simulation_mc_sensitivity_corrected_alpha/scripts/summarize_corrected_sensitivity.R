# SPDX-License-Identifier: AGPL-3.0-only
# Aggregate corrected run, add exact binomial CIs, compare with previous run,
# and write a corrected-only manuscript LaTeX table.

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
source(file.path(script_dir, "corrected_alpha_utils.R"))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1L]])
}
tag <- get_arg("tag", "full_B1000")
previous_tag <- get_arg("previous-tag", tag)
if (!grepl("^[A-Za-z0-9_.-]+$", tag) || !grepl("^[A-Za-z0-9_.-]+$", previous_tag)) stop("Unsafe tag.")

raw_path <- file.path(RESULTS_DIR, paste0("replicate_results_", tag, ".csv"))
old_raw_path <- file.path(PREVIOUS_RESULTS_DIR, paste0("replicate_results_", previous_tag, ".csv"))
paths <- c(
  aggregate = file.path(RESULTS_DIR, paste0("aggregated_results_", tag, ".csv")),
  concise = file.path(RESULTS_DIR, paste0("concise_summary_", tag, ".csv")),
  comparison = file.path(RESULTS_DIR, paste0("previous_vs_corrected_", tag, ".csv")),
  latex = file.path(RESULTS_DIR, paste0("manuscript_table_", tag, ".tex")),
  failures = file.path(RESULTS_DIR, paste0("failures_", tag, ".csv")),
  markdown = file.path(RESULTS_DIR, paste0("summary_findings_", tag, ".md"))
)
if (!file.exists(raw_path) || !file.exists(old_raw_path)) stop("Required raw results missing.")
if (any(file.exists(paths))) stop("Refusing to overwrite existing summary outputs.")

raw <- read.csv(raw_path, stringsAsFactors = FALSE)
old <- read.csv(old_raw_path, stringsAsFactors = FALSE)
raw$success <- as.logical(raw$success); raw$rejected <- as.logical(raw$rejected)
old$success <- as.logical(old$success); old$rejected <- as.logical(old$rejected)

groups <- split(raw, interaction(raw$condition, raw$m, drop = TRUE))
aggregate_results <- do.call(rbind, lapply(groups, function(x) {
  good <- x[x$success & !is.na(x$rejected), , drop = FALSE]
  n_success <- nrow(good)
  rejections <- sum(good$rejected)
  p <- rejections / n_success
  ci <- binom.test(rejections, n_success, conf.level = 0.95)$conf.int
  data.frame(
    condition = x$condition[[1L]], n = x$n[[1L]], m = x$m[[1L]],
    m_over_n = x$m_over_n[[1L]], alpha_global = x$alpha_global[[1L]],
    beta_tree_family_budget = x$beta_tree_family_budget[[1L]],
    cp_family_budget = x$cp_family_budget[[1L]],
    guaranteed_global_bound = x$guaranteed_global_bound[[1L]],
    outer_replicates_planned = x$B_planned[[1L]],
    successful_replicates = n_success, failures = nrow(x) - n_success,
    rejections = rejections, empirical_rejection_probability = p,
    mcse = sqrt(p * (1 - p) / n_success),
    binomial_ci_95_lower = unname(ci[[1L]]),
    binomial_ci_95_upper = unname(ci[[2L]]),
    mean_runtime_seconds = mean(good$runtime_seconds),
    median_runtime_seconds = median(good$runtime_seconds),
    total_runtime_seconds = sum(good$runtime_seconds),
    data_model = x$data_model[[1L]], reference_model = x$reference_model[[1L]],
    stringsAsFactors = FALSE
  )
}))
aggregate_results <- aggregate_results[order(aggregate_results$m, aggregate_results$condition), ]
rownames(aggregate_results) <- NULL
write.csv(aggregate_results, paths[["aggregate"]], row.names = FALSE)

type1 <- aggregate_results[aggregate_results$condition == "type_I", ]
power <- aggregate_results[aggregate_results$condition == "power", ]
stopifnot(identical(type1$m, power$m))
concise <- data.frame(
  m_over_n = type1$m_over_n, m = type1$m,
  type_I_error = type1$empirical_rejection_probability,
  type_I_mcse = type1$mcse,
  type_I_ci_95_lower = type1$binomial_ci_95_lower,
  type_I_ci_95_upper = type1$binomial_ci_95_upper,
  power = power$empirical_rejection_probability,
  power_mcse = power$mcse,
  power_ci_95_lower = power$binomial_ci_95_lower,
  power_ci_95_upper = power$binomial_ci_95_upper,
  median_runtime_type_I_seconds = type1$median_runtime_seconds,
  median_runtime_power_seconds = power$median_runtime_seconds,
  median_runtime_seconds = (type1$median_runtime_seconds + power$median_runtime_seconds) / 2,
  successful_type_I = type1$successful_replicates,
  failed_type_I = type1$failures,
  successful_power = power$successful_replicates,
  failed_power = power$failures
)
write.csv(concise, paths[["concise"]], row.names = FALSE)

keys <- c("replicate_id", "condition", "n", "m", "m_over_n")
paired <- merge(
  old[, c(keys, "success", "rejected")],
  raw[, c(keys, "success", "rejected")],
  by = keys, suffixes = c("_previous", "_corrected"), all = TRUE
)
paired_groups <- split(paired, interaction(paired$condition, paired$m, drop = TRUE))
comparison <- do.call(rbind, lapply(paired_groups, function(x) {
  valid <- as.logical(x$success_previous) & as.logical(x$success_corrected) &
    !is.na(x$rejected_previous) & !is.na(x$rejected_corrected)
  x <- x[valid, , drop = FALSE]
  old_p <- mean(as.logical(x$rejected_previous))
  new_p <- mean(as.logical(x$rejected_corrected))
  data.frame(
    condition = x$condition[[1L]], n = x$n[[1L]], m = x$m[[1L]],
    m_over_n = x$m_over_n[[1L]], paired_replicates = nrow(x),
    previous_beta_tree_budget = 0.10, previous_cp_budget = 0.10,
    previous_global_bound = 0.20,
    previous_rejection_probability = old_p,
    corrected_beta_tree_budget = 0.05, corrected_cp_budget = 0.05,
    corrected_global_bound = 0.10,
    corrected_rejection_probability = new_p,
    corrected_minus_previous = new_p - old_p,
    previous_reject_corrected_accept = sum(as.logical(x$rejected_previous) & !as.logical(x$rejected_corrected)),
    previous_accept_corrected_reject = sum(!as.logical(x$rejected_previous) & as.logical(x$rejected_corrected)),
    stringsAsFactors = FALSE
  )
}))
comparison <- comparison[order(comparison$m, comparison$condition), ]
rownames(comparison) <- NULL
write.csv(comparison, paths[["comparison"]], row.names = FALSE)

latex_lines <- c(
  "\\begin{table}[htbp]",
  "\\centering",
  "\\caption{Sensitivity of the corrected Monte Carlo Beta-tree goodness-of-fit procedure to the Monte Carlo sample size. Each interval family receives total error budget $0.05$.}",
  "\\label{tab:mc-sensitivity-corrected-alpha}",
  "\\begin{tabular}{rrrrr}",
  "\\hline",
  "$m/n$ & $m$ & Type-I error & Power & Median runtime (s) \\\\",
  "\\hline",
  vapply(seq_len(nrow(concise)), function(i) sprintf(
    "%g & %s & %.3f & %.3f & %.3f \\\\",
    concise$m_over_n[[i]], format(concise$m[[i]], big.mark = ",", scientific = FALSE),
    concise$type_I_error[[i]], concise$power[[i]], concise$median_runtime_seconds[[i]]
  ), character(1L)),
  "\\hline",
  "\\end{tabular}",
  "\\end{table}"
)
writeLines(latex_lines, paths[["latex"]])

failures <- raw[!raw$success | is.na(raw$rejected), , drop = FALSE]
write.csv(failures, paths[["failures"]], row.names = FALSE)

format_rows <- vapply(seq_len(nrow(concise)), function(i) sprintf(
  "| %g | %d | %.3f | %.4f | [%.4f, %.4f] | %.3f | %.4f | [%.4f, %.4f] | %.3f |",
  concise$m_over_n[[i]], concise$m[[i]], concise$type_I_error[[i]], concise$type_I_mcse[[i]],
  concise$type_I_ci_95_lower[[i]], concise$type_I_ci_95_upper[[i]],
  concise$power[[i]], concise$power_mcse[[i]], concise$power_ci_95_lower[[i]],
  concise$power_ci_95_upper[[i]], concise$median_runtime_seconds[[i]]
), character(1L))
markdown <- c(
  "# Corrected-alpha Monte Carlo sensitivity results",
  "",
  "The corrected procedure assigns total error budget 0.05 to each of the Beta-tree and Clopperâ€“Pearson interval families, giving a guaranteed global bound of 0.10.",
  "",
  "| m/n | m | Type-I | MCSE | 95% CI | Power | MCSE | 95% CI | Median runtime (s) |",
  "|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
  format_rows,
  "",
  "The comparison CSV gives paired previous-versus-corrected decisions and rejection probabilities. The corrected procedure is more conservative by construction because both interval families are wider.",
  "",
  paste0("Successful configuration-replicate evaluations: ", sum(raw$success), "; failures: ", nrow(failures), ".")
)
writeLines(markdown, paths[["markdown"]])
print(concise, row.names = FALSE, digits = 5)

