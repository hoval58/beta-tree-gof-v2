# SPDX-License-Identifier: AGPL-3.0-only
# Aggregate power, exact binomial intervals, paired differences, LaTeX, and Markdown.

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1L]])))
source(file.path(script_dir, "localized_comparison_utils.R"))
args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
raw_path <- file.path(RESULTS_ROOT, "raw", run_label,
                      paste0("localized_comparison_raw_", run_label, ".rds"))
metadata_path <- file.path(RESULTS_ROOT, "raw", run_label,
                           paste0("run_metadata_", run_label, ".rds"))
summary_dir <- file.path(RESULTS_ROOT, "summaries", run_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
paths <- c(
  aggregated_rds = file.path(summary_dir, "aggregated_power.rds"),
  aggregated_csv = file.path(summary_dir, "aggregated_power.csv"),
  paired_csv = file.path(summary_dir, "paired_comparisons.csv"),
  failures_csv = file.path(summary_dir, "failed_replicates.csv"),
  latex = file.path(summary_dir, "power_table.tex"),
  markdown = file.path(summary_dir, "summary.md")
)
if (!file.exists(raw_path) || !file.exists(metadata_path)) stop("Run output is incomplete.")
if (any(file.exists(paths))) stop("Refusing to overwrite summary outputs.")
raw <- readRDS(raw_path)
metadata <- readRDS(metadata_path)
`%||%` <- function(x, y) if (is.null(x) || !length(x)) y else x
read_validation_values <- function(path) {
  if (!file.exists(path)) return(list())
  lines <- readLines(path, warn = FALSE)
  keys <- sub("=.*$", "", lines[grepl("=", lines, fixed = TRUE)])
  values <- sub("^[^=]*=", "", lines[grepl("=", lines, fixed = TRUE)])
  stats::setNames(as.list(values), keys)
}
current_validation <- read_validation_values(file.path(
  RESULTS_ROOT, "validation", paste0("validation_", run_label, ".txt")
))
pilot_validation <- read_validation_values(file.path(
  RESULTS_ROOT, "validation", "validation_pilot_B50.txt"
))

groups <- split(raw, interaction(raw$epsilon, raw$method, drop = TRUE))
aggregated <- do.call(rbind, lapply(groups, function(x) {
  good <- x[!is.na(x$reject) & !nzchar(x$error_message), , drop = FALSE]
  total <- nrow(good)
  rejections <- sum(good$reject)
  p <- if (total) rejections / total else NA_real_
  ci <- if (total) binom.test(rejections, total, conf.level = 0.95)$conf.int else c(NA_real_, NA_real_)
  data.frame(
    n = x$n[[1L]], epsilon = x$epsilon[[1L]], alpha = x$alpha[[1L]],
    method = x$method[[1L]], replicates_planned = nrow(x),
    successful_replicates = total, failed_replicates = nrow(x) - total,
    rejections = rejections, rejection_probability = p,
    mcse = if (total) sqrt(p * (1 - p) / total) else NA_real_,
    clopper_pearson_95_lower = unname(ci[[1L]]),
    clopper_pearson_95_upper = unname(ci[[2L]]),
    median_runtime_seconds = if (total) median(good$runtime_seconds) else NA_real_,
    result_source = paste(sort(unique(good$result_source)), collapse = ";"),
    stringsAsFactors = FALSE
  )
}))
aggregated <- aggregated[order(aggregated$epsilon,
                               match(aggregated$method, LOCALIZED_COMPARISON_METHODS)), ]
row.names(aggregated) <- NULL
saveRDS(aggregated, paths[["aggregated_rds"]])
write.csv(aggregated, paths[["aggregated_csv"]], row.names = FALSE)
write.csv(raw[is.na(raw$reject) | nzchar(raw$error_message), ],
          paths[["failures_csv"]], row.names = FALSE)

paired <- list()
index <- 0L
for (epsilon in LOCALIZED_COMPARISON_EPSILONS) {
  beta <- raw[raw$epsilon == epsilon & raw$method == "Beta-tree",
              c("replicate", "reject", "error_message")]
  for (competitor in LOCALIZED_COMPARISON_METHODS[-1L]) {
    other <- raw[raw$epsilon == epsilon & raw$method == competitor,
                 c("replicate", "reject", "error_message")]
    z <- merge(beta, other, by = "replicate", suffixes = c("_beta", "_competitor"))
    good <- !is.na(z$reject_beta) & !is.na(z$reject_competitor) &
      !nzchar(z$error_message_beta) & !nzchar(z$error_message_competitor)
    z <- z[good, ]
    difference <- as.numeric(z$reject_beta) - as.numeric(z$reject_competitor)
    index <- index + 1L
    paired[[index]] <- data.frame(
      epsilon = epsilon, comparison = paste("Beta-tree minus", competitor),
      competitor = competitor, jointly_successful_replicates = nrow(z),
      beta_tree_rejection_probability = if (nrow(z)) mean(z$reject_beta) else NA_real_,
      competitor_rejection_probability = if (nrow(z)) mean(z$reject_competitor) else NA_real_,
      paired_difference = if (nrow(z)) mean(difference) else NA_real_,
      paired_mcse = if (nrow(z) > 1L) sd(difference) / sqrt(nrow(z)) else NA_real_,
      beta_only_rejections = if (nrow(z)) sum(z$reject_beta & !z$reject_competitor) else NA_integer_,
      competitor_only_rejections = if (nrow(z)) sum(!z$reject_beta & z$reject_competitor) else NA_integer_,
      stringsAsFactors = FALSE
    )
  }
}
paired <- do.call(rbind, paired)
write.csv(paired, paths[["paired_csv"]], row.names = FALSE)

table_lines <- c(
  "\\begin{table}[!htbp]", "\\centering",
  sprintf("\\caption{Empirical rejection probabilities under spatially localized alternatives ($n=%d$, %d replicates). Monte Carlo standard errors are in parentheses.}",
          LOCALIZED_COMPARISON_N, metadata$B),
  "\\label{tab:localized-global-power}", "\\begin{tabular}{rcccc}", "\\toprule",
  "$\\epsilon$ & Beta-tree & Projection-CvM & KSD & Energy \\\\", "\\midrule"
)
for (epsilon in LOCALIZED_COMPARISON_EPSILONS) {
  x <- aggregated[aggregated$epsilon == epsilon, ]
  x <- x[match(LOCALIZED_COMPARISON_METHODS, x$method), ]
  cells <- sprintf("%.3f (%.3f)", x$rejection_probability, x$mcse)
  table_lines <- c(table_lines, sprintf("%.2f & %s \\\\", epsilon, paste(cells, collapse = " & ")))
}
table_lines <- c(table_lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(table_lines, paths[["latex"]], useBytes = TRUE)

null_rows <- aggregated[aggregated$epsilon == 0, ]
best_rows <- do.call(rbind, lapply(split(aggregated, aggregated$epsilon), function(x) {
  x[which.max(x$rejection_probability), , drop = FALSE]
}))
markdown <- c(
  "# Global GOF power under spatially localized alternatives", "",
  "## Experimental design and implementation", "",
  sprintf("This run used %d paired datasets per epsilon at n=%d and alpha=%.2f.",
          metadata$B, LOCALIZED_COMPARISON_N, LOCALIZED_COMPARISON_ALPHA),
  "The data distribution was `(1-epsilon) U([0,1]^2) + epsilon U([0.65,0.85]^2)`.",
  "Beta-tree was applied on the original uniform scale, using the existing weighted-Bonferroni construction, stopping threshold `4 log(n)`, and rejection rule.",
  "Projection-CvM used 64 fixed equally spaced directions. KSD used the existing Gaussian score, Gaussian RBF bandwidth rule, and 1,000 centered multinomial bootstrap replicates. Energy used the existing fixed-standard-Gaussian one-sample statistic.",
  "Projection-CvM, KSD, and Energy were applied after the known coordinate-wise `qnorm` transformation and used the existing fully specified N2(0,I2) implementations. Projection-CvM and Energy reused 9,999 independent calibrated null statistics. All Monte Carlo and bootstrap p-values used the plus-one correction.",
  "No null parameters were estimated. Competing-method power can depend on the chosen known transformation.", "",
  "## Validation", "",
  sprintf("Current-run validation passed: %s. Exact saved Beta-tree seeds, scores, decisions, and tree metadata were reused: %s.",
          current_validation$all_checks_passed %||% "not available",
          current_validation$exact_beta_decision_reuse %||% "not available"),
  if (length(pilot_validation)) sprintf(
    "The 50-replicate pilot invariance audit passed: %s. Maximum transformed-boundary, null-probability, and GOF-score discrepancies were %s, %s, and %s, respectively.",
    pilot_validation$beta_tree_invariance %||% "not available",
    pilot_validation$max_boundary_difference %||% "not available",
    pilot_validation$max_null_probability_difference %||% "not available",
    pilot_validation$max_absolute_score_difference %||% "not available"
  ) else "Pilot invariance validation report was not available when this summary was written.",
  sprintf("No endpoint clipping was used; the qnorm stability check passed: %s.",
          current_validation$qnorm_finite_without_clipping %||% "not available"), "",
  "## Results", "",
  paste0("Empirical type-I error at epsilon=0: ", paste(sprintf("%s %.3f", null_rows$method, null_rows$rejection_probability), collapse = "; "), "."),
  paste0("Highest empirical rejection probability by epsilon: ",
         paste(sprintf("epsilon %.2f: %s (%.3f)", best_rows$epsilon, best_rows$method,
                       best_rows$rejection_probability), collapse = "; "), "."),
  sprintf("Successful method evaluations: %d; failed evaluations: %d.",
          sum(aggregated$successful_replicates), sum(aggregated$failed_replicates)), "",
  "Exact Clopper-Pearson intervals, MCSEs, and median runtimes are in `aggregated_power.csv`; paired Beta-tree-minus-competitor differences are in `paired_comparisons.csv`.", "",
  "## Interpretation and limitations", "",
  "This comparison concerns global rejection power only. The competing procedures do not return spatial regions comparable to Beta-tree flagged rectangles, so no artificial precision, recall, or IoU quantities were computed.",
  "The finite grid and simulation size do not establish asymptotic dominance. Results should be interpreted for this null, affected rectangle, transformation, tuning, and sample size.", "",
  "## Computation", "",
  sprintf("Elapsed wall time was %.1f seconds using %d workers. KSD used %d centered multinomial bootstrap replicates; Projection-CvM and Energy used %d independent calibrated null statistics.",
          metadata$elapsed_seconds, metadata$workers, metadata$KSD_bootstraps,
          metadata$calibration_size),
  sprintf("Hardware reported by R: %s (%s %s), processor `%s`, %s logical and %s physical cores detected.",
          metadata$hardware$machine, metadata$hardware$operating_system,
          metadata$hardware$operating_system_release,
          metadata$hardware$processor_identifier,
          metadata$hardware$logical_cores_detected,
          metadata$hardware$physical_cores_detected),
  sprintf("R: %s; steinsampling: %s.", R.version.string,
          as.character(packageVersion("steinsampling")))
)
writeLines(markdown, paths[["markdown"]], useBytes = TRUE)
print(aggregated, row.names = FALSE, digits = 5)
