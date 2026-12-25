# SPDX-License-Identifier: AGPL-3.0-only
# Aggregate results, exact binomial intervals, LaTeX tables, and Markdown draft.

command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "contiguous_utils.R"))

args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "final_B1000"
raw_path <- file.path(RESULTS_ROOT, "raw", run_label, paste0("contiguous_raw_", run_label, ".rds"))
summary_dir <- file.path(RESULTS_ROOT, "summaries", run_label)
dir.create(summary_dir, recursive = TRUE, showWarnings = FALSE)
paths <- c(
  aggregated_rds = file.path(summary_dir, paste0("aggregated_", run_label, ".rds")),
  aggregated_csv = file.path(summary_dir, paste0("aggregated_", run_label, ".csv")),
  failures_csv = file.path(summary_dir, paste0("failures_", run_label, ".csv")),
  power_tex = file.path(summary_dir, paste0("manuscript_power_table_", run_label, ".tex")),
  size_tex = file.path(summary_dir, paste0("manuscript_size_table_", run_label, ".tex")),
  fixed_reference = file.path(summary_dir, "previous_fixed_location_reference.csv"),
  markdown = file.path(summary_dir, paste0("summary_findings_", run_label, ".md"))
)
if (!file.exists(raw_path)) stop("Missing raw results.")
if (any(file.exists(paths))) stop("Refusing to overwrite summary outputs.")
raw <- readRDS(raw_path)

groups <- split(raw, interaction(raw$n, raw$c, raw$method, drop = TRUE))
aggregated <- do.call(rbind, lapply(groups, function(x) {
  good <- x[!is.na(x$reject) & (is.na(x$error_message) | x$error_message == ""), ]
  rejections <- sum(good$reject)
  total <- nrow(good)
  p <- rejections / total
  ci <- binom.test(rejections, total, conf.level = 0.95)$conf.int
  data.frame(
    n = x$n[[1L]], c = x$c[[1L]], delta = x$delta[[1L]],
    alpha = x$alpha[[1L]], method = x$method[[1L]],
    replicates_planned = nrow(x), successful_replicates = total,
    failed_replicates = nrow(x) - total, rejections = rejections,
    rejection_probability = p,
    mcse = sqrt(p * (1 - p) / total),
    binomial_ci_95_lower = unname(ci[[1L]]),
    binomial_ci_95_upper = unname(ci[[2L]]),
    mean_runtime_seconds = mean(good$runtime_seconds),
    median_runtime_seconds = median(good$runtime_seconds),
    result_source = paste(sort(unique(good$result_source)), collapse = ";"),
    stringsAsFactors = FALSE
  )
}))
aggregated <- aggregated[order(aggregated$n, aggregated$c, match(aggregated$method, CONTIGUOUS_METHODS)), ]
rownames(aggregated) <- NULL
saveRDS(aggregated, paths[["aggregated_rds"]])
write.csv(aggregated, paths[["aggregated_csv"]], row.names = FALSE)
write.csv(raw[is.na(raw$reject) | (!is.na(raw$error_message) & raw$error_message != ""), ],
          paths[["failures_csv"]], row.names = FALSE)

old_agg <- read.csv(file.path(
  PROJECT_ROOT, "results", "gof_comparison", "summaries", "final_B1000",
  "aggregated_final_B1000.csv"
), stringsAsFactors = FALSE)
fixed_location <- old_agg[old_agg$alternative == "location" & old_agg$alpha == CONTIGUOUS_ALPHA, ]
write.csv(fixed_location, paths[["fixed_reference"]], row.names = FALSE)

wide_rows <- list()
idx <- 0L
for (n in CONTIGUOUS_SAMPLE_SIZES) for (c_value in CONTIGUOUS_C_GRID) {
  x <- aggregated[aggregated$n == n & aggregated$c == c_value, ]
  idx <- idx + 1L
  probs <- setNames(x$rejection_probability, x$method)
  wide_rows[[idx]] <- data.frame(
    n = n, c = c_value, delta = c_value / sqrt(n),
    Beta_tree = probs[["Beta-tree"]], Projection_CvM = probs[["Projection-CvM"]],
    KSD = probs[["KSD"]], Energy = probs[["Energy"]]
  )
}
wide <- do.call(rbind, wide_rows)
power_lines <- c(
  "\\begin{table}[htbp]", "\\centering",
  "\\caption{Empirical rejection probabilities under contiguous location alternatives $\\delta_n=c/\\sqrt{n}$ (1,000 replicates).}",
  "\\label{tab:contiguous-location-power}",
  "\\begin{tabular}{rrrcccc}", "\\hline",
  "$n$ & $c$ & $\\delta_n$ & Beta-tree & Projection-CvM & KSD & Energy \\\\",
  "\\hline",
  vapply(seq_len(nrow(wide)), function(i) sprintf(
    "%d & %g & %.4f & %.3f & %.3f & %.3f & %.3f \\\\",
    wide$n[[i]], wide$c[[i]], wide$delta[[i]], wide$Beta_tree[[i]],
    wide$Projection_CvM[[i]], wide$KSD[[i]], wide$Energy[[i]]
  ), character(1L)),
  "\\hline", "\\end{tabular}", "\\end{table}"
)
writeLines(power_lines, paths[["power_tex"]])

size <- aggregated[aggregated$c == 0, ]
size_lines <- c(
  "\\begin{table}[htbp]", "\\centering",
  "\\caption{Empirical type-I error under the fully specified $N_2(0,I_2)$ null (1,000 replicates).}",
  "\\label{tab:contiguous-location-size}",
  "\\begin{tabular}{rlccc}", "\\hline",
  "$n$ & Method & Rejection rate & MCSE & 95\\% binomial CI \\\\", "\\hline",
  vapply(seq_len(nrow(size)), function(i) sprintf(
    "%d & %s & %.3f & %.4f & [%.3f, %.3f] \\\\",
    size$n[[i]], size$method[[i]], size$rejection_probability[[i]], size$mcse[[i]],
    size$binomial_ci_95_lower[[i]], size$binomial_ci_95_upper[[i]]
  ), character(1L)),
  "\\hline", "\\end{tabular}", "\\end{table}"
)
writeLines(size_lines, paths[["size_tex"]])

markdown_rows <- vapply(seq_len(nrow(wide)), function(i) sprintf(
  "| %d | %g | %.4f | %.3f | %.3f | %.3f | %.3f |",
  wide$n[[i]], wide$c[[i]], wide$delta[[i]], wide$Beta_tree[[i]],
  wide$Projection_CvM[[i]], wide$KSD[[i]], wide$Energy[[i]]
), character(1L))
writeLines(c(
  "# Contiguous Gaussian location-alternative results",
  "",
  "Empirical rejection probabilities for `delta_n = c/sqrt(n)`:", "",
  "| n | c | delta | Beta-tree | Projection-CvM | KSD | Energy |",
  "|---:|---:|---:|---:|---:|---:|---:|",
  markdown_rows,
  "",
  paste0("Successful method evaluations: ", sum(aggregated$successful_replicates),
         "; failed method evaluations: ", sum(aggregated$failed_replicates), "."),
  "",
  "The c=0 rows reuse the exactly compatible previous null results. Positive-c rows are newly simulated without interpolation. Finite-sample rejection probabilities are empirical findings and are not claims of asymptotic power or consistency."
), paths[["markdown"]])
print(aggregated, row.names = FALSE, digits = 5)

