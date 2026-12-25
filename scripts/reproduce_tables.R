# SPDX-License-Identifier: AGPL-3.0-only
# Regenerate selected manuscript-ready tables from saved Stage 4 summaries.
# No simulation runner, calibration builder, or mixture fitter is called.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args)) args[[1L]] else
  file.path("reproduced_results", "stage4", "recalculated_run8")
if (!dir.exists(input_dir)) stop("Missing validated Stage 4 input directory: ", input_dir)
run_tag <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_dir <- file.path("reproduced_results", "stage4", paste0("tables_", run_tag))
if (dir.exists(out_dir)) stop("Refusing to overwrite existing table outputs: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
write_csv <- function(x, name) {
  path <- file.path(out_dir, name)
  if (file.exists(path)) stop("Refusing to overwrite: ", path)
  write.csv(x, path, row.names = FALSE)
}
write_tex <- function(x, name) {
  path <- file.path(out_dir, name)
  if (file.exists(path)) stop("Refusing to overwrite: ", path)
  writeLines(x, path)
}
row_end <- function(x) paste0(x, intToUtf8(92L), intToUtf8(92L))
fmt <- function(x, digits = 3L) formatC(x, digits = digits, format = "f")

mc <- read.csv(file.path(input_dir, "corrected_mc_summary.csv"), stringsAsFactors = FALSE)
mc_wide <- do.call(rbind, lapply(sort(unique(mc$m_over_n)), function(ratio) {
  z <- mc[mc$m_over_n == ratio, ]; ti <- z[z$condition == "type_I", ]; pw <- z[z$condition == "power", ]
  data.frame(m_over_n = ratio, m = z$m[[1L]], type_I = ti$rejection_probability,
             type_I_mcse = ti$mcse, type_I_ci_lower = ti$ci95_lower,
             type_I_ci_upper = ti$ci95_upper, power = pw$rejection_probability,
             power_mcse = pw$mcse, power_ci_lower = pw$ci95_lower,
             power_ci_upper = pw$ci95_upper,
             median_runtime_seconds = median(z$median_runtime_seconds))
}))
write_csv(mc_wide, "corrected_monte_carlo_table.csv")
mc_lines <- c("\\begin{table}[htbp]", "\\centering",
  "\\caption{Corrected Monte Carlo sample-size sensitivity (1,000 replicates).}",
  "\\label{tab:stage4-mc-sensitivity}", "\\begin{tabular}{rrrrr}", "\\hline",
  row_end("$m/n$ & $m$ & Type-I error & Power & Median runtime (s)"), "\\hline",
  vapply(seq_len(nrow(mc_wide)), function(i) row_end(sprintf("%g & %s & %s & %s & %s",
    mc_wide$m_over_n[i], format(mc_wide$m[i], big.mark = ","), fmt(mc_wide$type_I[i]),
    fmt(mc_wide$power[i]), fmt(mc_wide$median_runtime_seconds[i]))), character(1L)),
  "\\hline", "\\end{tabular}", "\\end{table}")
write_tex(mc_lines, "corrected_monte_carlo_table.tex")

cont <- read.csv(file.path(input_dir, "contiguous_summary.csv"), stringsAsFactors = FALSE)
write_csv(cont, "contiguous_alternatives_table.csv")
cont_lines <- c("\\begin{table}[htbp]", "\\centering",
  "\\caption{Empirical rejection probabilities under contiguous Gaussian location alternatives (1,000 replicates).}",
  "\\label{tab:stage4-contiguous}", "\\begin{tabular}{rrrcrrr}", "\\hline",
  row_end("$n$ & $c$ & $\\delta_n$ & Method & Rejections & Rate & MCSE"), "\\hline",
  vapply(seq_len(nrow(cont)), function(i) row_end(sprintf("%d & %g & %.4f & %s & %d & %.3f & %.4f",
    cont$n[i], cont$c[i], cont$delta[i], cont$method[i], cont$rejections[i],
    cont$rejection_probability[i], cont$mcse[i])), character(1L)),
  "\\hline", "\\end{tabular}", "\\end{table}")
write_tex(cont_lines, "contiguous_alternatives_table.tex")

mix <- read.csv(file.path(input_dir, "experiment_A_recalculated_summary.csv"), stringsAsFactors = FALSE)
write_csv(mix, "experiment_A_candidate_range_table.csv")
mix_lines <- c("\\begin{table}[htbp]", "\\centering",
  "\\caption{Candidate-range sensitivity for Gaussian mixture selection (1,000 replicates per setting).}",
  "\\label{tab:stage4-mixture-range}", "\\begin{tabular}{llrrrr}", "\\hline",
  row_end("Setting & Candidate range & Recovery & Score one & Mean selected & Changed vs. baseline"), "\\hline",
  vapply(seq_len(nrow(mix)), function(i) row_end(sprintf("%s & %s & %.3f & %.3f & %.3f & %.3f",
    mix$setting[i], mix$candidate_range[i], mix$recovery_probability[i],
    mix$score_one_frequency[i], mix$mean_selected[i], mix$paired_changed[i])), character(1L)),
  "\\hline", "\\end{tabular}", "\\end{table}")
write_tex(mix_lines, "experiment_A_candidate_range_table.tex")
writeLines(c("Generated from validated saved replicate results.",
             paste0("Input directory: ", normalizePath(input_dir, winslash = "/")),
             "No simulation, calibration, or mixture fitting was performed."),
           file.path(out_dir, "README.txt"))
cat("Tables written to", normalizePath(out_dir, winslash = "/"), "\n")
