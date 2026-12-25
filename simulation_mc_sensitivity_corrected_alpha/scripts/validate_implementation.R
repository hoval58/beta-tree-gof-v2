# SPDX-License-Identifier: AGPL-3.0-only
# Numerical validation of corrected allocation and monotonicity.

command_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", command_args, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
source(file.path(script_dir, "corrected_alpha_utils.R"))

dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
output_path <- file.path(RESULTS_DIR, "implementation_validation.txt")
if (file.exists(output_path)) stop("Refusing to overwrite existing validation output.")

tol <- 1e-12
lines <- character()
checks <- logical()
add_check <- function(name, value, detail = "") {
  checks[[name]] <<- isTRUE(value)
  lines <<- c(lines, sprintf("%s=%s%s", name, isTRUE(value), detail))
}

for (replicate_id in 1:3) {
  X <- beta_sampler(N_OBS, PARAM_BETA2_3, seed = data_seed(replicate_id))
  old_hist <- build_previous_histogram(X)
  new_hist <- build_corrected_histogram(X)
  budgets <- check_family_budgets(new_hist)

  d <- ncol(X)
  unchanged_columns <- c(seq_len(2L * d + 1L), 2L * d + 4L, 2L * d + 5L)
  tree_same <- identical(
    unname(old_hist[, unchanged_columns, drop = FALSE]),
    unname(new_hist[, unchanged_columns, drop = FALSE])
  )

  pool <- make_nested_mc_pool(PARAM_BETA2_3, replicate_id)$samples
  old_counts <- count_tree_nodes(attr(old_hist, "kdtree"), pool, seq_len(max(M_GRID)))
  new_counts <- count_tree_nodes(attr(new_hist, "kdtree"), pool, seq_len(max(M_GRID)))

  add_check(paste0("rep", replicate_id, "_beta_budget"), budgets$checks[["beta_tree_sum_0.05"]],
            sprintf(" value=%.17g", budgets$beta_sum))
  add_check(paste0("rep", replicate_id, "_cp_budget"), budgets$checks[["cp_sum_0.05"]],
            sprintf(" value=%.17g", budgets$cp_sum))
  add_check(paste0("rep", replicate_id, "_combined_budget"), budgets$checks[["combined_sum_0.10"]],
            sprintf(" value=%.17g", budgets$combined))
  add_check(paste0("rep", replicate_id, "_identical_family_levels"), budgets$checks[["identical_rectangle_levels"]])
  add_check(paste0("rep", replicate_id, "_tree_unchanged"), tree_same)
  add_check(paste0("rep", replicate_id, "_counts_unchanged"), identical(old_counts, new_counts))

  for (m in M_GRID) {
    old_eval <- evaluate_mc_gof(old_hist, pool, m, rectangle_levels(old_hist))
    new_eval <- evaluate_mc_gof(new_hist, pool, m, rectangle_levels(new_hist))
    beta_wider <- all(new_eval$data_lower <= old_eval$data_lower + tol) &&
      all(new_eval$data_upper >= old_eval$data_upper - tol)
    cp_wider <- all(new_eval$mc_lower <= old_eval$mc_lower + tol) &&
      all(new_eval$mc_upper >= old_eval$mc_upper - tol)
    monotone <- !new_eval$rejected || old_eval$rejected
    finite_values <- all(is.finite(c(
      new_eval$data_lower, new_eval$data_upper,
      new_eval$mc_lower, new_eval$mc_upper
    )))
    prefix <- paste0("rep", replicate_id, "_m", m)
    add_check(paste0(prefix, "_beta_intervals_wider"), beta_wider)
    add_check(paste0(prefix, "_cp_intervals_wider"), cp_wider)
    add_check(paste0(prefix, "_rejection_monotone"), monotone,
              sprintf(" old=%s corrected=%s", old_eval$rejected, new_eval$rejected))
    add_check(paste0(prefix, "_finite"), finite_values)
  }
}

lines <- c(
  "Previous allocation: 0.10 Beta-tree + 0.10 Clopper-Pearson; bound <= 0.20",
  "Corrected allocation: 0.05 Beta-tree + 0.05 Clopper-Pearson; bound <= 0.10",
  lines,
  paste0("all_checks_passed=", all(checks))
)
writeLines(lines, output_path)
cat(paste(lines, collapse = "\n"), "\n")
if (!all(checks)) stop("Corrected implementation validation failed.")

