# SPDX-License-Identifier: AGPL-3.0-only
# Validate design, exact reuse, qnorm stability, calibration, pairing, and invariance.

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1L]])))
source(file.path(script_dir, "localized_comparison_utils.R"))
args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "pilot_B50"
B_expected <- if (length(args) >= 2L) as.integer(args[[2L]]) else 50L
raw_dir <- file.path(RESULTS_ROOT, "raw", run_label)
raw_path <- file.path(raw_dir, paste0("localized_comparison_raw_", run_label, ".rds"))
diagnostic_path <- file.path(raw_dir, paste0("invariance_diagnostics_", run_label, ".csv"))
report_dir <- file.path(RESULTS_ROOT, "validation")
dir.create(report_dir, recursive = TRUE, showWarnings = FALSE)
report_path <- file.path(report_dir, paste0("validation_", run_label, ".txt"))
if (!file.exists(raw_path) || !file.exists(diagnostic_path)) stop("Run output is incomplete.")
if (file.exists(report_path)) stop("Refusing to overwrite validation report.")
raw <- readRDS(raw_path)
diagnostic <- read.csv(diagnostic_path, stringsAsFactors = FALSE, na.strings = character())
calibration <- load_localized_comparison_calibration()
previous <- load_previous_localized_beta(B_expected)

dataset_groups <- split(raw, interaction(raw$epsilon, raw$replicate, drop = TRUE))
four_paired <- all(vapply(dataset_groups, function(x) {
  nrow(x) == 4L && identical(sort(x$method), sort(LOCALIZED_COMPARISON_METHODS)) &&
    length(unique(x$seed)) == 1L && length(unique(x$uniform_fingerprint)) == 1L &&
    length(unique(x$transformed_fingerprint)) == 1L
}, logical(1L)))

beta <- raw[raw$method == "Beta-tree", ]
old <- previous[, c("replicate", "epsilon", "seed", "reject", "beta_tree_score",
                    "number_of_tree_nodes", "number_of_significant_regions")]
matched <- merge(beta, old, by = c("replicate", "epsilon"), suffixes = c("_new", "_old"), all = TRUE)
competitors <- raw[raw$method != "Beta-tree", ]
finite_p <- is.finite(competitors$p_value)
calibrated <- competitors$method %in% c("Projection-CvM", "Energy") & finite_p
bootstrapped <- competitors$method == "KSD" & finite_p
expected_keys <- expand.grid(
  epsilon = LOCALIZED_COMPARISON_EPSILONS, replicate = seq_len(B_expected),
  method = LOCALIZED_COMPARISON_METHODS, KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
key_id <- function(x) paste(sprintf("%.2f", x$epsilon), x$replicate, x$method, sep = "|")
missing_keys <- setdiff(key_id(expected_keys), key_id(raw))
duplicate_keys <- sum(duplicated(key_id(raw)))
dataset_group_sizes <- table(interaction(raw$epsilon, raw$replicate, drop = TRUE))

invariance_columns <- c(
  "tree_structure_match", "node_count_match", "region_counts_match",
  "max_transformed_boundary_difference", "max_nonboundary_tree_difference",
  "max_null_probability_difference", "accepted_regions_match", "score_difference",
  "rejection_match", "significant_region_count_match", "saved_seed_match",
  "saved_score_difference", "saved_rejection_match"
)
invariance_available <- all(invariance_columns %in% names(diagnostic))
invariance_ok <- if (!invariance_available) NA else all(
  diagnostic$tree_structure_match & diagnostic$node_count_match &
    diagnostic$region_counts_match & diagnostic$accepted_regions_match &
    diagnostic$rejection_match & diagnostic$significant_region_count_match &
    diagnostic$saved_seed_match & diagnostic$saved_rejection_match &
    diagnostic$max_transformed_boundary_difference < 1e-12 &
    diagnostic$max_nonboundary_tree_difference < 1e-14 &
    diagnostic$max_null_probability_difference < 1e-12 &
    abs(diagnostic$score_difference) < 1e-15 &
    abs(diagnostic$saved_score_difference) < 1e-15
)

checks <- c(
  expected_rows = nrow(raw) == B_expected * length(LOCALIZED_COMPARISON_EPSILONS) * 4L,
  exact_unique_replicate_method_keys = duplicate_keys == 0L && length(missing_keys) == 0L,
  exactly_four_rows_per_dataset = length(dataset_group_sizes) ==
    B_expected * length(LOCALIZED_COMPARISON_EPSILONS) && all(dataset_group_sizes == 4L),
  expected_diagnostic_rows = nrow(diagnostic) == B_expected * length(LOCALIZED_COMPARISON_EPSILONS),
  exact_configuration_grid = identical(sort(unique(raw$epsilon)), LOCALIZED_COMPARISON_EPSILONS) &&
    all(raw$n == LOCALIZED_COMPARISON_N) && all(raw$alpha == LOCALIZED_COMPARISON_ALPHA),
  exact_region = all(raw$A_xmin == .65 & raw$A_xmax == .85 & raw$A_ymin == .65 & raw$A_ymax == .85),
  localized_component_generation_valid = all(diagnostic$localized_component_points_inside_A) &&
    all(diagnostic$localized_component_count[diagnostic$epsilon == 0] == 0L),
  four_methods_share_each_dataset = four_paired,
  no_uniform_endpoints = all(raw$qnorm_values_le_zero == 0L & raw$qnorm_values_ge_one == 0L),
  qnorm_finite_without_clipping = all(diagnostic$transformed_all_finite %in% TRUE) &&
    all(is.na(diagnostic$transform_error) | !nzchar(diagnostic$transform_error)) &&
    all(grepl("no clipping", raw$transform[raw$method != "Beta-tree"], fixed = TRUE)) &&
    max(diagnostic$max_qnorm_roundtrip_difference) < 1e-14,
  generated_seeds_match_saved = all(diagnostic$generated_seed_matches_saved),
  exact_beta_seed_reuse = nrow(matched) == B_expected * length(LOCALIZED_COMPARISON_EPSILONS) &&
    all(matched$seed_new == matched$seed_old),
  exact_beta_decision_reuse = all(matched$reject_new == matched$reject_old),
  exact_beta_score_reuse = all(abs(matched$beta_tree_score_new - matched$beta_tree_score_old) < 1e-15),
  exact_beta_tree_metadata_reuse = all(matched$number_of_tree_nodes_new == matched$number_of_tree_nodes_old) &&
    all(matched$number_of_significant_regions_new == matched$number_of_significant_regions_old),
  calibration_counts_correct = length(calibration$Projection_CvM) == 9999L && length(calibration$Energy) == 9999L,
  projection_and_energy_calibration_recorded = all(
    competitors$inner_calibration_replicates[competitors$method %in% c("Projection-CvM", "Energy")] == 9999L
  ),
  ksd_bootstraps_recorded = all(competitors$inner_calibration_replicates[competitors$method == "KSD"] == 1000L),
  plus_one_calibration_pvalues = all(abs(competitors$p_value[calibrated] * 10000 -
                                                round(competitors$p_value[calibrated] * 10000)) < 1e-10),
  plus_one_ksd_pvalues = all(abs(competitors$p_value[bootstrapped] * 1001 -
                                        round(competitors$p_value[bootstrapped] * 1001)) < 1e-10),
  rejection_rule_consistent = all(competitors$reject[finite_p] ==
                                    (competitors$p_value[finite_p] <= LOCALIZED_COMPARISON_ALPHA)),
  no_parameter_estimation = !any(grepl("estimate|fitted", competitors$tuning, ignore.case = TRUE)),
  steinsampling_version_0_1_2 = as.character(packageVersion("steinsampling")) == "0.1.2",
  no_missing_decisions = !any(is.na(raw$reject)),
  no_failed_rows = !any(nzchar(raw$error_message)),
  finite_nonnegative_runtimes = all(is.finite(raw$runtime_seconds) & raw$runtime_seconds >= 0)
)
if (invariance_available) checks <- c(checks, beta_tree_invariance = invariance_ok)

aggregated_path <- file.path(RESULTS_ROOT, "summaries", run_label, "aggregated_power.csv")
paired_path <- file.path(RESULTS_ROOT, "summaries", run_label, "paired_comparisons.csv")
if (file.exists(aggregated_path) && file.exists(paired_path)) {
  aggregated <- read.csv(aggregated_path, stringsAsFactors = FALSE)
  expected_mcse <- sqrt(aggregated$rejection_probability *
                          (1 - aggregated$rejection_probability) /
                          aggregated$successful_replicates)
  mcse_ok <- all(is.finite(expected_mcse) & abs(expected_mcse - aggregated$mcse) < 1e-14)
  paired <- read.csv(paired_path, stringsAsFactors = FALSE)
  paired_expected <- list()
  k <- 0L
  for (eps in LOCALIZED_COMPARISON_EPSILONS) {
    beta_rows <- raw[raw$epsilon == eps & raw$method == "Beta-tree", ]
    for (method_name in LOCALIZED_COMPARISON_METHODS[-1L]) {
      other_rows <- raw[raw$epsilon == eps & raw$method == method_name, ]
      joined <- merge(beta_rows, other_rows, by = "replicate", suffixes = c("_beta", "_other"))
      good <- !is.na(joined$reject_beta) & !is.na(joined$reject_other) &
        !nzchar(joined$error_message_beta) & !nzchar(joined$error_message_other)
      joined <- joined[good, ]
      delta <- as.numeric(joined$reject_beta) - as.numeric(joined$reject_other)
      k <- k + 1L
      paired_expected[[k]] <- data.frame(
        epsilon = eps, competitor = method_name,
        jointly_successful_replicates = nrow(joined),
        paired_difference = if (nrow(joined)) mean(delta) else NA_real_,
        paired_mcse = if (nrow(joined) > 1L) sd(delta) / sqrt(nrow(joined)) else NA_real_,
        beta_only_rejections = if (nrow(joined)) sum(joined$reject_beta & !joined$reject_other) else NA_integer_,
        competitor_only_rejections = if (nrow(joined)) sum(!joined$reject_beta & joined$reject_other) else NA_integer_,
        stringsAsFactors = FALSE
      )
    }
  }
  paired_expected <- do.call(rbind, paired_expected)
  row_key <- function(x) paste(sprintf("%.2f", x$epsilon), x$competitor, sep = "|")
  paired <- paired[match(row_key(paired_expected), row_key(paired)), ]
  paired_ok <- nrow(paired) == nrow(paired_expected) &&
    all(paired$jointly_successful_replicates == paired_expected$jointly_successful_replicates) &&
    all(abs(paired$paired_difference - paired_expected$paired_difference) < 1e-14) &&
    all(abs(paired$paired_mcse - paired_expected$paired_mcse) < 1e-14) &&
    all(paired$beta_only_rejections == paired_expected$beta_only_rejections) &&
    all(paired$competitor_only_rejections == paired_expected$competitor_only_rejections)
  checks <- c(checks, mcse_correct = mcse_ok, paired_comparisons_correct = paired_ok)
}

lines <- c(
  sprintf("run_label=%s", run_label), sprintf("B_expected=%d", B_expected),
  sprintf("simulated_datasets=%d", length(dataset_group_sizes)),
  sprintf("method_level_rows=%d", nrow(raw)),
  sprintf("unique_replicate_method_keys=%d", length(unique(key_id(raw)))),
  sprintf("duplicate_replicate_method_keys=%d", duplicate_keys),
  sprintf("missing_replicate_method_keys=%d", length(missing_keys)),
  sprintf("failed_or_missing_method_rows=%d", sum(is.na(raw$reject) | nzchar(raw$error_message))),
  paste(names(checks), checks, sep = "="),
  sprintf("minimum_uniform_value=%.17g", min(diagnostic$minimum_uniform_value)),
  sprintf("maximum_uniform_value=%.17g", max(diagnostic$maximum_uniform_value)),
  sprintf("max_qnorm_roundtrip_difference=%.17g", max(diagnostic$max_qnorm_roundtrip_difference)),
  sprintf("invariance_diagnostics_available=%s", invariance_available),
  if (invariance_available) sprintf("max_boundary_difference=%.17g", max(diagnostic$max_transformed_boundary_difference)) else NULL,
  if (invariance_available) sprintf("max_null_probability_difference=%.17g", max(diagnostic$max_null_probability_difference)) else NULL,
  if (invariance_available) sprintf("max_absolute_score_difference=%.17g", max(abs(diagnostic$score_difference))) else NULL,
  sprintf("calibration_rows_n500=%d", length(calibration$Projection_CvM)),
  sprintf("steinsampling_version=%s", as.character(packageVersion("steinsampling"))),
  paste0("all_checks_passed=", all(checks))
)
writeLines(lines, report_path)
cat(paste(lines, collapse = "\n"), "\n")
if (!all(checks)) stop("Localized-comparison validation failed.")
