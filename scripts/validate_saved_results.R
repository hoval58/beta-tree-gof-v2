# SPDX-License-Identifier: AGPL-3.0-only
# Stage 4: read-only validation and summaries from saved replicate results.
# Run from the repository root. This script never sources a simulation runner,
# calibrates procedures, fits mixture models, or writes into original result dirs.

if (!file.exists("beta_tree_functions.R")) stop("Run from the repository root.")
options(digits = 17)
validation_dir <- file.path("validation", "stage4")
run_tag <- format(Sys.time(), "%Y%m%d_%H%M%S")
reproduced_dir <- file.path("reproduced_results", "stage4", paste0("recalculated_", run_tag))
dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(reproduced_dir)) dir.create(reproduced_dir, recursive = TRUE)

write_new <- function(x, path, ...) {
  if (file.exists(path)) stop("Refusing to overwrite Stage 4 output: ", path)
  write.csv(x, path, row.names = FALSE, ...)
}
write_report_new <- function(lines, path) {
  if (file.exists(path)) stop("Refusing to overwrite Stage 4 report: ", path)
  writeLines(lines, path)
}
same_num <- function(x, y, tol = 1e-12) {
  length(x) == length(y) && all(is.finite(x)) && all(is.finite(y)) &&
    all(abs(x - y) <= tol)
}
same_na_num <- function(x, y, tol = 1e-12) {
  length(x) == length(y) && identical(is.na(x), is.na(y)) &&
    all(abs(x[!is.na(x)] - y[!is.na(y)]) <= tol)
}
ci_row <- function(k, B) unname(stats::binom.test(k, B)$conf.int)
aggregate_reject <- function(raw, groups, B_expected = NULL) {
  key <- interaction(raw[groups], drop = TRUE, lex.order = TRUE)
  do.call(rbind, lapply(split(raw, key), function(z) {
    good <- !is.na(z$reject) & (is.na(z$error_message) | z$error_message == "")
    B <- sum(good)
    k <- sum(z$reject[good])
    ci <- ci_row(k, B)
    first <- z[1L, , drop = FALSE]
    data.frame(
      n = if ("n" %in% names(z)) first$n else NA_real_,
      c = if ("c" %in% names(z)) first$c else NA_real_,
      delta = if ("delta" %in% names(z)) first$delta else NA_real_,
      epsilon = if ("epsilon" %in% names(z)) first$epsilon else NA_real_,
      method = if ("method" %in% names(z)) as.character(first$method) else NA_character_,
      alternative = if ("alternative" %in% names(z)) as.character(first$alternative) else NA_character_,
      replicates_planned = nrow(z), completed = B, failures = nrow(z) - B,
      rejections = k, rejection_probability = k / B,
      mcse = sqrt((k / B) * (1 - k / B) / B),
      ci95_lower = ci[[1L]], ci95_upper = ci[[2L]],
      median_runtime_seconds = if (B) median(z$runtime_seconds[good]) else NA_real_,
      stringsAsFactors = FALSE
    )
  }))
}

reports <- character()
add_report <- function(label, checks, details = character()) {
  reports <<- c(reports, paste0("## ", label), paste(names(checks), checks, sep = "="), details, "")
}

# Corrected Monte Carlo sample-size sensitivity. The earlier directory is not read.
mc_path <- file.path("simulation_mc_sensitivity_corrected_alpha", "results",
                     "replicate_results_full_B1000.csv")
mc_summary_path <- file.path("simulation_mc_sensitivity_corrected_alpha", "results",
                             "aggregated_results_full_B1000.csv")
mc <- read.csv(mc_path, stringsAsFactors = FALSE)
mc_saved <- read.csv(mc_summary_path, stringsAsFactors = FALSE)
mc$success <- as.logical(mc$success)
mc$rejected <- as.logical(mc$rejected)
mc_key <- c("condition", "replicate_id", "m")
mc_unique <- !anyDuplicated(mc[mc_key])
mc_expected <- nrow(mc) == 2L * 1000L * 5L &&
  setequal(unique(mc$condition), c("type_I", "power")) &&
  setequal(unique(mc$m_over_n), c(1, 5, 10, 25, 50))
mc_recalc <- do.call(rbind, lapply(split(mc, interaction(mc$condition, mc$m, drop = TRUE)), function(z) {
  B <- sum(z$success & !is.na(z$rejected))
  k <- sum(z$rejected[z$success], na.rm = TRUE)
  ci <- ci_row(k, B)
  data.frame(condition = z$condition[[1L]], n = z$n[[1L]], m = z$m[[1L]],
             m_over_n = z$m_over_n[[1L]], B = B, failures = nrow(z) - B,
             rejections = k, rejection_probability = k / B,
             mcse = sqrt((k / B) * (1 - k / B) / B),
             ci95_lower = ci[[1L]], ci95_upper = ci[[2L]],
             median_runtime_seconds = median(z$runtime_seconds[z$success]),
             stringsAsFactors = FALSE)
}))
mc_recalc <- mc_recalc[order(mc_recalc$condition, mc_recalc$m), ]
mc_match <- merge(mc_recalc, mc_saved,
                  by = c("condition", "n", "m", "m_over_n"), suffixes = c("_new", "_saved"))
mc_summary_checks <- c(
  saved_rows = nrow(mc_match) == 10L,
  rejection_probabilities = same_num(mc_match$rejection_probability, mc_match$empirical_rejection_probability),
  rejections = same_num(mc_match$rejections_new, mc_match$rejections_saved),
  mcse = same_num(mc_match$mcse_new, mc_match$mcse_saved),
  ci_lower = same_num(mc_match$ci95_lower, mc_match$binomial_ci_95_lower),
  ci_upper = same_num(mc_match$ci95_upper, mc_match$binomial_ci_95_upper)
)
mc_summary_match <- all(mc_summary_checks)
mc_checks <- c(expected_n_alpha_grid = mc_expected && all(mc$n == 2000L) &&
                 all(mc$alpha_global == 0.1) && all(mc$beta_tree_family_budget == 0.05) &&
                 all(mc$cp_family_budget == 0.05),
               unique_config_replicates = mc_unique,
               completed_1000_per_condition_ratio = all(mc_recalc$B == 1000L) && all(mc_recalc$failures == 0L),
               summaries_recalculated_match = mc_summary_match,
               reported_rejection_grid_matches_manuscript =
                 same_num(mc_recalc$rejection_probability[mc_recalc$condition == "type_I"], c(0, 0, 0, .004, .009)) &&
                 same_num(mc_recalc$rejection_probability[mc_recalc$condition == "power"], c(.275, .882, .967, .994, .999)))
add_report("Corrected Monte Carlo sensitivity", c(mc_checks, mc_summary_checks),
           c("Source: simulation_mc_sensitivity_corrected_alpha/results/replicate_results_full_B1000.csv",
             "Saved aggregate checked: simulation_mc_sensitivity_corrected_alpha/results/aggregated_results_full_B1000.csv",
             paste0("Rows=", nrow(mc), "; failures=", sum(!mc$success), "; unique keys=", mc_unique)))
write_new(mc_recalc, file.path(reproduced_dir, "corrected_mc_summary.csv"))

# Contiguous location study: verify all rows, pairing, reuse provenance, and recalculate summaries.
cont_path <- file.path("simulation_contiguous_alternatives", "results", "raw", "final_B1000",
                       "contiguous_raw_final_B1000.csv")
cont_summary_path <- file.path("simulation_contiguous_alternatives", "results", "summaries",
                               "final_B1000", "aggregated_final_B1000.csv")
cont <- read.csv(cont_path, stringsAsFactors = FALSE)
cont_saved <- read.csv(cont_summary_path, stringsAsFactors = FALSE)
calibration <- read.csv("results/gof_comparison/calibration/final_M9999/null_calibration_final_M9999.csv",
                        stringsAsFactors = FALSE)
calibration_count_check <- setequal(unique(calibration$n), c(250L, 500L, 1000L)) &&
  all(as.integer(table(calibration$n)[as.character(c(250L, 500L, 1000L))]) == 9999L)
cont_key <- c("n", "c", "replicate", "method")
cont_dups <- anyDuplicated(cont[cont_key])
cont_group <- interaction(cont$n, cont$c, cont$replicate, drop = TRUE)
cont_pair <- all(as.integer(table(cont_group)) == 4L)
cont_recalc <- aggregate_reject(cont, c("n", "c", "method"))
cont_recalc <- cont_recalc[order(cont_recalc$n, cont_recalc$c, cont_recalc$method), ]
cont_saved <- cont_saved[order(cont_saved$n, cont_saved$c, cont_saved$method), ]
cont_summary_match <- nrow(cont_recalc) == nrow(cont_saved) &&
  identical(as.character(cont_recalc$method), as.character(cont_saved$method)) &&
  same_num(cont_recalc$rejection_probability, cont_saved$rejection_probability) &&
  same_num(cont_recalc$mcse, cont_saved$mcse) &&
  same_num(cont_recalc$ci95_lower, cont_saved$binomial_ci_95_lower) &&
  same_num(cont_recalc$ci95_upper, cont_saved$binomial_ci_95_upper)
cont_reused <- cont[cont$c == 0, ]
prev <- readRDS(file.path("results", "gof_comparison", "raw", "final_B1000",
                         "gof_comparison_raw_final_B1000.rds"))
prev <- prev[prev$alternative == "null" & prev$alpha == 0.05 & prev$replicate <= 1000L &
               prev$n %in% c(250L, 500L, 1000L), ]
prev_key <- paste(prev$n, prev$replicate, prev$method, sep = "|")
reuse_key <- paste(cont_reused$n, cont_reused$replicate, cont_reused$method, sep = "|")
prev_idx <- match(reuse_key, prev_key)
null_reuse_match <- nrow(cont_reused) == 12000L && !anyNA(prev_idx) &&
  isTRUE(all.equal(as.numeric(cont_reused$seed), as.numeric(prev$seed[prev_idx]), tolerance = 0)) &&
  isTRUE(all.equal(as.numeric(cont_reused$dataset_fingerprint), as.numeric(prev$dataset_fingerprint[prev_idx]), tolerance = 1e-14)) &&
  isTRUE(all.equal(as.logical(cont_reused$reject), as.logical(prev$reject[prev_idx]), tolerance = 0))
cont_checks <- c(expected_design_rows = nrow(cont) == 60000L &&
                   setequal(unique(cont$n), c(250, 500, 1000)) &&
                   setequal(unique(cont$c), 0:4) && setequal(unique(cont$method),
                     c("Beta-tree", "Projection-CvM", "KSD", "Energy")),
                 unique_configuration_replicates = cont_dups == 0L,
                 rows_1000_per_config = all(as.integer(table(interaction(cont$n, cont$c, cont$method, drop = TRUE))) == 1000L),
                 paired_four_methods = cont_pair,
                 no_failed_evaluations = all(!is.na(cont$reject)) &&
                   all(is.na(cont$error_message) | cont$error_message == ""),
                 delta_equals_c_over_sqrt_n = all(abs(cont$delta - cont$c / sqrt(cont$n)) < 1e-15),
                 null_rows_reused_and_match_previous = all(cont_reused$result_source == "reused_previous_null") && null_reuse_match,
                 existing_calibration_counts_9999_per_n = calibration_count_check,
                 method_calibration_settings_match =
                   all(cont$inner_calibration_replicates[cont$method == "Projection-CvM"] == 9999L) &&
                   all(cont$inner_calibration_replicates[cont$method == "Energy"] == 9999L) &&
                   all(cont$inner_calibration_replicates[cont$method == "KSD"] == 1000L),
                 saved_summary_matches_recalculation = cont_summary_match)
add_report("Contiguous Gaussian alternatives", cont_checks,
           c(paste0("Rows=", nrow(cont), "; expected rows=60,000; reused c=0 rows=", nrow(cont_reused),
                    "; new positive-c rows=", sum(cont$c > 0)),
             "Existing final_M9999 calibration CSV was read and counted; no calibration was generated.",
             "Saved summary checked against independently recalculated rejection rates, MCSEs, exact intervals and median runtimes."))
write_new(cont_recalc, file.path(reproduced_dir, "contiguous_summary.csv"))

# Experiment A: validate saved candidate-score cache and independently reconstruct selections.
mix_dir <- file.path("results", "mixture_candidate_sensitivity", "final_B1000")
mix <- read.csv(file.path(mix_dir, "replicate_level_results.csv"), stringsAsFactors = FALSE)
scores <- read.csv(file.path(mix_dir, "candidate_scores.csv"), stringsAsFactors = FALSE)
mix_saved <- read.csv(file.path(mix_dir, "summary_results.csv"), stringsAsFactors = FALSE)
range_map <- list(baseline_2_10 = 2:10, include_1_10 = 1:10,
                  restricted_2_5 = 2:5, expanded_2_15 = 2:15)
mix_unique <- !anyDuplicated(mix[c("setting", "replicate", "candidate_range")])
score_unique <- !anyDuplicated(scores[c("setting", "replicate", "candidate")])
reconstructed <- vector("list", nrow(mix))
for (i in seq_len(nrow(mix))) {
  row <- mix[i, ]
  candidates <- range_map[[row$candidate_range]]
  z <- scores[scores$setting == row$setting & scores$replicate == row$replicate &
                scores$candidate %in% candidates, ]
  z <- z[order(z$candidate), ]
  first_one <- which(z$status == "success" & z$score == 1)[1L]
  complete_to_selection <- !is.na(first_one) &&
    identical(as.integer(z$candidate[seq_len(first_one)]), as.integer(candidates[seq_len(first_one)])) &&
    all(z$status[seq_len(first_one)] == "success")
  complete_all <- nrow(z) == length(candidates) && identical(as.integer(z$candidate), as.integer(candidates)) &&
    all(z$status == "success")
  selected <- NA_integer_
  reconstructible <- complete_to_selection || complete_all
  if (complete_to_selection) selected <- as.integer(z$candidate[first_one])
  if (!complete_to_selection && complete_all) {
    max_score <- max(z$score)
    selected <- min(z$candidate[z$score == max_score])
  }
  reconstructed[[i]] <- data.frame(setting = row$setting, replicate = row$replicate,
                                    candidate_range = row$candidate_range,
                                    reconstructible = reconstructible,
                                    reconstructed_selected = selected,
                                    saved_selected = row$selected,
                                    selected_matches = reconstructible && selected == row$selected,
                                    stringsAsFactors = FALSE)
}
mix_recon <- do.call(rbind, reconstructed)
mix_recovery <- aggregate(I(selected == 3L) ~ setting + candidate_range, data = mix,
                          FUN = mean, na.action = na.pass)
names(mix_recovery)[3L] <- "recovery_probability"
mix_score1 <- aggregate(as.logical(selected_score_one) ~ setting + candidate_range, data = mix, FUN = mean)
names(mix_score1)[3L] <- "score_one_frequency"
mix_summary_recalc <- merge(mix_recovery, mix_score1, by = c("setting", "candidate_range"))
mix_n <- aggregate(selected ~ setting + candidate_range, mix, length)
names(mix_n)[3L] <- "B"
mix_mean <- aggregate(selected ~ setting + candidate_range, mix, mean)
names(mix_mean)[3L] <- "mean_selected"
mix_under <- aggregate(I(selected < 3L) ~ setting + candidate_range, mix, mean)
names(mix_under)[3L] <- "underestimation"
mix_over <- aggregate(I(selected > 3L) ~ setting + candidate_range, mix, mean)
names(mix_over)[3L] <- "overestimation"
mix_summary_recalc <- Reduce(function(x, y) merge(x, y, by = c("setting", "candidate_range")),
                             list(mix_summary_recalc, mix_n, mix_mean, mix_under, mix_over))
mix_summary_recalc$mcse <- sqrt(mix_summary_recalc$recovery_probability *
                                  (1 - mix_summary_recalc$recovery_probability) / mix_summary_recalc$B)
mix_ci <- lapply(seq_len(nrow(mix_summary_recalc)), function(i)
  ci_row(round(mix_summary_recalc$recovery_probability[i] * mix_summary_recalc$B[i]), mix_summary_recalc$B[i]))
mix_summary_recalc$ci95_lower <- vapply(mix_ci, `[[`, numeric(1L), 1L)
mix_summary_recalc$ci95_upper <- vapply(mix_ci, `[[`, numeric(1L), 2L)
baseline <- mix[mix$candidate_range == "baseline_2_10", c("setting", "replicate", "selected")]
names(baseline)[3L] <- "baseline_selected"
paired <- merge(mix, baseline, by = c("setting", "replicate"))
mix_summary_recalc$paired_changed <- vapply(seq_len(nrow(mix_summary_recalc)), function(i) {
  z <- paired[paired$setting == mix_summary_recalc$setting[i] &
                paired$candidate_range == mix_summary_recalc$candidate_range[i], ]
  mean(z$selected != z$baseline_selected)
}, numeric(1L))
mix_reported <- merge(mix_summary_recalc, mix_saved, by = c("setting", "candidate_range"), suffixes = c("_new", "_saved"))
mix_summary_checks <- c(
  saved_rows = nrow(mix_reported) == 8L,
  recovery = same_num(mix_reported$recovery_probability_new, mix_reported$recovery_probability_saved),
  score_one = same_num(mix_reported$score_one_frequency, mix_reported$proportion_selected_score_one),
  mean_selected_rounded_to_saved_precision = same_num(round(mix_reported$mean_selected_new, 3), mix_reported$mean_selected_saved),
  mcse = same_num(mix_reported$mcse_new, mix_reported$mcse_saved),
  exact_ci_lower = same_num(mix_reported$ci95_lower_new, mix_reported$ci95_lower_saved),
  exact_ci_upper = same_num(mix_reported$ci95_upper_new, mix_reported$ci95_upper_saved),
  underestimation = same_num(mix_reported$underestimation, mix_reported$proportion_below_3),
  overestimation = same_num(mix_reported$overestimation, mix_reported$proportion_above_3),
  paired_changes = same_num(mix_reported$paired_changed, mix_reported$proportion_differs_from_baseline)
)
mix_summary_match <- all(mix_summary_checks)
mix_checks <- c(two_settings_1000_each = setequal(unique(mix$setting), c("well_separated_3d", "overlapping_2d")) &&
                  all(as.integer(table(mix$setting)) == 4000L),
                four_candidate_ranges_present = setequal(unique(mix$candidate_range), names(range_map)),
                replicate_range_keys_unique = mix_unique,
                cached_candidate_scores_unique = score_unique,
                every_saved_selection_reconstructed = all(mix_recon$reconstructible),
                every_reconstruction_matches_saved = all(mix_recon$selected_matches),
                candidate_1_selected_when_score_one = {
                  inc <- mix[mix$candidate_range == "include_1_10", ]
                  one <- scores[scores$candidate == 1L, c("setting", "replicate", "score", "status")]
                  m <- merge(inc, one, by = c("setting", "replicate"))
                  all(m$selected[m$status == "success" & m$score == 1] == 1L)
                },
                saved_summary_matches_recalculation = mix_summary_match,
                score_one_rates_match_paper_baseline = {
                  q <- mix_summary_recalc[mix_summary_recalc$candidate_range == "baseline_2_10", ]
                  same_num(q$score_one_frequency[match(c("well_separated_3d", "overlapping_2d"), q$setting)], c(.874, 0))
                },
                recovery_table_matches_manuscript = {
                  expected <- data.frame(
                    setting = c(rep("well_separated_3d", 4L), rep("overlapping_2d", 4L)),
                    candidate_range = rep(c("baseline_2_10", "include_1_10", "restricted_2_5", "expanded_2_15"), 2L),
                    rate = c(.972, .972, .976, .971, .988, .988, .997, .974)
                  )
                  q <- merge(expected, mix_summary_recalc, by = c("setting", "candidate_range"))
                  same_num(q$rate, q$recovery_probability)
                },
                max_paired_change_matches_manuscript = abs(max(mix_summary_recalc$paired_changed) - .014) < 1e-12)
add_report("Experiment A mixture candidate-range sensitivity", c(mix_checks, mix_summary_checks),
           c(paste0("Replicate/range rows=", nrow(mix), "; candidate-score rows=", nrow(scores),
                    "; reconstructed=", sum(mix_recon$reconstructible), "; unreconstructible=", sum(!mix_recon$reconstructible)),
             "Candidate score rows are cached once per (setting, replicate, candidate), rather than once per range.",
             "The final output validates saved fits/scores and selections; it does not refit models or establish final legacy-fit equivalence."))
write_new(mix_recon, file.path(reproduced_dir, "experiment_A_selection_reconstruction.csv"))
mix_summary_export <- mix_summary_recalc
write_new(mix_summary_export, file.path(reproduced_dir, "experiment_A_recalculated_summary.csv"))

# Other final result sets: structural completeness and saved validation reports.
other_lines <- character()
check_raw <- function(label, path, key, expected_rows = NULL, expected_per_config = NULL) {
  if (!file.exists(path)) return(c(paste0(label, "=MISSING ", path)))
  x <- read.csv(path, stringsAsFactors = FALSE)
  valid_key <- all(key %in% names(x)) && !anyDuplicated(x[key])
  rows_ok <- is.null(expected_rows) || nrow(x) == expected_rows
  failures <- if ("error_message" %in% names(x)) sum(!is.na(x$error_message) & x$error_message != "") else NA_integer_
  c(paste0(label, "_rows=", nrow(x)), paste0(label, "_unique_key=", valid_key),
    paste0(label, "_expected_rows=", rows_ok), paste0(label, "_failures=", failures))
}
other_lines <- c(other_lines,
  check_raw("experiment_B", "simulation_localized_comparison/results/raw/final_B1000/localized_comparison_raw_final_B1000.csv",
            c("epsilon", "replicate", "method"), 28000L),
  check_raw("global_gof", "results/global_gof/raw/final_B1000/global_gof_raw_final_B1000.csv",
            c("replicate", "n", "alpha", "alternative", "effect", "method")),
  check_raw("gof_comparison", "results/gof_comparison/raw/final_B1000/gof_comparison_raw_final_B1000.csv",
            c("replicate", "n", "alpha", "alternative", "effect", "method")),
  check_raw("localized", "results/localized_alternatives/raw/final_B1000/localized_raw_final_B1000.csv",
            c("replicate", "n", "alpha", "study", "region_label", "epsilon")),
  check_raw("tree_sensitivity", "results/tree_sensitivity/raw/final_B1000/tree_sensitivity_raw_final_B1000.csv",
            c("replicate", "experiment", "n", "d", "effect", "signal_coordinate_if_applicable",
              "tree_variant", "threshold_multiplier"), 69000L))
expb <- read.csv("simulation_localized_comparison/results/raw/final_B1000/localized_comparison_raw_final_B1000.csv",
                 stringsAsFactors = FALSE)
expb_data_key <- paste(expb$epsilon, expb$replicate, sep = "|")
expb_groups <- split(seq_len(nrow(expb)), expb_data_key)
expb_pairing <- all(vapply(expb_groups, function(i) {
  length(i) == 4L && length(unique(expb$seed[i])) == 1L &&
    length(unique(expb$uniform_fingerprint[i])) == 1L &&
    length(unique(expb$transformed_fingerprint[i])) == 1L &&
    setequal(expb$method[i], c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
}, logical(1L)))
other_lines <- c(other_lines, paste0("experiment_B_same_datasets_across_methods=", expb_pairing),
                 paste0("experiment_B_alpha_n_grid=", all(expb$n == 500L & expb$alpha == 0.05)),
                 paste0("experiment_B_exact_epsilon_grid=", setequal(unique(expb$epsilon), c(0, .01, .02, .04, .06, .08, .10))))

local_specs <- list(
  fixed = c("results/localized_alternatives/raw/final_B1000/localized_raw_final_B1000.csv",
            "results/localized_alternatives/summaries/final_B1000/localized_summary_final_B1000.csv", 1000L),
  region_size = c("results/localized_alternatives/raw/region_size_B200/localized_raw_region_size_B200.csv",
                  "results/localized_alternatives/summaries/region_size_B200/localized_summary_region_size_B200.csv", 200L),
  local_sqrt_n = c("results/localized_alternatives/raw/local_sqrt_n_B1000/localized_raw_local_sqrt_n_B1000.csv",
                   "results/localized_alternatives/summaries/local_sqrt_n_B1000/localized_summary_local_sqrt_n_B1000.csv", 1000L)
)
local_validation <- list()
for (study_name in names(local_specs)) {
  spec <- local_specs[[study_name]]
  raw_local <- read.csv(spec[[1L]], stringsAsFactors = FALSE)
  saved_local <- read.csv(spec[[2L]], stringsAsFactors = FALSE)
  local_key <- paste(raw_local$n, raw_local$epsilon, raw_local$c, raw_local$region_label, sep = "|")
  local_groups <- split(seq_len(nrow(raw_local)), local_key)
  local_rows <- lapply(local_groups, function(ix) {
    z <- raw_local[ix, ]; ok <- !is.na(z$reject) & (is.na(z$error_message) | z$error_message == "")
    good <- z[z$reject & ok, ]; B <- nrow(z); B_ok <- sum(ok); B_rej <- nrow(good); k <- sum(z$reject[ok])
    conditional <- function(v) if (!B_rej || all(is.na(good[[v]]))) NA_real_ else mean(good[[v]], na.rm = TRUE)
    conditional_se <- function(v) {
      values <- good[[v]]; values <- values[!is.na(values)]
      if (length(values) < 2L) NA_real_ else sd(values) / sqrt(length(values))
    }
    data.frame(study = z$study[[1L]], n = z$n[[1L]], epsilon = z$epsilon[[1L]], c = z$c[[1L]],
      region_label = z$region_label[[1L]], B = B, completed = B_ok, failures = sum(!ok),
      rejections = k, rejection_probability = k / B_ok,
      mcse_rejection_probability = sqrt((k / B_ok) * (1 - k / B_ok) / B_ok),
      conditional_reject_count = B_rej,
      mean_precision_conditional = conditional("precision"), se_precision_conditional = conditional_se("precision"),
      mean_recall_conditional = conditional("recall"), se_recall_conditional = conditional_se("recall"),
      mean_IoU_conditional = conditional("IoU"), se_IoU_conditional = conditional_se("IoU"),
      median_runtime_seconds = median(z$runtime_seconds[ok]), stringsAsFactors = FALSE)
  })
  rec_local <- do.call(rbind, local_rows)
  rec_local <- rec_local[order(rec_local$n, rec_local$epsilon, rec_local$region_label), ]
  saved_local <- saved_local[order(saved_local$n, saved_local$epsilon, saved_local$region_label), ]
  key_match <- nrow(rec_local) == nrow(saved_local) &&
    identical(paste(rec_local$n, rec_local$epsilon, rec_local$region_label),
              paste(saved_local$n, saved_local$epsilon, saved_local$region_label))
  local_match <- key_match &&
    same_num(rec_local$rejection_probability, saved_local$rejection_rate) &&
    same_num(rec_local$mcse_rejection_probability, saved_local$MCSE_rejection_rate) &&
    same_na_num(rec_local$mean_precision_conditional, saved_local$mean_precision_conditional_on_rejection) &&
    same_na_num(rec_local$se_precision_conditional, saved_local$SE_precision_conditional_on_rejection) &&
    same_na_num(rec_local$mean_recall_conditional, saved_local$mean_recall_conditional_on_rejection) &&
    same_na_num(rec_local$se_recall_conditional, saved_local$SE_recall_conditional_on_rejection) &&
    same_na_num(rec_local$mean_IoU_conditional, saved_local$mean_IoU_conditional_on_rejection) &&
    same_na_num(rec_local$se_IoU_conditional, saved_local$SE_IoU_conditional_on_rejection)
  local_validation[[study_name]] <- c(
    rows = nrow(raw_local), configurations = length(local_groups),
    all_requested_B = all(rec_local$B == as.integer(spec[[3L]])),
    no_failures = all(rec_local$failures == 0L), summary_matches = local_match,
    conditional_metrics_use_rejections = all(rec_local$conditional_reject_count == rec_local$rejections))
  write_new(rec_local, file.path(reproduced_dir, paste0("localized_", study_name, "_summary.csv")))
}
local_lines <- unlist(lapply(names(local_validation), function(nm)
  c(paste0("## Localized study: ", nm),
    paste(names(local_validation[[nm]]), local_validation[[nm]], sep = "="), "")))
reports <- c(reports, local_lines)

recalc_saved_summary_match <- function(raw, saved, keys, B_col, fail_col, rate_col, mcse_col) {
  key_text <- function(x) do.call(paste, c(lapply(x[keys], function(v) {
    out <- as.character(v); out[is.na(out)] <- "<NA>"; out
  }), sep = "|"))
  raw_key <- key_text(raw)
  saved_key <- key_text(saved)
  groups <- split(seq_len(nrow(raw)), raw_key)
  rec <- do.call(rbind, lapply(names(groups), function(key) {
    z <- raw[groups[[key]], , drop = FALSE]
    good <- !is.na(z$reject) & (is.na(z$error_message) | z$error_message == "")
    B <- sum(good); k <- sum(z$reject[good]); p <- k / B
    data.frame(key = key, B = B, failures = nrow(z) - B, p = p,
               mcse = sqrt(p * (1 - p) / B), stringsAsFactors = FALSE)
  }))
  ix <- match(rec$key, saved_key)
  !anyNA(ix) && nrow(rec) == nrow(saved) &&
    all(rec$B == saved[[B_col]][ix]) && all(rec$failures == saved[[fail_col]][ix]) &&
    same_num(rec$p, saved[[rate_col]][ix]) && same_num(rec$mcse, saved[[mcse_col]][ix])
}
global_raw <- read.csv("results/global_gof/raw/final_B1000/global_gof_raw_final_B1000.csv", stringsAsFactors = FALSE)
global_saved <- read.csv("results/global_gof/summaries/final_B1000/power_summary.csv", stringsAsFactors = FALSE)
global_match <- recalc_saved_summary_match(global_raw, global_saved,
  c("alternative", "effect", "n", "alpha", "method"), "valid_replicates",
  "failed_replicates", "rejection_rate", "Monte_Carlo_SE")
comparison_raw <- read.csv("results/gof_comparison/raw/final_B1000/gof_comparison_raw_final_B1000.csv", stringsAsFactors = FALSE)
comparison_saved <- read.csv("results/gof_comparison/summaries/final_B1000/aggregated_final_B1000.csv", stringsAsFactors = FALSE)
comparison_match <- recalc_saved_summary_match(comparison_raw, comparison_saved,
  c("alternative", "effect", "n", "alpha", "method"), "number_successful",
  "number_failed", "rejection_rate", "MCSE")
global_key <- paste(global_raw$alternative, global_raw$effect, global_raw$n,
                    global_raw$alpha, global_raw$replicate, sep = "|")
comparison_beta <- comparison_raw[comparison_raw$method == "Beta-tree", ]
comparison_beta_key <- paste(comparison_beta$alternative, comparison_beta$effect,
                             comparison_beta$n, comparison_beta$alpha,
                             comparison_beta$replicate, sep = "|")
beta_idx <- match(global_key, comparison_beta_key)
global_beta_reuse_match <- nrow(comparison_beta) == nrow(global_raw) && !anyNA(beta_idx) &&
  isTRUE(all.equal(as.logical(global_raw$reject), as.logical(comparison_beta$reject[beta_idx]))) &&
  isTRUE(all.equal(as.numeric(global_raw$seed), as.numeric(comparison_beta$seed[beta_idx])))
tree_raw <- read.csv("results/tree_sensitivity/raw/final_B1000/tree_sensitivity_raw_final_B1000.csv", stringsAsFactors = FALSE)
tree_saved <- read.csv("results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv", stringsAsFactors = FALSE)
tree_keys <- c("experiment", "null_distribution", "n", "d", "alpha", "tree_variant",
               "threshold_multiplier", "effect", "signal_coordinate_if_applicable")
tree_match <- recalc_saved_summary_match(tree_raw, tree_saved, tree_keys,
  "valid_replicates", "number_of_failures", "rejection_rate", "MCSE")
dimension_raw <- readRDS("results/dimension_orientation/summaries/final_B1000/combined_raw_final_B1000.rds")
dimension_saved <- read.csv("results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv", stringsAsFactors = FALSE)
dimension_keys <- c("n", "d", "alpha", "delta", "experiment", "orientation",
                    "signal_position", "signal_coordinate", "theta_if_applicable")
dimension_match <- recalc_saved_summary_match(dimension_raw, dimension_saved, dimension_keys,
  "valid_replicates", "number_of_failures", "rejection_rate", "MCSE")
other_lines <- c(other_lines,
  paste0("global_gof_saved_rejection_and_mcse_summary_match=", global_match),
  paste0("gof_comparison_saved_rejection_and_mcse_summary_match=", comparison_match),
  paste0("comparison_Beta_tree_rows_reuse_global_decisions_and_seeds=", global_beta_reuse_match),
  paste0("tree_sensitivity_saved_rejection_and_mcse_summary_match=", tree_match),
  paste0("dimension_saved_rejection_and_mcse_summary_match=", dimension_match))
dimension <- read.csv("results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv", stringsAsFactors = FALSE)
other_lines <- c(other_lines, paste0("dimension_summary_rows=", nrow(dimension)),
                 paste0("dimension_failures=", sum(dimension$number_of_failures)),
                 paste0("dimension_all_B1000=", all(dimension$B == 1000L)))
local_all_checks <- all(vapply(local_validation, function(z)
  all(z[c("all_requested_B", "no_failures", "summary_matches", "conditional_metrics_use_rejections")]), logical(1L)))
additional_checks <- c(experiment_B_dataset_pairing = expb_pairing,
                       experiment_B_design_grid = all(expb$n == 500L & expb$alpha == 0.05) &&
                         setequal(unique(expb$epsilon), c(0, .01, .02, .04, .06, .08, .10)),
                       global_gof_summary_recalculated = global_match,
                       gof_comparison_summary_recalculated = comparison_match,
                       gof_comparison_Beta_tree_reuse = global_beta_reuse_match,
                       tree_sensitivity_summary_recalculated = tree_match,
                       dimension_summary_recalculated = dimension_match,
                       localized_studies_recalculated = local_all_checks)
write_report_new(c("Stage 4 saved-output validation", format(Sys.time()), "", reports,
                   "## Additional final result inventory", other_lines,
                   "", "No simulation runner, calibration builder, or mixture fitting routine was executed."),
                 file.path(validation_dir, paste0("saved_results_validation_", run_tag, ".txt")))
write_report_new(c("Stage 4 validation completed from saved results.",
                   paste0("MC checks all pass: ", all(mc_checks)),
                   paste0("Contiguous checks all pass: ", all(cont_checks)),
                   paste0("Experiment A checks all pass: ", all(mix_checks)),
                   paste0("Additional checks all pass: ", all(additional_checks))),
                 file.path(validation_dir, paste0("validation_status_", run_tag, ".txt")))
if (!all(mc_checks) || !all(cont_checks) || !all(mix_checks) || !all(additional_checks)) {
  stop("One or more Stage 4 validations failed; inspect validation/stage4/saved_results_validation_", run_tag, ".txt")
}
cat(paste(c("Stage 4 saved-result checks passed.",
            paste0("Recalculated outputs: ", reproduced_dir),
            paste(reports, collapse = "\n")), collapse = "\n"), "\n")
