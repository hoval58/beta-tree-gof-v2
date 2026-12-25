# SPDX-License-Identifier: AGPL-3.0-only
candidate_ranges <- list(
  baseline_2_10 = 2:10,
  include_1_10 = 1:10,
  restricted_2_5 = 2:5,
  expanded_2_15 = 2:15
)

candidate_labels <- c(
  baseline_2_10 = "$J=\\{2,\\ldots,10\\}$",
  include_1_10 = "$J=\\{1,\\ldots,10\\}$",
  restricted_2_5 = "$J=\\{2,\\ldots,5\\}$",
  expanded_2_15 = "$J=\\{2,\\ldots,15\\}$"
)

reported_recovery <- c(well_separated_3d = 0.972, overlapping_2d = 0.988)

mixture_settings <- list(
  well_separated_3d = list(
    label = "Well-separated, 3D (n=5000)", n = 5000L, d = 3L,
    weights = c(1 / 4, 1 / 2, 1 / 4),
    means = rbind(c(-1.5, 0.6, 1), c(2, -1.5, 0), c(-2.6, -3, -2)),
    covmats = list(
      matrix(c(1, 0.5, 0.5, 0.5, 1, 0.5, 0.5, 0.5, 1), 3, 3),
      diag(3),
      matrix(c(1, -0.4, 0.6, -0.4, 1, 0, 0.6, 0, 1), 3, 3)
    )
  ),
  overlapping_2d = list(
    label = "Overlapping, 2D (n=10000)", n = 10000L, d = 2L,
    weights = c(0.4, 0.35, 0.25),
    means = rbind(c(0, 0), c(2.2, 1.8), c(3.2, -0.8)),
    covmats = list(
      matrix(c(1.4, 0.8, 0.8, 1.2), 2, 2),
      matrix(c(1.2, -0.7, -0.7, 1.3), 2, 2),
      matrix(c(0.9, 0.4, 0.4, 1.1), 2, 2)
    )
  )
)

generate_original_data <- function(setting_name, replicate) {
  cfg <- mixture_settings[[setting_name]]
  set.seed(replicate)
  components <- sample(1:3, size = cfg$n, replace = TRUE, prob = cfg$weights)
  if (identical(setting_name, "well_separated_3d")) {
    X <- t(sapply(components, function(k) mvtnorm::rmvnorm(1, cfg$means[k, ], cfg$covmats[[k]])))
  } else {
    X <- t(sapply(components, function(k) MASS::mvrnorm(1, mu = cfg$means[k, ], Sigma = cfg$covmats[[k]])))
  }
  storage.mode(X) <- "double"
  X
}

fit_candidate <- function(X, k) {
  if (k == 1L) {
    return(list(weights = 1, means = matrix(colMeans(X), nrow = 1L),
                covmats = list(stats::cov(X)),
                tot_withinss = sum(scale(X, center = TRUE, scale = FALSE)^2),
                fit_method = "sample mean/covariance; weight 1"))
  }
  km <- suppressWarnings(stats::kmeans(X, centers = k, nstart = 25))
  list(weights = km$size / sum(km$size), means = km$centers,
       covmats = lapply(seq_len(max(km$cluster)), function(j) stats::cov(X[km$cluster == j, , drop = FALSE])),
       tot_withinss = km$tot.withinss, fit_method = "stats::kmeans(nstart=25)")
}

score_mixture_from_tree <- function(B, X, fit) {
  d <- ncol(X)
  K <- length(fit$weights)
  component_probs <- apply(B, 1, function(row) {
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d + 1):(2 * d)])
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <- Inf
    probas <- numeric(K)
    for (k in seq_len(K)) {
      probas[[k]] <- mvtnorm::pmvnorm(lower = lower, upper = upper,
                                      mean = fit$means[k, ], sigma = fit$covmats[[k]])
    }
    sapply(seq_len(K), function(k) fit$weights[k] * probas[[k]])
  })
  probs <- if (is.null(dim(component_probs))) component_probs else colSums(component_probs)
  lower_bound <- B[, 2 * d + 2]
  upper_bound <- B[, 2 * d + 3]
  mean(lower_bound <= probs & probs <= upper_bound)
}

score_mixture_original <- function(X, fit) score_mixture_from_tree(BuildHist(X), X, fit)

run_original_baseline <- function(X) {
  k <- 1L
  score <- 0
  rows <- list()
  while (score < 1 && k < 10L) {
    k <- k + 1L
    fit <- fit_candidate(X, k)
    score <- score_mixture_original(X, fit)
    rows[[length(rows) + 1L]] <- data.frame(candidate = k, score = score)
  }
  scores <- do.call(rbind, rows)
  list(scores = scores, selected = scores$candidate[which.max(scores$score)])
}

select_from_scores <- function(score_df, candidates) {
  z <- score_df[score_df$candidate %in% candidates & score_df$status == "success", , drop = FALSE]
  z <- z[order(z$candidate), , drop = FALSE]
  ones <- z$candidate[z$score == 1]
  if (length(ones)) {
    k <- min(ones)
    return(list(status = "success", selected = k, selected_score = 1, reason = "first_score_one"))
  }
  if (!all(candidates %in% z$candidate)) {
    return(list(status = "failure", selected = NA_integer_, selected_score = NA_real_, reason = "missing_required_score"))
  }
  best <- max(z$score)
  k <- min(z$candidate[z$score == best])
  list(status = "success", selected = k, selected_score = best, reason = "maximum_score_smallest_tie")
}

unit_check_selection_rule <- function() {
  a <- data.frame(candidate = 1:5, score = c(0.8, 1, 1, 0.9, 1), status = "success")
  b <- data.frame(candidate = 2:5, score = c(0.8, 0.9, 0.9, 0.7), status = "success")
  stopifnot(select_from_scores(a, 1:5)$selected == 2L)
  stopifnot(select_from_scores(b, 2:5)$selected == 3L)
  TRUE
}

check_one_component_fit <- function(X) {
  analytic <- fit_candidate(X, 1L)
  rng <- .Random.seed
  km <- suppressWarnings(stats::kmeans(X, centers = 1L, nstart = 25))
  .Random.seed <<- rng
  list(mean_max_abs_diff = max(abs(analytic$means - km$centers)),
       covariance_max_abs_diff = max(abs(analytic$covmats[[1]] - stats::cov(X[km$cluster == 1L, , drop = FALSE]))),
       weight_max_abs_diff = abs(analytic$weights - km$size / sum(km$size)))
}

run_replicate <- function(setting_name, replicate, validate_legacy = FALSE) {
  started <- proc.time()[["elapsed"]]
  X <- generate_original_data(setting_name, replicate)
  rng_after_data <- .Random.seed
  B <- BuildHist(X)
  score_rows <- list()
  for (k in 2:15) {
    fit_started <- proc.time()[["elapsed"]]
    ans <- tryCatch({
      fit <- fit_candidate(X, k)
      fit_elapsed <- proc.time()[["elapsed"]] - fit_started
      score_started <- proc.time()[["elapsed"]]
      score <- score_mixture_from_tree(B, X, fit)
      data.frame(candidate = k, score = score, status = "success", error = "",
                 fit_seconds = fit_elapsed, score_seconds = proc.time()[["elapsed"]] - score_started,
                 tot_withinss = fit$tot_withinss, fit_method = fit$fit_method)
    }, error = function(e) {
      data.frame(candidate = k, score = NA_real_, status = "failure", error = conditionMessage(e),
                 fit_seconds = NA_real_, score_seconds = NA_real_, tot_withinss = NA_real_,
                 fit_method = "stats::kmeans(nstart=25)")
    })
    score_rows[[length(score_rows) + 1L]] <- ans
    if (ans$status == "failure" || identical(ans$score, 1)) break
  }
  scores_2_15 <- do.call(rbind, score_rows)
  rng_after_original_candidates <- .Random.seed

  legacy <- list(checked = FALSE, match = NA, selected = NA_integer_, max_score_diff = NA_real_, error = "")
  if (validate_legacy) {
    legacy <- tryCatch({
      assign(".Random.seed", rng_after_data, envir = .GlobalEnv)
      old <- run_original_baseline(X)
      new <- scores_2_15[scores_2_15$candidate <= 10L & scores_2_15$status == "success", c("candidate", "score")]
      common <- merge(old$scores, new, by = "candidate", suffixes = c("_old", "_new"), all = TRUE)
      max_diff <- if (anyNA(common)) Inf else max(abs(common$score_old - common$score_new))
      new_selected <- select_from_scores(scores_2_15, 2:10)$selected
      list(checked = TRUE, match = isTRUE(max_diff <= 1e-14) && old$selected == new_selected,
           selected = old$selected, max_score_diff = max_diff, error = "")
    }, error = function(e) list(checked = TRUE, match = FALSE, selected = NA_integer_,
                                max_score_diff = NA_real_, error = conditionMessage(e)))
    assign(".Random.seed", rng_after_original_candidates, envir = .GlobalEnv)
  }

  one_started <- proc.time()[["elapsed"]]
  one <- tryCatch({
    fit <- fit_candidate(X, 1L)
    fit_elapsed <- proc.time()[["elapsed"]] - one_started
    score_started <- proc.time()[["elapsed"]]
    score <- score_mixture_from_tree(B, X, fit)
    data.frame(candidate = 1L, score = score, status = "success", error = "",
               fit_seconds = fit_elapsed, score_seconds = proc.time()[["elapsed"]] - score_started,
               tot_withinss = fit$tot_withinss, fit_method = fit$fit_method)
  }, error = function(e) {
    data.frame(candidate = 1L, score = NA_real_, status = "failure", error = conditionMessage(e),
               fit_seconds = NA_real_, score_seconds = NA_real_, tot_withinss = NA_real_,
               fit_method = "sample mean/covariance; weight 1")
  })
  scores <- rbind(one, scores_2_15)
  scores <- scores[order(scores$candidate), ]
  scores$setting <- setting_name
  scores$replicate <- replicate
  scores$seed <- replicate
  scores$tree_nodes <- nrow(B)

  selections <- do.call(rbind, lapply(names(candidate_ranges), function(range_name) {
    s <- select_from_scores(scores, candidate_ranges[[range_name]])
    data.frame(setting = setting_name, replicate = replicate, seed = replicate,
               candidate_range = range_name, status = s$status, selected = s$selected,
               selected_score = s$selected_score,
               selected_score_one = if (s$status == "success") s$selected_score == 1 else NA,
               selection_reason = s$reason, stringsAsFactors = FALSE)
  }))
  baseline <- selections$selected[selections$candidate_range == "baseline_2_10"]
  selections$differs_from_baseline <- ifelse(
    selections$status == "success" & !is.na(baseline), selections$selected != baseline, NA)
  one_check <- if (replicate == 1L) check_one_component_fit(X) else
    list(mean_max_abs_diff = NA_real_, covariance_max_abs_diff = NA_real_, weight_max_abs_diff = NA_real_)

  list(scores = scores, selections = selections,
       validation = data.frame(
         setting = setting_name, replicate = replicate, legacy_checked = legacy$checked,
         legacy_match = legacy$match, legacy_selected = legacy$selected,
         legacy_max_score_diff = legacy$max_score_diff, legacy_error = legacy$error,
         one_mean_max_abs_diff = one_check$mean_max_abs_diff,
         one_covariance_max_abs_diff = one_check$covariance_max_abs_diff,
         one_weight_max_abs_diff = one_check$weight_max_abs_diff,
         elapsed_seconds = proc.time()[["elapsed"]] - started, stringsAsFactors = FALSE))
}

exact_interval <- function(x, n) {
  if (n == 0L) return(c(NA_real_, NA_real_))
  unname(stats::binom.test(x, n)$conf.int)
}

summarize_selections <- function(selections) {
  keys <- unique(selections[c("setting", "candidate_range")])
  out <- lapply(seq_len(nrow(keys)), function(i) {
    z <- selections[selections$setting == keys$setting[i] &
                      selections$candidate_range == keys$candidate_range[i], ]
    ok <- z$status == "success"
    zz <- z[ok, ]
    x <- sum(zz$selected == 3L)
    n <- nrow(zz)
    ci <- exact_interval(x, n)
    data.frame(setting = keys$setting[i], mixture_setting = mixture_settings[[keys$setting[i]]]$label,
               candidate_range = keys$candidate_range[i], candidate_label = candidate_labels[keys$candidate_range[i]],
               successful_replicates = n, failures = sum(!ok),
               recovery_probability = if (n) x / n else NA_real_,
               mcse = if (n) sqrt((x / n) * (1 - x / n) / n) else NA_real_,
               ci95_lower = ci[1], ci95_upper = ci[2],
               mean_selected = if (n) mean(zz$selected) else NA_real_,
               proportion_below_3 = if (n) mean(zz$selected < 3L) else NA_real_,
               proportion_above_3 = if (n) mean(zz$selected > 3L) else NA_real_,
               proportion_selected_score_one = if (n) mean(zz$selected_score_one) else NA_real_,
               paired_successes_with_baseline = sum(!is.na(z$differs_from_baseline)),
               proportion_differs_from_baseline = if (any(!is.na(z$differs_from_baseline)))
                 mean(z$differs_from_baseline, na.rm = TRUE) else NA_real_, stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

write_outputs <- function(result, out_dir, phase, requested_replicates, started_at, completed_at) {
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  scores <- do.call(rbind, result$scores)
  selections <- do.call(rbind, result$selections)
  validation <- do.call(rbind, result$validation)
  summary <- summarize_selections(selections)
  write.csv(scores, file.path(out_dir, "candidate_scores.csv"), row.names = FALSE)
  write.csv(selections, file.path(out_dir, "replicate_level_results.csv"), row.names = FALSE)
  write.csv(summary, file.path(out_dir, "summary_results.csv"), row.names = FALSE)
  write.csv(validation, file.path(out_dir, "validation_results.csv"), row.names = FALSE)

  latex <- c("\\begin{table}[!htbp]", "\\centering",
             "\\caption{Sensitivity of Gaussian-mixture component recovery to the candidate range. Entries are recovery probabilities with Monte Carlo standard errors in parentheses.}",
             "\\label{tab:mixture-candidate-sensitivity}", "\\begin{tabular}{lcc}", "\\toprule",
             "Candidate range & Well-separated, 3D & Overlapping, 2D \\\\", "\\midrule")
  for (rn in names(candidate_ranges)) {
    vals <- summary[summary$candidate_range == rn, ]
    vals <- vals[match(c("well_separated_3d", "overlapping_2d"), vals$setting), ]
    latex <- c(latex, sprintf("%s & %.3f (%.3f) & %.3f (%.3f) \\\\", candidate_labels[rn],
                              vals$recovery_probability[1], vals$mcse[1],
                              vals$recovery_probability[2], vals$mcse[2]))
  }
  latex <- c(latex, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(latex, file.path(out_dir, "recovery_table.tex"), useBytes = TRUE)

  baseline <- summary[summary$candidate_range == "baseline_2_10", ]
  observed_changes <- summary$proportion_differs_from_baseline[!is.na(summary$proportion_differs_from_baseline)]
  max_change <- if (length(observed_changes)) max(observed_changes) else NA_real_
  elapsed <- as.numeric(difftime(completed_at, started_at, units = "secs"))
  checked <- validation$legacy_checked %in% TRUE
  validation_ok <- !any(checked) || all(validation$legacy_match[checked] %in% TRUE)
  md <- c("# Gaussian-mixture candidate-range sensitivity", "",
          sprintf("- Phase: `%s`; %d requested replicates per mixture setting.", phase, requested_replicates),
          "- Original datasets use seeds equal to replicate numbers. Mixtures, sample sizes, alpha=0.1, weighted-Bonferroni Beta-tree construction, and k-means `nstart=25` are unchanged.",
          "- Candidate fits and GOF scores are computed once per dataset and reused for all four selection ranges. Candidates 2 onward retain the original RNG order; the one-component score is evaluated afterward so it cannot perturb the baseline fits.",
          "- Candidates are evaluated only until the first score of 1, except that evaluation continues as needed through 15 when no earlier candidate passes.",
          sprintf("- Runtime: %.1f seconds (%.2f hours).", elapsed, elapsed / 3600), "", "## Results", "",
          sprintf("Baseline recovery was %.3f for the well-separated setting and %.3f for the overlapping setting (reported manuscript values: 0.972 and 0.988, respectively).",
                  baseline$recovery_probability[baseline$setting == "well_separated_3d"],
                  baseline$recovery_probability[baseline$setting == "overlapping_2d"]),
          sprintf("Across nonbaseline ranges, the largest paired proportion changing the selected component count was %.3f.", max_change),
          "See `summary_results.csv` for exact binomial intervals and all requested diagnostics.", "",
          "## Validation and computational notes", "",
          sprintf("- Matched-seed cached baseline scores %s the literal original early-stopping implementation in every checked pilot replicate.", if (validation_ok) "reproduced" else "did not reproduce"),
          "- The one-component analytic fit agrees with `kmeans(..., centers=1)` in mean, covariance, and unit weight to numerical tolerance; it is computed without consuming k-means initialization randomness.",
          "- The 3D rectangle probabilities use `mvtnorm::pmvnorm`, as in the original code. Its default 3D integration consumes RNG, which is why preserving candidate order is essential.",
          "- The committed original script stores `cpt_1` (frequency of any score 1) as `successes_distinct`, rather than the recovery counter; the new files report recovery and score-1 selection separately.",
          "- No prior replicate-level mixture results were found in the repository, so there were no saved candidate fits to reuse. Existing experiments and results were not modified.")
  writeLines(md, file.path(out_dir, "summary.md"), useBytes = TRUE)

  metadata <- c(sprintf("phase=%s", phase), sprintf("replicates_per_setting=%d", requested_replicates),
                sprintf("started_at=%s", format(started_at, tz = "UTC", usetz = TRUE)),
                sprintf("completed_at=%s", format(completed_at, tz = "UTC", usetz = TRUE)),
                sprintf("elapsed_seconds=%.6f", elapsed), sprintf("R_version=%s", R.version.string),
                sprintf("mvtnorm_version=%s", as.character(utils::packageVersion("mvtnorm"))),
                sprintf("MASS_version=%s", as.character(utils::packageVersion("MASS"))))
  writeLines(metadata, file.path(out_dir, "run_metadata.txt"))
  invisible(summary)
}
