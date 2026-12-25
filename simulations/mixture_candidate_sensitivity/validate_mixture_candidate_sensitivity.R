# SPDX-License-Identifier: AGPL-3.0-only
args <- commandArgs(trailingOnly = TRUE)
phase <- if (length(args)) args[[1]] else "pilot_B50"
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
experiment_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE))
project_root <- normalizePath(file.path(experiment_dir, "..", ".."), mustWork = TRUE)
out_dir <- file.path(project_root, "results", "mixture_candidate_sensitivity", phase)

scores <- read.csv(file.path(out_dir, "candidate_scores.csv"), stringsAsFactors = FALSE)
replicates <- read.csv(file.path(out_dir, "replicate_level_results.csv"), stringsAsFactors = FALSE)
summary <- read.csv(file.path(out_dir, "summary_results.csv"), stringsAsFactors = FALSE)
validation <- read.csv(file.path(out_dir, "validation_results.csv"), stringsAsFactors = FALSE)

errors <- character()
if (any(duplicated(scores[c("setting", "replicate", "candidate")]))) errors <- c(errors, "Duplicate candidate-specific score rows found.")
if (nrow(replicates) != 4L * length(unique(paste(replicates$setting, replicates$replicate)))) errors <- c(errors, "Not exactly four range results per dataset.")
checked <- validation$legacy_checked %in% c(TRUE, "TRUE")
if (any(checked) && !all(validation$legacy_match[checked] %in% c(TRUE, "TRUE"))) errors <- c(errors, "At least one cached baseline differs from the literal original implementation.")
one <- validation[validation$replicate == 1L, ]
if (any(one$one_mean_max_abs_diff > 1e-10, na.rm = TRUE) ||
    any(one$one_covariance_max_abs_diff > 1e-10, na.rm = TRUE) ||
    any(one$one_weight_max_abs_diff > 1e-10, na.rm = TRUE)) errors <- c(errors, "One-component analytic fit does not match centers=1 k-means.")
expected <- max(replicates$replicate)
if (any(summary$successful_replicates + summary$failures != expected)) errors <- c(errors, "Success/failure totals do not match requested replicates.")

report <- c(sprintf("Validation phase: %s", phase), sprintf("Candidate score rows: %d", nrow(scores)),
            sprintf("Replicate/range rows: %d", nrow(replicates)),
            sprintf("Legacy comparisons checked: %d", sum(checked)),
            sprintf("Legacy comparisons matched: %d", sum(validation$legacy_match[checked] %in% c(TRUE, "TRUE"))),
            sprintf("Failures reported across setting/range cells: %d", sum(summary$failures)),
            if (length(errors)) paste("FAILED:", paste(errors, collapse = " | ")) else "PASSED: all validation checks")
writeLines(report, file.path(out_dir, "validation_report.txt"))
cat(paste(report, collapse = "\n"), "\n")
if (length(errors)) quit(status = 1L)
