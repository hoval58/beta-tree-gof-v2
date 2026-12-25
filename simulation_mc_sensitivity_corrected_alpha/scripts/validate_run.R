# SPDX-License-Identifier: AGPL-3.0-only
# Validate a pilot or full corrected run against its paired previous run.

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
tag <- get_arg("tag", "pilot_B100")
previous_tag <- get_arg("previous-tag", tag)
B_expected <- as.integer(get_arg("B", if (grepl("1000", tag)) "1000" else "100"))
raw_path <- file.path(RESULTS_DIR, paste0("replicate_results_", tag, ".csv"))
old_path <- file.path(PREVIOUS_RESULTS_DIR, paste0("replicate_results_", previous_tag, ".csv"))
output_path <- file.path(RESULTS_DIR, paste0("validation_", tag, ".txt"))
if (!file.exists(raw_path) || !file.exists(old_path)) stop("Raw files missing.")
if (file.exists(output_path)) stop("Refusing to overwrite validation output.")

raw <- read.csv(raw_path, stringsAsFactors = FALSE)
old <- read.csv(old_path, stringsAsFactors = FALSE)
raw$success <- as.logical(raw$success); raw$rejected <- as.logical(raw$rejected)
old$success <- as.logical(old$success); old$rejected <- as.logical(old$rejected)
keys <- c("replicate_id", "condition", "n", "m", "m_over_n")
paired <- merge(old[, c(keys, "success", "rejected", "data_seed", "mc_base_seed", "mc_extension_seeds")],
                raw[, c(keys, "success", "rejected", "data_seed", "mc_base_seed", "mc_extension_seeds")],
                by = keys, suffixes = c("_previous", "_corrected"), all = TRUE)

checks <- c(
  expected_rows = nrow(raw) == B_expected * length(CONDITIONS) * length(M_GRID),
  all_successful = all(raw$success),
  no_missing_decisions = !any(is.na(raw$rejected)),
  no_missing_runtimes = !any(is.na(raw$runtime_seconds)),
  finite_nonnegative_runtimes = all(is.finite(raw$runtime_seconds) & raw$runtime_seconds >= 0),
  beta_budget_0.05 = all(abs(raw$beta_tree_family_budget - 0.05) <= BUDGET_TOLERANCE),
  cp_budget_0.05 = all(abs(raw$cp_family_budget - 0.05) <= BUDGET_TOLERANCE),
  combined_bound_0.10 = all(abs(raw$guaranteed_global_bound - 0.10) <= BUDGET_TOLERANCE),
  expected_m_grid = isTRUE(all.equal(as.numeric(sort(unique(raw$m))), as.numeric(M_GRID))),
  expected_ratios = isTRUE(all.equal(as.numeric(sort(unique(raw$m_over_n))), as.numeric(RATIO_GRID))),
  expected_replicates = identical(sort(unique(raw$replicate_id)), seq_len(B_expected)),
  paired_row_count = nrow(paired) == nrow(raw),
  identical_data_seeds = all(paired$data_seed_previous == paired$data_seed_corrected),
  identical_mc_base_seeds = all(paired$mc_base_seed_previous == paired$mc_base_seed_corrected),
  identical_extension_seeds = all(paired$mc_extension_seeds_previous == paired$mc_extension_seeds_corrected),
  corrected_never_rejects_if_previous_accepts = !any(
    !as.logical(paired$rejected_previous) & as.logical(paired$rejected_corrected), na.rm = TRUE
  )
)
lines <- c(
  paste(names(checks), checks, sep = "="),
  paste0("previous_accept_corrected_reject_count=", sum(!as.logical(paired$rejected_previous) & as.logical(paired$rejected_corrected), na.rm = TRUE)),
  paste0("previous_reject_corrected_accept_count=", sum(as.logical(paired$rejected_previous) & !as.logical(paired$rejected_corrected), na.rm = TRUE)),
  paste0("all_checks_passed=", all(checks))
)
writeLines(lines, output_path)
cat(paste(lines, collapse = "\n"), "\n")
if (!all(checks)) stop("Run validation failed.")

