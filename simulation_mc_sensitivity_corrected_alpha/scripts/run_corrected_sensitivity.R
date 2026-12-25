# SPDX-License-Identifier: AGPL-3.0-only
# Run corrected-alpha Monte Carlo sensitivity experiment with checkpointing.
# Examples:
# Rscript .../run_corrected_sensitivity.R --B=100 --tag=pilot_B100
# Rscript .../run_corrected_sensitivity.R --B=1000 --tag=full_B1000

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
B_outer <- as.integer(get_arg("B", "1000"))
tag <- get_arg("tag", paste0("B", B_outer))
checkpoint_every <- as.integer(get_arg("checkpoint-every", "25"))
resume <- tolower(get_arg("resume", "false")) %in% c("true", "1", "yes")
if (is.na(B_outer) || B_outer < 1L) stop("--B must be positive.")
if (is.na(checkpoint_every) || checkpoint_every < 1L) stop("Invalid checkpoint interval.")
if (!grepl("^[A-Za-z0-9_.-]+$", tag)) stop("Unsafe tag.")

dir.create(RESULTS_DIR, recursive = TRUE, showWarnings = FALSE)
raw_path <- file.path(RESULTS_DIR, paste0("replicate_results_", tag, ".csv"))
checkpoint_path <- file.path(RESULTS_DIR, paste0("checkpoint_", tag, ".csv"))
session_path <- file.path(RESULTS_DIR, paste0("session_info_", tag, ".txt"))
metadata_path <- file.path(RESULTS_DIR, paste0("run_metadata_", tag, ".txt"))
if (file.exists(raw_path) || file.exists(session_path) || file.exists(metadata_path)) {
  stop("Refusing to overwrite completed run files. Choose another tag.")
}
if (file.exists(checkpoint_path) && !resume) {
  stop("Checkpoint exists; use --resume=true or choose another tag.")
}

make_base_row <- function(replicate_id, condition_name, condition, m, success,
                          rejected = NA, fraction_accepted = NA_real_,
                          runtime_seconds = NA_real_, tree_seconds = NA_real_,
                          sampling_seconds = NA_real_, evaluation_seconds = NA_real_,
                          error_message = "") {
  j <- match(m, M_GRID)
  base <- data.frame(
    replicate_id = replicate_id,
    condition = condition_name,
    n = N_OBS,
    m = m,
    m_over_n = RATIO_GRID[[j]],
    alpha_global = GLOBAL_ALPHA,
    beta_tree_family_budget = BETA_TREE_FAMILY_ALPHA,
    cp_family_budget = CP_FAMILY_ALPHA,
    guaranteed_global_bound = GUARANTEED_GLOBAL_BOUND,
    B_planned = B_outer,
    success = success,
    rejected = rejected,
    fraction_accepted = fraction_accepted,
    runtime_seconds = runtime_seconds,
    tree_seconds = tree_seconds,
    sampling_seconds = sampling_seconds,
    evaluation_seconds = evaluation_seconds,
    data_seed = data_seed(replicate_id),
    mc_base_seed = mc_base_seed(replicate_id),
    mc_extension_seeds = paste(vapply(1:3, function(k) mc_extension_seed(replicate_id, k), integer(1L)), collapse = ";"),
    data_model = condition$data_model,
    reference_model = condition$reference_model,
    error_message = error_message,
    stringsAsFactors = FALSE
  )
  cbind(
    base,
    as.data.frame(parameter_columns("data_", condition$data_params), check.names = FALSE),
    as.data.frame(parameter_columns("reference_", condition$reference_params), check.names = FALSE)
  )
}

all_rows <- NULL
start_replicate <- 1L
if (resume) {
  if (!file.exists(checkpoint_path)) stop("No checkpoint to resume.")
  all_rows <- read.csv(checkpoint_path, stringsAsFactors = FALSE)
  counts <- table(all_rows$replicate_id)
  if (!all(counts == length(CONDITIONS) * length(M_GRID))) {
    stop("Checkpoint contains incomplete replicate blocks.")
  }
  completed <- as.integer(names(counts))
  if (!identical(completed, seq_len(max(completed)))) stop("Nonconsecutive checkpoint replicates.")
  start_replicate <- max(completed) + 1L
}

run_start <- Sys.time()
if (start_replicate <= B_outer) for (replicate_id in seq.int(start_replicate, B_outer)) {
  observed <- tryCatch({
    X <- beta_sampler(N_OBS, PARAM_BETA2_3, seed = data_seed(replicate_id))
    tree_start <- proc.time()[["elapsed"]]
    histogram <- build_corrected_histogram(X)
    tree_seconds <- proc.time()[["elapsed"]] - tree_start
    budget_check <- check_family_budgets(histogram)
    if (!all(budget_check$checks)) stop("Family-budget check failed.")
    list(histogram = histogram, tree_seconds = tree_seconds)
  }, error = function(e) e)

  replicate_rows <- list()
  row_counter <- 0L
  for (condition_name in names(CONDITIONS)) {
    condition <- CONDITIONS[[condition_name]]
    if (inherits(observed, "error")) {
      for (m in M_GRID) {
        row_counter <- row_counter + 1L
        replicate_rows[[row_counter]] <- make_base_row(
          replicate_id, condition_name, condition, m, FALSE,
          error_message = paste("Observed/tree failure:", conditionMessage(observed))
        )
      }
      next
    }
    pool <- tryCatch(make_nested_mc_pool(condition$reference_params, replicate_id), error = function(e) e)
    if (inherits(pool, "error")) {
      for (m in M_GRID) {
        row_counter <- row_counter + 1L
        replicate_rows[[row_counter]] <- make_base_row(
          replicate_id, condition_name, condition, m, FALSE,
          error_message = paste("MC-pool failure:", conditionMessage(pool))
        )
      }
      next
    }
    for (j in seq_along(M_GRID)) {
      m <- M_GRID[[j]]
      eval_start <- proc.time()[["elapsed"]]
      evaluation <- tryCatch(
        evaluate_mc_gof(observed$histogram, pool$samples, m),
        error = function(e) e
      )
      eval_seconds <- proc.time()[["elapsed"]] - eval_start
      row_counter <- row_counter + 1L
      if (inherits(evaluation, "error")) {
        replicate_rows[[row_counter]] <- make_base_row(
          replicate_id, condition_name, condition, m, FALSE,
          error_message = paste("Evaluation failure:", conditionMessage(evaluation))
        )
      } else {
        replicate_rows[[row_counter]] <- make_base_row(
          replicate_id, condition_name, condition, m, TRUE,
          rejected = evaluation$rejected,
          fraction_accepted = evaluation$fraction_accepted,
          runtime_seconds = observed$tree_seconds + pool$sampling_seconds[[j]] + eval_seconds,
          tree_seconds = observed$tree_seconds,
          sampling_seconds = pool$sampling_seconds[[j]],
          evaluation_seconds = eval_seconds
        )
      }
    }
  }
  all_rows <- rbind(all_rows, do.call(rbind, replicate_rows))
  if (replicate_id %% checkpoint_every == 0L || replicate_id == B_outer) {
    write.csv(all_rows, checkpoint_path, row.names = FALSE)
    elapsed <- as.numeric(difftime(Sys.time(), run_start, units = "secs"))
    message(sprintf("Completed replicate %d/%d (%.1f s this invocation)", replicate_id, B_outer, elapsed))
  }
}

run_end <- Sys.time()
write.csv(all_rows, raw_path, row.names = FALSE)
writeLines(capture.output(sessionInfo()), session_path)
writeLines(c(
  paste("tag:", tag),
  paste("started_this_invocation:", format(run_start, tz = "America/Los_Angeles", usetz = TRUE)),
  paste("finished:", format(run_end, tz = "America/Los_Angeles", usetz = TRUE)),
  paste("wall_seconds_this_invocation:", as.numeric(difftime(run_end, run_start, units = "secs"))),
  paste("resumed:", resume),
  paste("B:", B_outer),
  paste("n:", N_OBS),
  paste("global_alpha:", GLOBAL_ALPHA),
  paste("beta_tree_family_budget:", BETA_TREE_FAMILY_ALPHA),
  paste("clopper_pearson_family_budget:", CP_FAMILY_ALPHA),
  paste("guaranteed_global_bound:", GUARANTEED_GLOBAL_BOUND),
  paste("m_grid:", paste(M_GRID, collapse = ",")),
  paste("ratio_grid:", paste(RATIO_GRID, collapse = ",")),
  "data_seeds: 1:B",
  "legacy_mc_base_seeds: 100000 + replicate_id",
  "extension_seeds: 1000000 + 100000 * segment_id + replicate_id",
  paste("beta_tree_functions_md5:", hash_file(file.path(PROJECT_ROOT, "beta_tree_functions.R"))),
  paste("mc_example_md5:", hash_file(file.path(PROJECT_ROOT, "mc_example.R"))),
  paste("previous_full_raw_md5:", hash_file(file.path(PREVIOUS_RESULTS_DIR, "replicate_results_full_B1000.csv")))
), metadata_path)
message("Raw results: ", normalizePath(raw_path, winslash = "/"))

