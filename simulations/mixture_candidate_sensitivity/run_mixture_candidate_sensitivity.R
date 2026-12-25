# SPDX-License-Identifier: AGPL-3.0-only
args <- commandArgs(trailingOnly = TRUE)
arg_value <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

phase <- arg_value("phase", "pilot_B50")
B <- as.integer(arg_value("replicates", if (phase == "pilot_B50") "50" else "1000"))
validate_legacy <- tolower(arg_value("validate-legacy", if (phase == "pilot_B50") "true" else "false")) == "true"
checkpoint_every <- as.integer(arg_value("checkpoint-every", "5"))
workers <- as.integer(arg_value("workers", as.character(max(1L, min(10L, parallel::detectCores() - 2L)))))

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
experiment_dir <- dirname(script_path)
project_root <- normalizePath(file.path(experiment_dir, "..", ".."), mustWork = TRUE)
local_library <- file.path(project_root, ".r-library")
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
if (!requireNamespace("mvtnorm", quietly = TRUE)) stop("Package 'mvtnorm' is required; install it in .r-library.")

source(file.path(project_root, "beta_tree_functions.R"), local = FALSE)
source(file.path(experiment_dir, "mixture_candidate_sensitivity_utils.R"), local = FALSE)
stopifnot(unit_check_selection_rule())

out_dir <- file.path(project_root, "results", "mixture_candidate_sensitivity", phase)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
checkpoint_file <- file.path(out_dir, "checkpoint.rds")
started_at <- Sys.time()
result <- list(scores = list(), selections = list(), validation = list(), completed = character(),
               started_at = started_at)
if (file.exists(checkpoint_file)) {
  result <- readRDS(checkpoint_file)
  if (is.null(result$started_at)) result$started_at <- started_at
  message(sprintf("Resuming %s with %d completed setting/replicate jobs.", phase, length(result$completed)))
}

atomic_save <- function(object, path) {
  tmp <- paste0(path, ".tmp")
  saveRDS(object, tmp)
  if (file.exists(path)) unlink(path)
  if (!file.rename(tmp, path)) stop("Could not atomically update checkpoint: ", path)
}

jobs <- do.call(rbind, lapply(names(mixture_settings), function(setting_name) {
  data.frame(setting = setting_name, replicate = seq_len(B), stringsAsFactors = FALSE)
}))
jobs$key <- paste(jobs$setting, jobs$replicate, sep = ":")
jobs <- jobs[!jobs$key %in% result$completed, , drop = FALSE]

run_job <- function(job, validate_legacy) {
  setting_name <- as.character(job$setting)
  replicate <- as.integer(job$replicate)
  key <- paste(setting_name, replicate, sep = ":")
  job_started <- Sys.time()
  ans <- tryCatch(run_replicate(setting_name, replicate, validate_legacy = validate_legacy),
                  error = function(e) {
                    ranges <- names(candidate_ranges)
                    list(
                      scores = data.frame(candidate = NA_integer_, score = NA_real_, status = "failure",
                                          error = conditionMessage(e), fit_seconds = NA_real_, score_seconds = NA_real_,
                                          tot_withinss = NA_real_, fit_method = NA_character_, setting = setting_name,
                                          replicate = replicate, seed = replicate, tree_nodes = NA_integer_),
                      selections = data.frame(setting = setting_name, replicate = replicate, seed = replicate,
                                              candidate_range = ranges, status = "failure", selected = NA_integer_,
                                              selected_score = NA_real_, selected_score_one = NA,
                                              selection_reason = "replicate_error", differs_from_baseline = NA),
                      validation = data.frame(setting = setting_name, replicate = replicate,
                                              legacy_checked = validate_legacy, legacy_match = FALSE,
                                              legacy_selected = NA_integer_, legacy_max_score_diff = NA_real_,
                                              legacy_error = conditionMessage(e), one_mean_max_abs_diff = NA_real_,
                                              one_covariance_max_abs_diff = NA_real_, one_weight_max_abs_diff = NA_real_,
                                              elapsed_seconds = as.numeric(difftime(Sys.time(), job_started, units = "secs"))))
                  })
  list(key = key, setting = setting_name, replicate = replicate, answer = ans,
       wall_seconds = as.numeric(difftime(Sys.time(), job_started, units = "secs")))
}

cluster <- NULL
if (workers > 1L && nrow(jobs) > 1L) {
  cluster <- parallel::makeCluster(min(workers, nrow(jobs)), outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  parallel::clusterCall(cluster, function(project_root, experiment_dir) {
    local_library <- file.path(project_root, ".r-library")
    if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
    source(file.path(project_root, "beta_tree_functions.R"), local = .GlobalEnv)
    source(file.path(experiment_dir, "mixture_candidate_sensitivity_utils.R"), local = .GlobalEnv)
    NULL
  }, project_root, experiment_dir)
}

batch_size <- max(1L, checkpoint_every * max(1L, min(workers, nrow(jobs))))
batches <- if (nrow(jobs)) split(seq_len(nrow(jobs)), ceiling(seq_len(nrow(jobs)) / batch_size)) else list()
for (batch_indices in batches) {
  batch <- lapply(batch_indices, function(i) jobs[i, , drop = FALSE])
  message(sprintf("[%s] starting batch of %d jobs (%d/%d already complete)",
                  format(Sys.time(), "%Y-%m-%d %H:%M:%S"), length(batch),
                  length(result$completed), 2L * B))
  answers <- if (is.null(cluster)) {
    lapply(batch, run_job, validate_legacy = validate_legacy)
  } else {
    parallel::parLapplyLB(cluster, batch, run_job, validate_legacy = validate_legacy)
  }
  for (item in answers) {
    result$scores[[item$key]] <- item$answer$scores
    result$selections[[item$key]] <- item$answer$selections
    result$validation[[item$key]] <- item$answer$validation
    result$completed <- c(result$completed, item$key)
    message(sprintf("[%s] %s replicate %d/%d finished in %.1f seconds",
                    format(Sys.time(), "%Y-%m-%d %H:%M:%S"), item$setting,
                    item$replicate, B, item$wall_seconds))
  }
  atomic_save(result, checkpoint_file)
}
if (!is.null(cluster)) {
  parallel::stopCluster(cluster)
  cluster <- NULL
}
atomic_save(result, checkpoint_file)
summary <- write_outputs(result, out_dir, phase, B, result$started_at, Sys.time())
print(summary[, c("setting", "candidate_range", "successful_replicates", "failures",
                  "recovery_probability", "mcse", "mean_selected", "proportion_differs_from_baseline")], row.names = FALSE)
message("Completed. Outputs: ", out_dir)
