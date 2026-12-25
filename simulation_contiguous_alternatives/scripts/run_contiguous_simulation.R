# SPDX-License-Identifier: AGPL-3.0-only
# Checkpointed, parallel runner for contiguous location alternatives.
# Arguments: B, run label, workers, KSD bootstraps.

command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "contiguous_utils.R"))

args <- commandArgs(TRUE)
B <- if (length(args) >= 1L) as.integer(args[[1L]]) else 50L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("pilot_B", B)
workers <- if (length(args) >= 3L) as.integer(args[[3L]]) else 6L
nboot <- if (length(args) >= 4L) as.integer(args[[4L]]) else CONTIGUOUS_KSD_BOOTSTRAPS
if (is.na(B) || B < 1L || B > 1000L) stop("B must be between 1 and 1000.")
if (is.na(workers) || workers < 1L) stop("workers must be positive.")
if (is.na(nboot) || nboot < 99L) stop("nboot must be at least 99.")
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")

raw_dir <- file.path(RESULTS_ROOT, "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
raw_rds <- file.path(raw_dir, paste0("contiguous_raw_", run_label, ".rds"))
raw_csv <- file.path(raw_dir, paste0("contiguous_raw_", run_label, ".csv"))
metadata_rds <- file.path(raw_dir, paste0("run_metadata_", run_label, ".rds"))
session_txt <- file.path(raw_dir, paste0("session_info_", run_label, ".txt"))
if (any(file.exists(c(raw_rds, raw_csv, metadata_rds, session_txt)))) {
  stop("Refusing to overwrite completed run outputs.")
}

calibration_all <- load_final_calibration()
previous_raw <- load_previous_comparison()
tasks <- contiguous_tasks()
run_start <- Sys.time()

cluster <- NULL
if (workers > 1L) {
  cluster <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  util_path <- file.path(script_dir, "contiguous_utils.R")
  invisible(parallel::clusterCall(cluster, function(root, util) {
    setwd(root)
    source(util, local = .GlobalEnv)
    NULL
  }, PROJECT_ROOT, util_path))
  parallel::clusterExport(cluster, "calibration_all", envir = environment())
}

for (task_id in seq_len(nrow(tasks))) {
  task <- tasks[task_id, , drop = FALSE]
  n <- task$n[[1L]]
  c_value <- task$c[[1L]]
  checkpoint_name <- sprintf("c%d_n%d.rds", as.integer(c_value), n)
  checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
  if (file.exists(checkpoint_path)) {
    message("Skipping completed checkpoint: ", checkpoint_name)
    next
  }
  message(sprintf("Running contiguous alternative: c=%g, n=%d, B=%d", c_value, n, B))

  if (c_value == 0) {
    rows <- standardize_reused_null(previous_raw, B)
    rows <- rows[rows$n == n, , drop = FALSE]
  } else {
    calibration_n <- calibration_all[calibration_all$n == n, , drop = FALSE]
    calibration <- list(
      Projection_CvM = calibration_n$Projection_CvM,
      Energy = calibration_n$Energy
    )
    replicate_ids <- seq_len(B)
    if (is.null(cluster)) {
      parts <- lapply(
        replicate_ids, simulate_contiguous_replicate,
        n = n, c_value = c_value, calibration = calibration, nboot = nboot
      )
    } else {
      parts <- parallel::parLapply(
        cluster, replicate_ids,
        function(replicate_id, n, c_value, nboot) {
          calibration_n <- calibration_all[calibration_all$n == n, , drop = FALSE]
          calibration <- list(
            Projection_CvM = calibration_n$Projection_CvM,
            Energy = calibration_n$Energy
          )
          simulate_contiguous_replicate(replicate_id, n, c_value, calibration, nboot)
        },
        n = n, c_value = c_value, nboot = nboot
      )
    }
    rows <- do.call(rbind, parts)
  }
  expected <- B * length(CONTIGUOUS_METHODS)
  if (nrow(rows) != expected) stop("Unexpected checkpoint row count.")
  saveRDS(rows, checkpoint_path)
}

checkpoint_files <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
if (length(checkpoint_files) != nrow(tasks)) stop("Checkpoint set is incomplete.")
raw <- do.call(rbind, lapply(checkpoint_files, readRDS))
raw <- raw[order(raw$n, raw$c, raw$replicate, match(raw$method, CONTIGUOUS_METHODS)), ]
row.names(raw) <- NULL
saveRDS(raw, raw_rds)
write.csv(raw, raw_csv, row.names = FALSE)

metadata <- list(
  run_label = run_label, B = B, workers = workers, KSD_bootstraps = nboot,
  calibration_label = CONTIGUOUS_CALIBRATION_LABEL,
  calibration_size = CONTIGUOUS_CALIBRATION_SIZE,
  sample_sizes = CONTIGUOUS_SAMPLE_SIZES, c_grid = CONTIGUOUS_C_GRID,
  alpha = CONTIGUOUS_ALPHA, tasks = tasks,
  started = run_start, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_start, units = "secs")),
  reused_null_rows = sum(raw$result_source == "reused_previous_null"),
  source_files = c(
    normalizePath(file.path(PROJECT_ROOT, "beta_tree_functions.R")),
    normalizePath(file.path(GLOBAL_DIR, "data_generators.R")),
    normalizePath(file.path(GLOBAL_DIR, "methods.R")),
    normalizePath(file.path(COMPARISON_DIR, "competitor_methods.R")),
    normalizePath(file.path(COMPARISON_DIR, "config.R"))
  ),
  calibration_md5 = unname(tools::md5sum(file.path(
    PROJECT_ROOT, "results", "gof_comparison", "calibration",
    CONTIGUOUS_CALIBRATION_LABEL,
    paste0("null_calibration_", CONTIGUOUS_CALIBRATION_LABEL, ".rds")
  ))),
  previous_raw_md5 = unname(tools::md5sum(file.path(
    PROJECT_ROOT, "results", "gof_comparison", "raw", "final_B1000",
    "gof_comparison_raw_final_B1000.rds"
  ))),
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, metadata_rds)
writeLines(c(
  sprintf("run_label: %s", run_label), sprintf("B: %d", B),
  sprintf("workers: %d", workers), sprintf("KSD_bootstraps: %d", nboot),
  sprintf("calibration_label: %s", CONTIGUOUS_CALIBRATION_LABEL),
  sprintf("calibration_size_per_n: %d", CONTIGUOUS_CALIBRATION_SIZE),
  sprintf("alpha: %.2f", CONTIGUOUS_ALPHA),
  sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  sprintf("reused_null_rows: %d", metadata$reused_null_rows),
  sprintf("calibration_md5: %s", metadata$calibration_md5),
  sprintf("previous_raw_md5: %s", metadata$previous_raw_md5),
  "", metadata$session_info
), session_txt)
message(sprintf("Completed %s in %.1f seconds; %d raw rows.",
                run_label, metadata$elapsed_seconds, nrow(raw)))

