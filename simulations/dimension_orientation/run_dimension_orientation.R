# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "dimension_orientation_utils.R"))

args <- commandArgs(TRUE)
B <- if (length(args) >= 1L) as.integer(args[[1L]]) else 100L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("pilot_B", B)
mode <- if (length(args) >= 3L) args[[3L]] else "pilot"
workers <- if (length(args) >= 4L) as.integer(args[[4L]]) else 1L
if (is.na(B) || B < 1L) stop("B must be a positive integer.")
if (is.na(workers) || workers < 1L) stop("workers must be positive.")
if (!mode %in% c("pilot", "null", "main", "permutation", "rotation")) {
  stop("mode must be pilot, null, main, permutation, or rotation.")
}
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")

raw_dir <- file.path(project_dir, "results", "dimension_orientation", "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
metadata_path <- file.path(raw_dir, paste0("run_metadata_", run_label, ".rds"))
if (file.exists(metadata_path)) {
  old <- readRDS(metadata_path)
  if (!identical(old$B, B) || !identical(old$mode, mode)) {
    stop("The existing run label was created with different B or mode; choose a new label.")
  }
}

tasks <- switch(
  mode,
  pilot = standard_tasks("pilot"), null = standard_tasks("null"),
  main = standard_tasks("main"), permutation = permutation_tasks(),
  rotation = rotation_tasks()
)
run_start <- Sys.time()
cluster <- NULL
if (workers > 1L) {
  cluster <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  invisible(parallel::clusterCall(
    cluster,
    function(core_path, utils_path) {
      source(core_path)
      source(utils_path)
      NULL
    },
    file.path(project_dir, "beta_tree_functions.R"),
    file.path(script_dir, "dimension_orientation_utils.R")
  ))
}

for (i in seq_len(nrow(tasks))) {
  task <- tasks[i, , drop = FALSE]
  checkpoint_name <- sprintf("%03d_%s.rds", i, configuration_slug(task))
  checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
  if (file.exists(checkpoint_path)) {
    message("Skipping completed checkpoint: ", checkpoint_name)
    next
  }
  message(sprintf(
    "Running %s: d=%d, delta=%.2f, orientation=%s, position=%s, B=%d",
    task$experiment, task$d, task$delta,
    ifelse(is.na(task$orientation), "NA", task$orientation),
    ifelse(is.na(task$signal_position), "NA", task$signal_position), B
  ))
  replicate_ids <- seq_len(B)
  runner <- if (mode == "permutation") {
    simulate_permutation_replicate
  } else {
    simulate_standard_replicate
  }
  if (is.null(cluster)) {
    rows <- lapply(replicate_ids, runner, task = task,
                   n = DO_SAMPLE_SIZE, alpha = DO_ALPHA)
  } else {
    rows <- parallel::parLapply(
      cluster, replicate_ids, runner, task = task,
      n = DO_SAMPLE_SIZE, alpha = DO_ALPHA
    )
  }
  checkpoint <- do.call(rbind, rows)
  expected <- if (mode == "permutation") B * task$d else B
  if (nrow(checkpoint) != expected) stop("Unexpected checkpoint row count.")
  saveRDS(checkpoint, checkpoint_path)
}

checkpoint_files <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
if (length(checkpoint_files) != nrow(tasks)) {
  stop("Run is incomplete: expected ", nrow(tasks), " checkpoints, found ",
       length(checkpoint_files), ".")
}
raw <- do.call(rbind, lapply(checkpoint_files, readRDS))
raw <- raw[order(raw$experiment, raw$d, raw$delta, raw$orientation,
                 raw$signal_coordinate, raw$replicate, na.last = TRUE), ]
row.names(raw) <- NULL
raw_rds <- file.path(raw_dir, paste0("dimension_orientation_raw_", run_label, ".rds"))
saveRDS(raw, raw_rds)
utils::write.csv(raw, sub("[.]rds$", ".csv", raw_rds), row.names = FALSE)

metadata <- list(
  run_label = run_label, mode = mode, B = B, n = DO_SAMPLE_SIZE,
  alpha = DO_ALPHA, workers = workers, tasks = tasks, started = run_start,
  finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_start, units = "secs")),
  core_file = normalizePath(file.path(project_dir, "beta_tree_functions.R")),
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, metadata_path)
writeLines(c(
  sprintf("run_label: %s", run_label), sprintf("mode: %s", mode),
  sprintf("B: %d", B), sprintf("n: %d", DO_SAMPLE_SIZE),
  sprintf("alpha: %.2f", DO_ALPHA), sprintf("workers: %d", workers),
  sprintf("elapsed_seconds: %.9f", metadata$elapsed_seconds), "",
  metadata$session_info
), file.path(raw_dir, paste0("session_info_", run_label, ".txt")))
message(sprintf("Completed %s in %.3f seconds; %d raw rows.",
                run_label, metadata$elapsed_seconds, nrow(raw)))
