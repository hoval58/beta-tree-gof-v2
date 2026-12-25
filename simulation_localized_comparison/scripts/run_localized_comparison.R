# SPDX-License-Identifier: AGPL-3.0-only
# Checkpointed paired runner. Arguments: B, run label, workers, KSD bootstraps,
# and whether to run full Beta-tree invariance diagnostics.

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1L]])))
source(file.path(script_dir, "localized_comparison_utils.R"))

args <- commandArgs(TRUE)
B <- if (length(args) >= 1L) as.integer(args[[1L]]) else 50L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("pilot_B", B)
workers <- if (length(args) >= 3L) as.integer(args[[3L]]) else 8L
nboot <- if (length(args) >= 4L) as.integer(args[[4L]]) else LOCALIZED_COMPARISON_KSD_BOOTSTRAPS
check_invariance <- if (length(args) >= 5L) tolower(args[[5L]]) == "true" else B <= 50L
if (is.na(B) || B < 1L || B > 1000L) stop("B must be between 1 and 1000.")
if (is.na(workers) || workers < 1L) stop("workers must be positive.")
if (is.na(nboot) || nboot < 99L) stop("nboot must be at least 99.")
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")

raw_dir <- file.path(RESULTS_ROOT, "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
state_path <- file.path(raw_dir, "run_state.rds")
raw_rds <- file.path(raw_dir, paste0("localized_comparison_raw_", run_label, ".rds"))
raw_csv <- file.path(raw_dir, paste0("localized_comparison_raw_", run_label, ".csv"))
validation_csv <- file.path(raw_dir, paste0("invariance_diagnostics_", run_label, ".csv"))
metadata_rds <- file.path(raw_dir, paste0("run_metadata_", run_label, ".rds"))
session_txt <- file.path(raw_dir, paste0("session_info_", run_label, ".txt"))
if (any(file.exists(c(raw_rds, raw_csv, validation_csv, metadata_rds, session_txt)))) {
  stop("Refusing to overwrite completed run outputs.")
}

calibration_with_path <- load_localized_comparison_calibration()
calibration <- calibration_with_path[c("Projection_CvM", "Energy")]
previous_beta <- load_previous_localized_beta(B)
previous_path <- attr(previous_beta, "source_path")
atomic_save_localized <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (file.exists(path)) unlink(path)
  if (!file.rename(temporary, path)) stop("Could not atomically update ", path)
}
if (file.exists(state_path)) {
  run_state <- readRDS(state_path)
  if (!identical(run_state$B, B) || !identical(run_state$nboot, nboot) ||
      !identical(run_state$check_invariance, check_invariance)) {
    stop("Existing run state has incompatible arguments.")
  }
  run_started <- run_state$started
} else {
  run_started <- Sys.time()
  atomic_save_localized(list(
    started = run_started, B = B, nboot = nboot,
    check_invariance = check_invariance
  ), state_path)
}

cluster <- NULL
if (workers > 1L) {
  cluster <- parallel::makeCluster(workers, outfile = "")
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  util_path <- file.path(script_dir, "localized_comparison_utils.R")
  parallel::clusterCall(cluster, function(root, util) {
    setwd(root)
    source(util, local = .GlobalEnv)
    NULL
  }, PROJECT_ROOT, util_path)
}

for (epsilon in LOCALIZED_COMPARISON_EPSILONS) {
  checkpoint_name <- sprintf("epsilon_%s.rds", gsub("[^0-9]", "_", sprintf("%.2f", epsilon)))
  checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
  checkpoint <- if (file.exists(checkpoint_path)) readRDS(checkpoint_path) else
    list(rows = NULL, validation = NULL, completed_replicates = integer())
  if (is.null(checkpoint$completed_replicates) && !is.null(checkpoint$validation)) {
    checkpoint$completed_replicates <- sort(unique(checkpoint$validation$replicate))
  }
  completed_replicates <- sort(unique(as.integer(checkpoint$completed_replicates)))
  if (length(completed_replicates) == B) {
    message("Skipping completed checkpoint: ", checkpoint_name)
    next
  }
  message(sprintf("Running localized comparison: epsilon=%.2f, B=%d, %d already complete",
                  epsilon, B, length(completed_replicates)))
  beta_epsilon <- previous_beta[previous_beta$epsilon == epsilon, , drop = FALSE]
  beta_epsilon <- beta_epsilon[match(seq_len(B), beta_epsilon$replicate), , drop = FALSE]
  replicate_ids <- setdiff(seq_len(B), completed_replicates)
  work <- function(replicate_id, epsilon, calibration, beta_epsilon, nboot, check_invariance) {
    simulate_localized_comparison_replicate(
      replicate_id = replicate_id, epsilon = epsilon, calibration = calibration,
      reused_beta_row = beta_epsilon[replicate_id, , drop = FALSE], nboot = nboot,
      check_invariance = check_invariance
    )
  }
  chunk_size <- max(1L, workers * 5L)
  chunks <- split(replicate_ids, ceiling(seq_along(replicate_ids) / chunk_size))
  for (chunk_ids in chunks) {
    parts <- if (is.null(cluster)) {
      lapply(chunk_ids, work, epsilon, calibration, beta_epsilon, nboot, check_invariance)
    } else {
      parallel::parLapplyLB(
        cluster, chunk_ids, work, epsilon, calibration, beta_epsilon, nboot, check_invariance
      )
    }
    checkpoint$rows <- rbind(
      checkpoint$rows, do.call(rbind, lapply(parts, `[[`, "rows"))
    )
    checkpoint$validation <- rbind(
      checkpoint$validation, do.call(rbind, lapply(parts, `[[`, "validation"))
    )
    checkpoint$completed_replicates <- sort(unique(c(
      checkpoint$completed_replicates, chunk_ids
    )))
    atomic_save_localized(checkpoint, checkpoint_path)
    message(sprintf("Checkpoint progress: epsilon=%.2f, %d/%d replicates",
                    epsilon, length(checkpoint$completed_replicates), B))
  }
  if (nrow(checkpoint$rows) != B * length(LOCALIZED_COMPARISON_METHODS) ||
      nrow(checkpoint$validation) != B ||
      !identical(checkpoint$completed_replicates, seq_len(B))) {
    stop("Unexpected checkpoint contents for epsilon=", epsilon)
  }
  message(sprintf("Checkpoint complete: epsilon=%.2f", epsilon))
}

if (!is.null(cluster)) {
  parallel::stopCluster(cluster)
  cluster <- NULL
}
checkpoint_files <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
if (length(checkpoint_files) != length(LOCALIZED_COMPARISON_EPSILONS)) {
  stop("Checkpoint set is incomplete.")
}
checkpoints <- lapply(checkpoint_files, readRDS)
if (any(vapply(checkpoints, function(x) {
  nrow(x$rows) != B * length(LOCALIZED_COMPARISON_METHODS) ||
    nrow(x$validation) != B ||
    !identical(sort(unique(as.integer(x$completed_replicates))), seq_len(B))
}, logical(1L)))) stop("At least one epsilon checkpoint is partial or invalid.")
raw <- do.call(rbind, lapply(checkpoints, `[[`, "rows"))
validation <- do.call(rbind, lapply(checkpoints, `[[`, "validation"))
raw <- raw[order(raw$epsilon, raw$replicate, match(raw$method, LOCALIZED_COMPARISON_METHODS)), ]
validation <- validation[order(validation$epsilon, validation$replicate), ]
row.names(raw) <- row.names(validation) <- NULL
saveRDS(raw, raw_rds)
write.csv(raw, raw_csv, row.names = FALSE)
write.csv(validation, validation_csv, row.names = FALSE)

metadata <- list(
  run_label = run_label, B = B, workers = workers, KSD_bootstraps = nboot,
  check_invariance = check_invariance, n = LOCALIZED_COMPARISON_N,
  epsilon_grid = LOCALIZED_COMPARISON_EPSILONS, alpha = LOCALIZED_COMPARISON_ALPHA,
  region = LOCALIZED_COMPARISON_REGION,
  calibration_label = LOCALIZED_COMPARISON_CALIBRATION_LABEL,
  calibration_size = LOCALIZED_COMPARISON_CALIBRATION_SIZE,
  calibration_md5 = unname(tools::md5sum(calibration_with_path$path)),
  reused_beta_path = normalizePath(previous_path),
  reused_beta_md5 = unname(tools::md5sum(previous_path)),
  started = run_started, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_started, units = "secs")),
  failures = sum(is.na(raw$reject) | nzchar(raw$error_message)),
  hardware = list(
    machine = unname(Sys.info()[["machine"]]),
    operating_system = unname(Sys.info()[["sysname"]]),
    operating_system_release = unname(Sys.info()[["release"]]),
    processor_identifier = Sys.getenv("PROCESSOR_IDENTIFIER", unset = "not reported"),
    logical_cores_detected = parallel::detectCores(logical = TRUE),
    physical_cores_detected = parallel::detectCores(logical = FALSE)
  ),
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, metadata_rds)
writeLines(c(
  sprintf("run_label: %s", run_label), sprintf("B: %d", B),
  sprintf("workers: %d", workers), sprintf("KSD_bootstraps: %d", nboot),
  sprintf("check_invariance: %s", check_invariance),
  sprintf("n: %d", LOCALIZED_COMPARISON_N), sprintf("alpha: %.2f", LOCALIZED_COMPARISON_ALPHA),
  sprintf("epsilon_grid: %s", paste(LOCALIZED_COMPARISON_EPSILONS, collapse = ",")),
  sprintf("region: [%g,%g]x[%g,%g]", LOCALIZED_COMPARISON_REGION[["xmin"]],
          LOCALIZED_COMPARISON_REGION[["xmax"]], LOCALIZED_COMPARISON_REGION[["ymin"]],
          LOCALIZED_COMPARISON_REGION[["ymax"]]),
  sprintf("calibration_label: %s", LOCALIZED_COMPARISON_CALIBRATION_LABEL),
  sprintf("calibration_size: %d", LOCALIZED_COMPARISON_CALIBRATION_SIZE),
  sprintf("calibration_md5: %s", metadata$calibration_md5),
  sprintf("reused_beta_path: %s", metadata$reused_beta_path),
  sprintf("reused_beta_md5: %s", metadata$reused_beta_md5),
  sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  sprintf("failures: %d", metadata$failures),
  sprintf("machine: %s", metadata$hardware$machine),
  sprintf("operating_system: %s %s", metadata$hardware$operating_system,
          metadata$hardware$operating_system_release),
  sprintf("processor_identifier: %s", metadata$hardware$processor_identifier),
  sprintf("logical_cores_detected: %s", metadata$hardware$logical_cores_detected),
  sprintf("physical_cores_detected: %s", metadata$hardware$physical_cores_detected),
  "", metadata$session_info
), session_txt)
message(sprintf("Completed %s in %.1f seconds; %d raw rows.",
                run_label, metadata$elapsed_seconds, nrow(raw)))
