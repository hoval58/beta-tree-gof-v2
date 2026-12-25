# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "simulations", "global_gof", "data_generators.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "competitor_methods.R"))

args <- commandArgs(TRUE)
M <- if (length(args) >= 1L) as.integer(args[[1L]]) else PILOT_NULL_CALIBRATIONS
calibration_label <- if (length(args) >= 2L) args[[2L]] else paste0("M", M)
reuse_label <- if (length(args) >= 3L) args[[3L]] else ""
if (is.na(M) || M < 99L) stop("M must be at least 99.")
if (!grepl("^[A-Za-z0-9_-]+$", calibration_label)) stop("Invalid calibration label.")
if (nzchar(reuse_label) && !grepl("^[A-Za-z0-9_-]+$", reuse_label)) {
  stop("Invalid reuse label.")
}

output_dir <- file.path(project_dir, "results", "gof_comparison", "calibration", calibration_label)
checkpoint_dir <- file.path(output_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
started <- Sys.time()
chunk_size <- 100L
reused <- NULL
if (nzchar(reuse_label)) {
  reuse_path <- file.path(
    project_dir, "results", "gof_comparison", "calibration", reuse_label,
    paste0("null_calibration_", reuse_label, ".rds")
  )
  if (!file.exists(reuse_path)) stop("Missing reusable calibration bank: ", reuse_path)
  reused <- readRDS(reuse_path)
  reused <- reused[reused$calibration_replicate <= M, ]
}

for (n in COMPARISON_SAMPLE_SIZES) {
  reused_n <- if (is.null(reused)) 0L else max(c(0L, reused$calibration_replicate[reused$n == n]))
  if (reused_n >= M) next
  starts <- seq.int(reused_n + 1L, M, by = chunk_size)
  for (first in starts) {
    last <- min(M, first + chunk_size - 1L)
    path <- file.path(checkpoint_dir, sprintf("n%d_%05d_%05d.rds", n, first, last))
    if (file.exists(path)) next
    rows <- vector("list", last - first + 1L)
    for (i in first:last) {
      seed <- comparison_calibration_seed(n, i)
      set.seed(seed)
      X <- generate_null(n)
      rows[[i - first + 1L]] <- data.frame(
        n = n, calibration_replicate = i, seed = seed,
        Projection_CvM = projection_cvm_statistic(X),
        Energy = energy_fixed_normal_statistic(X)
      )
    }
    saveRDS(do.call(rbind, rows), path)
    message(sprintf("Calibration %s: n=%d, %d/%d", calibration_label, n, last, M))
  }
}

files <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
new_calibration <- if (length(files)) do.call(rbind, lapply(files, readRDS)) else NULL
calibration <- do.call(rbind, Filter(Negate(is.null), list(reused, new_calibration)))
calibration <- calibration[!duplicated(calibration[c("n", "calibration_replicate")]), ]
calibration <- calibration[order(calibration$n, calibration$calibration_replicate), ]
counts <- table(calibration$n)
if (length(counts) != length(COMPARISON_SAMPLE_SIZES) || any(counts != M)) {
  stop("Calibration bank is incomplete.")
}
saveRDS(calibration, file.path(output_dir, paste0("null_calibration_", calibration_label, ".rds")))
utils::write.csv(calibration,
                 file.path(output_dir, paste0("null_calibration_", calibration_label, ".csv")),
                 row.names = FALSE)
metadata <- list(
  label = calibration_label, M = M, started = started, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
  sample_sizes = COMPARISON_SAMPLE_SIZES,
  reused_calibration_label = reuse_label,
  projection_directions = PROJECTION_CVM_DIRECTIONS,
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, file.path(output_dir, paste0("calibration_metadata_", calibration_label, ".rds")))
writeLines(c(
  sprintf("label: %s", calibration_label), sprintf("M: %d", M),
  sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  sprintf("projection_directions: %d", PROJECTION_CVM_DIRECTIONS),
  sprintf("reused_calibration_label: %s", reuse_label),
  "", metadata$session_info
), file.path(output_dir, paste0("calibration_session_", calibration_label, ".txt")))
message(sprintf("Completed %s in %.1f seconds.", calibration_label, metadata$elapsed_seconds))
