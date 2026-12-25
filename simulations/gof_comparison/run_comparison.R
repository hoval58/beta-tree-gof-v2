# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))

.libPaths(c(file.path(script_dir, "library"), .libPaths()))
source(file.path(project_dir, "simulations", "global_gof", "data_generators.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "competitor_methods.R"))

args <- commandArgs(TRUE)
B <- if (length(args) >= 1L) as.integer(args[[1L]]) else 100L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("pilot_B", B)
mode <- if (length(args) >= 3L) args[[3L]] else "pilot"
calibration_label <- if (length(args) >= 4L) args[[4L]] else paste0("M", PILOT_NULL_CALIBRATIONS)
nboot <- if (length(args) >= 5L) as.integer(args[[5L]]) else KSD_BOOTSTRAPS
workers <- if (length(args) >= 6L) as.integer(args[[6L]]) else 1L

if (is.na(B) || B < 1L || B > 1000L) stop("B must be between 1 and 1000.")
if (is.na(nboot) || nboot < 99L) stop("KSD nboot must be at least 99.")
if (is.na(workers) || workers < 1L) stop("workers must be a positive integer.")
if (!mode %in% c("null", "pilot", "full")) stop("mode must be null, pilot, or full.")
for (label in c(run_label, calibration_label)) {
  if (!grepl("^[A-Za-z0-9_-]+$", label)) stop("Invalid label: ", label)
}

calibration_path <- file.path(
  project_dir, "results", "gof_comparison", "calibration", calibration_label,
  paste0("null_calibration_", calibration_label, ".rds")
)
if (!file.exists(calibration_path)) {
  stop("Missing calibration bank: ", calibration_path,
       "\nRun build_null_calibration.R first.")
}
calibration_all <- readRDS(calibration_path)

beta_path <- file.path(
  project_dir, "results", "global_gof", "raw", "final_B1000",
  "global_gof_raw_final_B1000.rds"
)
if (!file.exists(beta_path)) stop("Missing existing Beta-tree results: ", beta_path)
beta_all <- readRDS(beta_path)

raw_dir <- file.path(project_dir, "results", "gof_comparison", "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
tasks <- comparison_tasks(mode)
run_start <- Sys.time()

dataset_fingerprint <- function(X) {
  n <- nrow(X)
  weights <- seq_len(n) / n
  sum(X[, 1L] * weights + X[, 2L] * rev(weights))
}

failed_method_result <- function(error_message, started) {
  list(
    statistic = NA_real_, p_value = NA_real_,
    runtime_seconds = unname(proc.time()[["elapsed"]] - started),
    inner_replicates = NA_integer_, tuning = "", error_message = error_message
  )
}

safe_method <- function(expression) {
  started <- proc.time()[["elapsed"]]
  tryCatch(
    {
      result <- force(expression)
      result$error_message <- ""
      result
    },
    error = function(e) failed_method_result(conditionMessage(e), started)
  )
}

simulate_competitors_for_replicate <- function(
    replicate_id, specification, effect_index, n_index, calibration, nboot) {
  n <- as.integer(specification$n)
  seed <- deterministic_seed(
    specification$alternative, effect_index, n_index, replicate_id
  )
  set.seed(seed)
  X <- generate_dataset(specification$alternative, n, specification$effect)
  fingerprint <- dataset_fingerprint(X)

  method_results <- list(
    `Projection-CvM` = safe_method(run_projection_cvm(X, calibration)),
    KSD = safe_method(run_ksd(
      X, nboot = nboot, method_seed = comparison_method_seed(seed, "KSD")
    )),
    Energy = safe_method(run_energy_fixed(X, calibration))
  )

  rows <- vector("list", length(method_results) * length(COMPARISON_ALPHA_LEVELS))
  row_index <- 0L
  for (method_name in names(method_results)) {
    result <- method_results[[method_name]]
    for (alpha in COMPARISON_ALPHA_LEVELS) {
      row_index <- row_index + 1L
      p_value <- result$p_value
      rows[[row_index]] <- data.frame(
        replicate = replicate_id,
        seed = seed,
        method_seed = if (method_name == "KSD") comparison_method_seed(seed, "KSD") else NA_integer_,
        dataset_fingerprint = fingerprint,
        n = n,
        alpha = alpha,
        alternative = specification$alternative,
        effect = specification$effect,
        effect_label = specification$effect_label,
        method = method_name,
        reject = if (is.finite(p_value)) p_value <= alpha else NA,
        p_value = p_value,
        statistic = result$statistic,
        runtime_seconds = result$runtime_seconds,
        inner_calibration_replicates = result$inner_replicates,
        tuning = result$tuning,
        calibration_label = calibration_label,
        beta_tree_score = NA_real_,
        number_of_tree_nodes = NA_integer_,
        number_of_significant_regions = NA_integer_,
        error_message = result$error_message,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, rows)
}

cluster <- NULL
if (workers > 1L) {
  cluster <- parallel::makeCluster(workers)
  on.exit(parallel::stopCluster(cluster), add = TRUE)
  invisible(parallel::clusterCall(cluster, function(local_library) {
    .libPaths(c(local_library, .libPaths()))
    NULL
  }, file.path(script_dir, "library")))
  export_names <- c(
    "COMPARISON_ALPHA_LEVELS", "PROJECTION_CVM_DIRECTIONS", "calibration_label",
    "comparison_method_seed", "dataset_fingerprint", "deterministic_seed",
    "energy_fixed_normal_statistic", "failed_method_result", "generate_dataset",
    "generate_null", "generate_location", "generate_correlation", "generate_heavy_tail",
    "generate_multimodal", "monte_carlo_right_pvalue", "normal2_expected_distance",
    "projection_cvm_statistic", "projection_directions_2d", "run_energy_fixed",
    "run_ksd", "run_projection_cvm", "safe_method", "simulate_competitors_for_replicate",
    "standard_normal_score", "univariate_cvm_uniform_statistic"
  )
  parallel::clusterExport(cluster, export_names, envir = environment())
}

for (task_index in seq_len(nrow(tasks))) {
  specification <- tasks[task_index, , drop = FALSE]
  grid <- simulation_grid()
  grid_index <- specification$grid_index
  family_rows <- which(grid$alternative == specification$alternative)
  effect_index <- match(grid_index, family_rows)
  n_index <- specification$n_index
  n <- specification$n
  checkpoint_name <- sprintf(
    "%02d_%s_%s_n%d.rds", grid_index, specification$alternative,
    gsub("[^A-Za-z0-9]", "_", specification$effect_label), n
  )
  checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
  if (file.exists(checkpoint_path)) {
    message("Skipping completed checkpoint: ", checkpoint_name)
    next
  }

  message(sprintf(
    "Running paired competitors: %s %s, n=%d, B=%d",
    specification$alternative, specification$effect_label, n, B
  ))
  calibration_n <- calibration_all[calibration_all$n == n, , drop = FALSE]
  calibration <- list(
    Projection_CvM = calibration_n$Projection_CvM,
    Energy = calibration_n$Energy
  )
  replicate_ids <- seq_len(B)
  if (is.null(cluster)) {
    competitor_rows <- lapply(
      replicate_ids, simulate_competitors_for_replicate,
      specification = specification, effect_index = effect_index, n_index = n_index,
      calibration = calibration, nboot = nboot
    )
  } else {
    competitor_rows <- parallel::parLapply(
      cluster, replicate_ids, simulate_competitors_for_replicate,
      specification = specification, effect_index = effect_index, n_index = n_index,
      calibration = calibration, nboot = nboot
    )
  }
  competitors <- do.call(rbind, competitor_rows)

  beta <- beta_all[
    beta_all$alternative == specification$alternative &
      beta_all$effect == specification$effect & beta_all$n == n &
      beta_all$replicate <= B,
    , drop = FALSE
  ]
  expected_beta_rows <- B * length(COMPARISON_ALPHA_LEVELS)
  if (nrow(beta) != expected_beta_rows) {
    stop("Existing Beta-tree rows incomplete for ", checkpoint_name,
         ": expected ", expected_beta_rows, ", found ", nrow(beta))
  }
  fingerprints <- unique(competitors[c("replicate", "dataset_fingerprint")])
  beta <- merge(beta, fingerprints, by = "replicate", all.x = TRUE, sort = FALSE)
  beta_standard <- data.frame(
    replicate = beta$replicate,
    seed = beta$seed,
    method_seed = NA_integer_,
    dataset_fingerprint = beta$dataset_fingerprint,
    n = beta$n,
    alpha = beta$alpha,
    alternative = beta$alternative,
    effect = beta$effect,
    effect_label = beta$effect_label,
    method = "Beta-tree",
    reject = beta$reject,
    p_value = NA_real_,
    statistic = beta$score,
    runtime_seconds = beta$runtime_seconds,
    inner_calibration_replicates = NA_integer_,
    tuning = "Existing weighted-Bonferroni Beta-tree procedure",
    calibration_label = "not_applicable",
    beta_tree_score = beta$score,
    number_of_tree_nodes = beta$number_of_nodes,
    number_of_significant_regions = beta$number_of_significant_regions,
    error_message = beta$error_message,
    stringsAsFactors = FALSE
  )
  task_rows <- rbind(beta_standard, competitors)
  task_rows <- task_rows[order(
    task_rows$replicate, task_rows$alpha,
    match(task_rows$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
  ), ]
  row.names(task_rows) <- NULL
  saveRDS(task_rows, checkpoint_path)
}

checkpoint_files <- list.files(checkpoint_dir, pattern = "[.]rds$", full.names = TRUE)
raw_results <- do.call(rbind, lapply(checkpoint_files, readRDS))
raw_results <- raw_results[order(
  raw_results$alternative, raw_results$effect, raw_results$n,
  raw_results$replicate, raw_results$alpha,
  match(raw_results$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
), ]
row.names(raw_results) <- NULL
saveRDS(raw_results, file.path(raw_dir, paste0("gof_comparison_raw_", run_label, ".rds")))
utils::write.csv(
  raw_results, file.path(raw_dir, paste0("gof_comparison_raw_", run_label, ".csv")),
  row.names = FALSE
)

metadata <- list(
  run_label = run_label, B = B, mode = mode, calibration_label = calibration_label,
  KSD_bootstraps = nboot, workers = workers, started = run_start, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_start, units = "secs")),
  tasks = tasks, methods = c("Beta-tree", "Projection-CvM", "KSD", "Energy"),
  reused_beta_tree_file = normalizePath(beta_path),
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))
writeLines(c(
  sprintf("run_label: %s", run_label), sprintf("B: %d", B), sprintf("mode: %s", mode),
  sprintf("calibration_label: %s", calibration_label), sprintf("KSD_bootstraps: %d", nboot),
  sprintf("workers: %d", workers), sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  sprintf("reused_beta_tree_file: %s", metadata$reused_beta_tree_file),
  "", metadata$session_info
), file.path(raw_dir, paste0("session_info_", run_label, ".txt")))
message(sprintf(
  "Completed %s in %.1f seconds; %d raw rows.",
  run_label, metadata$elapsed_seconds, nrow(raw_results)
))
