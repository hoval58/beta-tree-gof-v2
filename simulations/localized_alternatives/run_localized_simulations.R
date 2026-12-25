# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "localized_utils.R"))
source(file.path(script_dir, "beta_tree_adapter.R"))

args <- commandArgs(TRUE)
B_replicates <- if (length(args) >= 1L) as.integer(args[[1L]]) else 100L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("pilot_B", B_replicates)
study <- if (length(args) >= 3L) args[[3L]] else "fixed"
if (is.na(B_replicates) || B_replicates < 1L) stop("B must be a positive integer.")
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")
study <- match.arg(study, c("fixed", "region_size", "local_sqrt_n"))

grid <- localized_simulation_grid(study)
raw_dir <- file.path(project_dir, "results", "localized_alternatives", "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
run_started <- Sys.time()

for (configuration_id in seq_len(nrow(grid))) {
  specification <- grid[configuration_id, , drop = FALSE]
  checkpoint_name <- sprintf(
    "%03d_%s_n%d_eps_%s.rds", configuration_id, specification$region_label,
    specification$n, gsub("[^0-9]", "_", sprintf("%.12f", specification$epsilon))
  )
  checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
  if (file.exists(checkpoint_path)) {
    message("Skipping completed checkpoint: ", checkpoint_name)
    next
  }

  message(sprintf(
    "Running %s: region=%s, n=%d, epsilon=%.6f, B=%d",
    study, specification$region_label, specification$n,
    specification$epsilon, B_replicates
  ))
  target <- region_row_to_rectangle(specification)
  rows <- vector("list", B_replicates)

  for (replicate_id in seq_len(B_replicates)) {
    seed <- deterministic_localized_seed(
      specification$n, specification$epsilon, specification$region_label,
      replicate_id, study
    )
    set.seed(seed)
    X <- generate_localized_mixture(specification$n, specification$epsilon, target)
    result <- tryCatch(
      run_beta_tree_localized(X, LOCALIZED_ALPHA),
      error = function(e) list(error_message = conditionMessage(e))
    )

    if (!is.null(result$error_message)) {
      rows[[replicate_id]] <- data.frame(
        replicate = replicate_id, seed = seed, n = specification$n,
        alpha = LOCALIZED_ALPHA, study = study,
        region_label = specification$region_label,
        A_xmin = specification$A_xmin, A_xmax = specification$A_xmax,
        A_ymin = specification$A_ymin, A_ymax = specification$A_ymax,
        area_A = specification$area_A, epsilon = specification$epsilon,
        c = specification$c, reject = NA,
        beta_tree_score = NA_real_, number_of_tree_nodes = NA_integer_,
        number_of_significant_regions = NA_integer_,
        number_of_minimal_significant_regions = NA_integer_,
        area_Ahat = NA_real_, intersection_area = NA_real_,
        precision = NA_real_, recall = NA_real_, IoU = NA_real_,
        IoU_unconditional = NA_real_, runtime_seconds = NA_real_,
        error_message = result$error_message, stringsAsFactors = FALSE
      )
      next
    }

    if (result$reject) {
      metrics <- localization_metrics(result$minimal_significant_rectangles, target)
      conditional <- metrics[c("precision", "recall", "IoU")]
      unconditional_IoU <- metrics[["IoU"]]
    } else {
      metrics <- c(area_Ahat = 0, intersection_area = 0)
      conditional <- c(precision = NA_real_, recall = NA_real_, IoU = NA_real_)
      unconditional_IoU <- 0
    }

    rows[[replicate_id]] <- data.frame(
      replicate = replicate_id, seed = seed, n = specification$n,
      alpha = LOCALIZED_ALPHA, study = study,
      region_label = specification$region_label,
      A_xmin = specification$A_xmin, A_xmax = specification$A_xmax,
      A_ymin = specification$A_ymin, A_ymax = specification$A_ymax,
      area_A = specification$area_A, epsilon = specification$epsilon,
      c = specification$c, reject = result$reject,
      beta_tree_score = result$beta_tree_score,
      number_of_tree_nodes = result$number_of_tree_nodes,
      number_of_significant_regions = result$number_of_significant_regions,
      number_of_minimal_significant_regions = result$number_of_minimal_significant_regions,
      area_Ahat = metrics[["area_Ahat"]],
      intersection_area = metrics[["intersection_area"]],
      precision = conditional[["precision"]], recall = conditional[["recall"]],
      IoU = conditional[["IoU"]], IoU_unconditional = unconditional_IoU,
      runtime_seconds = result$runtime_seconds, error_message = "",
      stringsAsFactors = FALSE
    )
  }
  saveRDS(do.call(rbind, rows), checkpoint_path)
}

checkpoint_files <- list.files(checkpoint_dir, pattern = "\\.rds$", full.names = TRUE)
if (length(checkpoint_files) != nrow(grid)) {
  stop(sprintf("Expected %d checkpoints but found %d.", nrow(grid), length(checkpoint_files)))
}
raw_results <- do.call(rbind, lapply(checkpoint_files, readRDS))
raw_results <- raw_results[order(raw_results$region_label, raw_results$n,
                                 raw_results$epsilon, raw_results$replicate), ]
row.names(raw_results) <- NULL
raw_rds <- file.path(raw_dir, paste0("localized_raw_", run_label, ".rds"))
raw_csv <- file.path(raw_dir, paste0("localized_raw_", run_label, ".csv"))
saveRDS(raw_results, raw_rds)
utils::write.csv(raw_results, raw_csv, row.names = FALSE, na = "")

metadata <- list(
  run_label = run_label, study = study, B = B_replicates,
  started = run_started, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_started, units = "secs")),
  configurations = nrow(grid), expected_rows = nrow(grid) * B_replicates,
  rows = nrow(raw_results), failures = sum(is.na(raw_results$reject)),
  session_info = capture.output(sessionInfo())
)
saveRDS(metadata, file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))
writeLines(c(
  sprintf("run_label: %s", metadata$run_label),
  sprintf("study: %s", metadata$study), sprintf("B: %d", metadata$B),
  sprintf("started: %s", metadata$started), sprintf("finished: %s", metadata$finished),
  sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  sprintf("configurations: %d", metadata$configurations),
  sprintf("rows: %d", metadata$rows), sprintf("failures: %d", metadata$failures),
  "", metadata$session_info
), file.path(raw_dir, paste0("session_info_", run_label, ".txt")))
message(sprintf("Completed %s in %.1f seconds; %d rows and %d failures.",
                run_label, metadata$elapsed_seconds, metadata$rows, metadata$failures))
