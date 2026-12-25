# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)

source(file.path(script_dir, "config.R"))
source(file.path(paper_root, "simulations", "global_gof", "data_generators.R"))
source(file.path(paper_root, "simulations", "localized_alternatives", "localized_utils.R"))
source(file.path(paper_root, "simulations", "localized_alternatives", "beta_tree_adapter.R"))
source(file.path(script_dir, "tree_sensitivity_adapter.R"))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) match.arg(args[[1L]], c("pilot", "final")) else "pilot"
B <- if (length(args) >= 2L) as.integer(args[[2L]]) else if (mode == "pilot") 100L else 1000L
if (!is.finite(B) || B < 1L) stop("B must be a positive integer.")
tag <- if (length(args) >= 3L) args[[3L]] else sprintf("%s_B%d", mode, B)
if (!grepl("^[A-Za-z0-9_-]+$", tag)) stop("tag contains unsupported characters.")

raw_dir <- file.path(paper_root, "results", "tree_sensitivity", "raw", tag)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)
raw_csv <- file.path(raw_dir, paste0("tree_sensitivity_raw_", tag, ".csv"))
raw_rds <- file.path(raw_dir, paste0("tree_sensitivity_raw_", tag, ".rds"))
if (file.exists(raw_csv) || file.exists(raw_rds)) {
  stop("Raw output already exists for tag '", tag,
       "'. Choose a new tag to avoid overwriting prior results.")
}

stable_seed <- function(...) {
  key <- paste(..., sep = "|")
  hash <- 104729
  for (value in utf8ToInt(key)) hash <- (hash * 131 + value) %% 2147483646
  as.integer(hash + 1)
}

task_slug <- function(task) {
  coordinate <- if (is.na(task$signal_coordinate)) "none" else task$signal_coordinate
  gsub("[^A-Za-z0-9_-]", "_", sprintf(
    "%02d_%s_n%d_effect%.3f_j%s", task$task_id, task$experiment,
    task$n, task$effect, coordinate
  ))
}

make_tasks <- function() {
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- data.frame(..., stringsAsFactors = FALSE)
  for (n in TS_SAMPLE_SIZES) {
    add(experiment = "null_size", null_distribution = "N_2(0,I_2)",
        n = n, d = 2L, effect = 0, signal_coordinate = NA_integer_)
  }
  for (n in TS_SAMPLE_SIZES) for (a in TS_GLOBAL_EFFECTS) {
    add(experiment = "global_multimodal", null_distribution = "N_2(0,I_2)",
        n = n, d = 2L, effect = a, signal_coordinate = NA_integer_)
  }
  for (n in TS_SAMPLE_SIZES) for (epsilon in TS_LOCALIZED_EFFECTS) {
    add(experiment = "localized", null_distribution = "Uniform([0,1]^2)",
        n = n, d = 2L, effect = epsilon, signal_coordinate = NA_integer_)
  }
  for (coordinate in TS_HD_COORDINATES) {
    add(experiment = "hd_depth", null_distribution = "N_10(0,I_10)",
        n = TS_HD_N, d = TS_HD_D, effect = TS_HD_DELTA,
        signal_coordinate = coordinate)
  }
  tasks <- do.call(rbind, rows)
  tasks$task_id <- seq_len(nrow(tasks))
  tasks[, c("task_id", setdiff(names(tasks), "task_id"))]
}

generate_task_data <- function(task, seed) {
  set.seed(seed)
  if (task$experiment == "null_size") return(generate_null(task$n))
  if (task$experiment == "global_multimodal") {
    return(generate_multimodal(task$n, task$effect))
  }
  if (task$experiment == "localized") {
    return(generate_localized_mixture(task$n, task$effect, TS_LOCALIZED_RECTANGLE))
  }
  if (task$experiment == "hd_depth") {
    mu <- numeric(task$d)
    mu[[task$signal_coordinate]] <- task$effect
    return(matrix(rnorm(task$n * task$d), nrow = task$n, ncol = task$d) +
             matrix(mu, nrow = task$n, ncol = task$d, byrow = TRUE))
  }
  stop("Unknown task experiment.")
}

failure_result <- function(message, elapsed) {
  list(
    reject = NA, beta_tree_score = NA_real_, tested_beta_tree_score = NA_real_,
    number_of_nodes = NA_integer_, number_of_tested_nodes = NA_integer_,
    number_of_leaves = NA_integer_, maximum_depth = NA_integer_,
    number_of_significant_regions = NA_integer_,
    number_of_minimal_significant_regions = NA_integer_,
    runtime_seconds = elapsed, allocated_alpha = NA_real_,
    split_coordinates = integer(), error_message = message
  )
}

result_row <- function(result, task, replicate, seed, tree_variant, threshold,
                       metrics = rep(NA_real_, 5L)) {
  data.frame(
    replicate = replicate, seed = seed, experiment = task$experiment,
    null_distribution = task$null_distribution, n = task$n, d = task$d,
    alpha = TS_ALPHA, tree_variant = tree_variant,
    threshold_multiplier = threshold,
    min_node_size = threshold * log(task$n), effect = task$effect,
    signal_coordinate_if_applicable = task$signal_coordinate,
    reject = result$reject, beta_tree_score = result$beta_tree_score,
    tested_beta_tree_score = result$tested_beta_tree_score,
    number_of_nodes = result$number_of_nodes,
    number_of_tested_nodes = result$number_of_tested_nodes,
    number_of_leaves = result$number_of_leaves,
    maximum_depth = result$maximum_depth,
    split_coordinates_used = paste(result$split_coordinates, collapse = ","),
    allocated_alpha = result$allocated_alpha,
    number_of_significant_regions = result$number_of_significant_regions,
    number_of_minimal_significant_regions = result$number_of_minimal_significant_regions,
    runtime_seconds = result$runtime_seconds,
    area_Ahat = metrics[["area_Ahat"]], precision = metrics[["precision"]],
    recall = metrics[["recall"]], IoU = metrics[["IoU"]],
    intersection_area = metrics[["intersection_area"]],
    error_message = if (is.null(result$error_message)) "" else result$error_message,
    stringsAsFactors = FALSE
  )
}

run_one <- function(X, task, replicate, seed, tree_variant, threshold) {
  started <- proc.time()[["elapsed"]]
  result <- tryCatch({
    if (task$experiment == "localized") {
      evaluate_localized_sensitivity(X, TS_ALPHA, tree_variant, threshold)
    } else {
      evaluate_sensitivity_tree(
        X, null_distribution = "normal", alpha = TS_ALPHA,
        tree_variant = tree_variant, min_node_multiplier = threshold
      )
    }
  }, error = function(e) {
    failure_result(conditionMessage(e), proc.time()[["elapsed"]] - started)
  })

  metrics <- c(area_Ahat = NA_real_, intersection_area = NA_real_,
               precision = NA_real_, recall = NA_real_, IoU = NA_real_)
  if (task$experiment == "localized" && is.null(result$error_message)) {
    metrics <- tryCatch(
      localization_metrics(result$minimal_significant_rectangles,
                           TS_LOCALIZED_RECTANGLE),
      error = function(e) {
        result <<- failure_result(conditionMessage(e),
                                  proc.time()[["elapsed"]] - started)
        metrics
      }
    )
    result$runtime_seconds <- proc.time()[["elapsed"]] - started
  }
  result_row(result, task, replicate, seed, tree_variant, threshold, metrics)
}

tasks <- make_tasks()
message(sprintf("Running %s: B=%d, %d paired data tasks", tag, B, nrow(tasks)))
for (task_index in seq_len(nrow(tasks))) {
  task <- tasks[task_index, , drop = FALSE]
  slug <- task_slug(task)
  checkpoint <- file.path(checkpoint_dir, paste0(slug, ".rds"))
  partial_checkpoint <- file.path(checkpoint_dir, paste0(slug, "_partial.rds"))
  if (file.exists(checkpoint)) {
    message(sprintf("[%d/%d] checkpoint exists: %s", task_index, nrow(tasks), slug))
    next
  }
  message(sprintf("[%d/%d] %s", task_index, nrow(tasks), slug))
  task_results <- if (file.exists(partial_checkpoint)) readRDS(partial_checkpoint) else NULL
  first_replicate <- if (is.null(task_results)) 1L else max(task_results$replicate) + 1L
  if (first_replicate > 1L) {
    message(sprintf("  resuming at replicate %d", first_replicate))
  }
  rows <- list()
  row_index <- 0L
  variants <- if (task$experiment == "hd_depth") "full" else TS_TREE_VARIANTS
  replicate_sequence <- if (first_replicate <= B) seq.int(first_replicate, B) else integer()
  for (replicate in replicate_sequence) {
    seed <- stable_seed("tree_sensitivity_v1", task$experiment, task$n,
                        sprintf("%.8f", task$effect),
                        ifelse(is.na(task$signal_coordinate), "none",
                               task$signal_coordinate), replicate)
    X <- generate_task_data(task, seed)
    for (threshold in TS_THRESHOLD_MULTIPLIERS) for (tree_variant in variants) {
      row_index <- row_index + 1L
      rows[[row_index]] <- run_one(
        X, task, replicate, seed, tree_variant, threshold
      )
    }
    if (replicate %% 10L == 0L || replicate == B) {
      task_results <- rbind(task_results, do.call(rbind, rows))
      saveRDS(task_results, partial_checkpoint)
      rows <- list()
      row_index <- 0L
    }
  }
  saveRDS(task_results, checkpoint)
  unlink(partial_checkpoint)
}

checkpoint_files <- file.path(
  checkpoint_dir, paste0(vapply(seq_len(nrow(tasks)), function(i) {
    task_slug(tasks[i, , drop = FALSE])
  }, character(1)), ".rds")
)
missing_checkpoints <- checkpoint_files[!file.exists(checkpoint_files)]
if (length(missing_checkpoints)) {
  stop("Missing checkpoint(s): ", paste(basename(missing_checkpoints), collapse = ", "))
}
raw <- do.call(rbind, lapply(checkpoint_files, readRDS))
expected_rows <- B * (10L * 6L + 3L * 3L)
if (nrow(raw) != expected_rows) {
  stop(sprintf("Expected %d rows but assembled %d.", expected_rows, nrow(raw)))
}
write.csv(raw, raw_csv, row.names = FALSE, na = "")
saveRDS(raw, raw_rds)
writeLines(capture.output(sessionInfo()),
           file.path(raw_dir, paste0("session_info_", tag, ".txt")))
metadata <- list(
  tag = tag, mode = mode, B = B, alpha = TS_ALPHA,
  sample_sizes = TS_SAMPLE_SIZES, tree_variants = TS_TREE_VARIANTS,
  threshold_multipliers = TS_THRESHOLD_MULTIPLIERS,
  global_effects = TS_GLOBAL_EFFECTS,
  localized_effects = TS_LOCALIZED_EFFECTS,
  localized_rectangle = TS_LOCALIZED_RECTANGLE,
  high_dimensional = list(n = TS_HD_N, d = TS_HD_D, delta = TS_HD_DELTA,
                          coordinates = TS_HD_COORDINATES),
  seed_scheme = paste(
    "stable hash of tree_sensitivity_v1, experiment, n, effect,",
    "signal coordinate, and replicate; shared across variants and thresholds"
  ),
  completed = Sys.time()
)
saveRDS(metadata, file.path(raw_dir, paste0("run_metadata_", tag, ".rds")))
message("Saved ", nrow(raw), " rows to ", raw_csv)
