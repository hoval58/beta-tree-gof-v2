# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "data_generators.R"))
source(file.path(script_dir, "methods.R"))

args <- commandArgs(TRUE)
B <- if (length(args) >= 1L) as.integer(args[[1L]]) else 100L
run_label <- if (length(args) >= 2L) args[[2L]] else paste0("B", B)
if (is.na(B) || B < 1L) stop("B must be a positive integer.")
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")

raw_dir <- file.path(project_dir, "results", "global_gof", "raw", run_label)
checkpoint_dir <- file.path(raw_dir, "checkpoints")
dir.create(checkpoint_dir, recursive = TRUE, showWarnings = FALSE)

grid <- simulation_grid()
sample_sizes <- c(250L, 500L, 1000L)
alpha_levels <- c(0.05, 0.10)
run_start <- Sys.time()

for (grid_index in seq_len(nrow(grid))) {
  specification <- grid[grid_index, ]
  family_rows <- which(grid$alternative == specification$alternative)
  effect_index <- match(grid_index, family_rows)

  for (n_index in seq_along(sample_sizes)) {
    n <- sample_sizes[[n_index]]
    checkpoint_name <- sprintf(
      "%02d_%s_%s_n%d.rds", grid_index, specification$alternative,
      gsub("[^A-Za-z0-9]", "_", specification$effect_label), n
    )
    checkpoint_path <- file.path(checkpoint_dir, checkpoint_name)
    if (file.exists(checkpoint_path)) {
      message("Skipping completed checkpoint: ", checkpoint_name)
      next
    }

    message(sprintf("Running %s %s, n=%d, B=%d",
                    specification$alternative, specification$effect_label, n, B))
    rows <- vector("list", B * length(alpha_levels) * length(method_registry))
    row_index <- 0L

    for (replicate_id in seq_len(B)) {
      seed <- deterministic_seed(
        specification$alternative, effect_index, n_index, replicate_id
      )
      set.seed(seed)
      X <- generate_dataset(specification$alternative, n, specification$effect)

      for (alpha in alpha_levels) {
        for (method_name in names(method_registry)) {
          row_index <- row_index + 1L
          result <- tryCatch(
            method_registry[[method_name]](X, alpha),
            error = function(e) list(
              reject = NA, score = NA_real_, number_of_nodes = NA_integer_,
              number_of_significant_regions = NA_integer_, runtime_seconds = NA_real_,
              error_message = conditionMessage(e)
            )
          )
          rows[[row_index]] <- data.frame(
            replicate = replicate_id, seed = seed, n = n, alpha = alpha,
            alternative = specification$alternative,
            effect = specification$effect,
            effect_label = specification$effect_label,
            method = method_name, reject = result$reject,
            runtime_seconds = result$runtime_seconds, score = result$score,
            number_of_nodes = result$number_of_nodes,
            number_of_significant_regions = result$number_of_significant_regions,
            error_message = if (is.null(result$error_message)) "" else result$error_message,
            stringsAsFactors = FALSE
          )
        }
      }
    }
    saveRDS(do.call(rbind, rows), checkpoint_path)
  }
}

checkpoint_files <- list.files(checkpoint_dir, pattern = "\\.rds$", full.names = TRUE)
raw_results <- do.call(rbind, lapply(checkpoint_files, readRDS))
raw_results <- raw_results[order(raw_results$alternative, raw_results$effect,
                                 raw_results$n, raw_results$replicate,
                                 raw_results$alpha, raw_results$method), ]
row.names(raw_results) <- NULL
saveRDS(raw_results, file.path(raw_dir, paste0("global_gof_raw_", run_label, ".rds")))
write.csv(raw_results, file.path(raw_dir, paste0("global_gof_raw_", run_label, ".csv")),
          row.names = FALSE)

metadata <- list(
  run_label = run_label, B = B, started = run_start, finished = Sys.time(),
  elapsed_seconds = as.numeric(difftime(Sys.time(), run_start, units = "secs")),
  configurations = nrow(grid) * length(sample_sizes),
  methods = names(method_registry), session_info = capture.output(sessionInfo())
)
saveRDS(metadata, file.path(raw_dir, paste0("run_metadata_", run_label, ".rds")))
writeLines(c(
  sprintf("run_label: %s", metadata$run_label),
  sprintf("B: %d", metadata$B),
  sprintf("started: %s", metadata$started),
  sprintf("finished: %s", metadata$finished),
  sprintf("elapsed_seconds: %.3f", metadata$elapsed_seconds),
  "", metadata$session_info
), file.path(raw_dir, paste0("session_info_", run_label, ".txt")))
message(sprintf("Completed %s in %.1f seconds; %d raw rows.",
                run_label, metadata$elapsed_seconds, nrow(raw_results)))
