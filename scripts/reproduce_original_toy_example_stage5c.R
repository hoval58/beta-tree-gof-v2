#!/usr/bin/env Rscript
# SPDX-License-Identifier: AGPL-3.0-only
# Faithful, output-isolated reproduction of the two loops in toy_example.R.
# No original manuscript or simulation file is sourced or modified.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript scripts/reproduce_original_toy_example_stage5c.R OUTPUT_DIRECTORY")
out <- args[[1L]]
if (!grepl("^([A-Za-z]:|/)", out)) out <- file.path(getwd(), out)
out <- normalizePath(out, winslash = "/", mustWork = FALSE)
if (file.exists(out)) stop("Refusing to overwrite an existing output directory: ", out)
if (!dir.create(out, recursive = TRUE, showWarnings = FALSE)) stop("Could not create output directory: ", out)

# The script uses standard R library paths. An optional user library can be
# supplied without embedding a machine-specific location.
user_lib <- Sys.getenv("BETA_TREE_R_LIB", unset = "")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
suppressPackageStartupMessages(library(mvtnorm))
source("beta_tree_functions.R", local = .GlobalEnv)

run_condition <- function(condition, data_mean, null_mean, n_rep = 1000L) {
  rows <- vector("list", n_rep)
  for (i in seq_len(n_rep)) {
    # This is the original indexed-seed scheme and reset point.
    set.seed(i)
    x <- rmvnorm(n = 1500, mean = data_mean,
                 sigma = matrix(c(1, .5, .5, 1), 2, 2))
    tm <- system.time(score <- beta_tree_gof(
      x, null_norm,
      list(null_mean, matrix(c(1, .5, .5, 1), 2, 2))
    ))
    rows[[i]] <- data.frame(
      condition = condition, replicate = i, seed = i, n = 1500L,
      alpha = .10, score = as.numeric(score), reject = as.logical(score < 1),
      runtime_seconds = unname(tm[["elapsed"]]), stringsAsFactors = FALSE
    )
  }
  do.call(rbind, rows)
}

start <- proc.time()[["elapsed"]]
type1 <- run_condition("type_I", c(5, 5), c(5, 5))
power <- run_condition("power", c(5, 5), c(5, 5.15))
raw <- rbind(type1, power)
elapsed <- unname(proc.time()[["elapsed"]] - start)
utils::write.csv(raw, file.path(out, "replicate_results.csv"), row.names = FALSE)
summarize_one <- function(z) {
  b <- nrow(z); p <- mean(z$reject)
  data.frame(condition = z$condition[[1L]], B = b, rejection_count = sum(z$reject),
    rejection_probability = p, MCSE = sqrt(p * (1 - p) / b),
    mean_runtime_seconds = mean(z$runtime_seconds),
    median_runtime_seconds = median(z$runtime_seconds),
    total_replicate_runtime_seconds = sum(z$runtime_seconds), stringsAsFactors = FALSE)
}
summary <- do.call(rbind, lapply(split(raw, raw$condition), summarize_one))
summary$total_experiment_wall_seconds <- elapsed
utils::write.csv(summary, file.path(out, "summary.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
writeLines(c(
  paste("R version:", R.version.string),
  paste("Platform:", R.version$platform),
  paste("RNGkind:", paste(RNGkind(), collapse = ", ")),
  paste("mvtnorm version:", as.character(packageVersion("mvtnorm"))),
  paste("Elapsed wall seconds:", format(elapsed, digits = 8)),
  "Seeds: set.seed(replicate) separately at each condition/replicate, matching toy_example.R.",
  "Method implementation: current local beta_tree_functions.R; alpha default is 0.1."
), file.path(out, "runtime_and_settings.txt"))
print(summary)
cat("Wrote original Gaussian example reproduction to ", out, "\n", sep = "")
