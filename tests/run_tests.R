# SPDX-License-Identifier: AGPL-3.0-only
# Run from repository root: Rscript tests/run_tests.R
start_time <- proc.time()[["elapsed"]]
if (!file.exists("R/load_beta_tree.R") || !file.exists("beta_tree_functions.R")) {
  stop("Run this command from the repository root: Rscript tests/run_tests.R")
}

local_library <- normalizePath(".r-library", winslash = "/", mustWork = FALSE)
if (dir.exists(local_library)) .libPaths(c(local_library, .libPaths()))
cat("R:", R.version.string, "\n")
cat("Library paths:\n", paste0("  ", .libPaths(), collapse = "\n"), "\n", sep = "")
cat("testthat:", if (requireNamespace("testthat", quietly = TRUE)) "available" else "unavailable; using base R", "\n")

source("R/load_beta_tree.R")
.legacy_beta_tree <- new.env(parent = globalenv())
sys.source("beta_tree_functions.R", envir = .legacy_beta_tree)

.test_env <- new.env(parent = globalenv())
.test_env$.test_registry <- list()
sys.source("tests/test_helpers.R", envir = .test_env)
test_files <- sort(list.files("tests", pattern = "^test_[a-z].*[.]R$", full.names = TRUE))
for (test_file in test_files) sys.source(test_file, envir = .test_env)

passed <- character()
failed <- list()
skipped <- list()
for (name in names(.test_env$.test_registry)) {
  outcome <- tryCatch({
    .test_env$.test_registry[[name]]()
    list(status = "pass")
  }, beta_tree_test_skip = function(e) {
    list(status = "skip", message = conditionMessage(e))
  }, error = function(e) {
    list(status = "fail", message = conditionMessage(e))
  })
  if (outcome$status == "pass") {
    passed <- c(passed, name)
    cat("PASS  ", name, "\n", sep = "")
  } else if (outcome$status == "skip") {
    skipped[[name]] <- outcome$message
    cat("SKIP  ", name, " -- ", outcome$message, "\n", sep = "")
  } else {
    failed[[name]] <- outcome$message
    cat("FAIL  ", name, " -- ", outcome$message, "\n", sep = "")
  }
}

elapsed <- proc.time()[["elapsed"]] - start_time
cat("\nTEST SUMMARY\n")
cat("Passed:", length(passed), " Failed:", length(failed),
    " Skipped:", length(skipped), " Total:", length(.test_env$.test_registry), "\n")
cat("Elapsed seconds:", format(elapsed, digits = 5), "\n")
if (length(failed)) {
  cat("\nFailures:\n")
  for (name in names(failed)) cat("- ", name, ": ", failed[[name]], "\n", sep = "")
  quit(save = "no", status = 1L, runLast = FALSE)
}
quit(save = "no", status = 0L, runLast = FALSE)
