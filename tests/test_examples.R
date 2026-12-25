# SPDX-License-Identifier: AGPL-3.0-only
register_test("examples: all five standalone examples source and run without experiment scripts", function() {
  if (!requireNamespace("mvtnorm", quietly = TRUE)) skip_test("mvtnorm is unavailable")
  files <- c("examples/01_exact_gaussian.R", "examples/02_exact_uniform_square.R",
             "examples/03_monte_carlo_null.R", "examples/04_minimal_rectangles.R",
             "examples/05_mixture_selection.R")
  for (file in files) {
    if (grepl("04_minimal_rectangles", file)) {
      grDevices::pdf(NULL)
      tryCatch(sys.source(file, envir = .GlobalEnv), finally = grDevices::dev.off())
    } else {
      sys.source(file, envir = .GlobalEnv)
    }
  }
  expect_true(file.exists("examples/05_mixture_selection.R"))
})

