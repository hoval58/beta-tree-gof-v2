# SPDX-License-Identifier: AGPL-3.0-only
# Reproduce the original LOSS/ALAE copula application without sourcing
# real_data_example.R (which also sources a plotting script with top-level
# toy computations). Results are written to a new output directory.

args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else
  file.path("reproduced_results", "applications", "insurance_application")
if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE,
                                               no.. = TRUE))) {
  stop("Refusing to overwrite non-empty output directory: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

user_lib <- Sys.getenv("BETA_TREE_R_LIB", unset = "")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
if (!requireNamespace("copula", quietly = TRUE)) {
  stop("Package 'copula' is required; see docs/DEPENDENCIES.md")
}

source("beta_tree_functions.R")

# Evaluate only the pure helper definitions from the original application.
# This avoids its plotting side effects and the top-level source() calls.
app_exprs <- parse("real_data_example.R")
helper_names <- c("pseudo_obs", "sanitize_copula_bounds", "copula_box_prob",
                  "gumbel_cdf", "null_gumbel_box", "clayton_cdf",
                  "null_clayton_box", "frank_cdf", "null_frank_box",
                  "beta_tree_gof_local_deviations_minimal_copula")
for (expr in app_exprs) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% helper_names) {
    eval(expr, envir = .GlobalEnv)
  }
}
if (!all(vapply(helper_names, exists, logical(1), inherits = TRUE))) {
  stop("Failed to extract all pure helper definitions from real_data_example.R")
}
plot_exprs <- parse("plotting_toy_example.R")
for (expr in plot_exprs) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in%
        c("PlotHist", "PlotHist_with_min_fail")) {
    eval(expr, envir = .GlobalEnv)
  }
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("Package 'ggplot2' is required to regenerate the application figure")
}

data("loss", package = "copula")
loss_unc <- subset(loss, censored == 0, select = c(loss, alae))
U <- pseudo_obs(loss_unc)
params <- list(
  Clayton = list(theta = 0.939),
  Frank = list(theta = 3.143),
  `Gumbel-Hougaard` = list(theta = 1 / (1 - 0.319))
)
nulls <- list(Clayton = null_clayton_box,
              Frank = null_frank_box,
              `Gumbel-Hougaard` = null_gumbel_box)

elapsed <- system.time({
  scores <- vapply(names(nulls), function(nm) {
    beta_tree_gof(U, nulls[[nm]], params[[nm]], alpha = 0.10)
  }, numeric(1))
})
res <- data.frame(
  copula = names(scores), theta = vapply(params, `[[`, numeric(1), "theta"),
  alpha = 0.10, n = nrow(U), gof_score = unname(scores),
  rejected = unname(scores < 1), stringsAsFactors = FALSE
)
write.csv(res, file.path(out_dir, "application_scores.csv"), row.names = FALSE)
write.csv(data.frame(n_original = nrow(loss), n_uncensored = nrow(U),
                     elapsed_seconds = unname(elapsed[["elapsed"]])),
          file.path(out_dir, "application_metadata.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()),
           file.path(out_dir, "sessionInfo.txt"))
writeLines(c(
  "Source: copula::loss, then censored == 0; loss and alae columns.",
  "Pseudo-observations: average ranks divided by n + 1.",
  "The original application records no RNG seed. The calculation uses",
  "deterministic copula CDF inclusion-exclusion and no random integration.",
  "theta values and alpha are those in real_data_example.R."
), file.path(out_dir, "settings.txt"))
print(res)
cat("elapsed seconds:", unname(elapsed[["elapsed"]]), "\n")

# Regenerate the original Clayton localization panel from the same data and
# minimal-rectangle helper. PlotHist sees all 1,466 observations, so no random
# subsampling is performed.
B <- BuildHist(U)
clayton_local <- beta_tree_gof_local_deviations_minimal_copula(
  U, null_clayton_box, params$Clayton, verbose = FALSE)
p <- PlotHist_with_min_fail(U, B, clayton_local$minimal_failing_matrix,
                            outline_color = "red", outline_size = 1.0)
ggplot2::ggsave(file.path(out_dir, "figure5_clayton.png"), p,
                width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(out_dir, "figure5_clayton.pdf"), p,
                width = 7, height = 5, device = grDevices::cairo_pdf)
write.csv(as.data.frame(clayton_local$minimal_failing_matrix),
          file.path(out_dir, "clayton_minimal_significant_rectangles.csv"),
          row.names = FALSE)
