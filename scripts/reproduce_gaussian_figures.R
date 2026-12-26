# SPDX-License-Identifier: AGPL-3.0-only
# Recreate the two original Gaussian illustrative panels from the exact
# seed-5 block and plotting helpers in plotting_toy_example.R. Only function
# definitions are evaluated; the original script's top-level example is not
# sourced. Outputs are isolated from the historical figure files.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else
  file.path("reproduced_results", "applications", "gaussian_figures")
if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE,
                                               no.. = TRUE))) {
  stop("Refusing to overwrite non-empty output directory: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

user_lib <- Sys.getenv("BETA_TREE_R_LIB", unset = "")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
if (!requireNamespace("mvtnorm", quietly = TRUE)) stop("mvtnorm is required")
 suppressPackageStartupMessages(library(mvtnorm))
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("ggplot2 is required; see docs/DEPENDENCIES.md")
}
source("beta_tree_functions.R")

plot_exprs <- parse("plotting_toy_example.R")
plot_names <- c("beta_tree_gof_local_deviations_minimal", "PlotHist",
                "PlotHist_with_min_fail")
for (expr in plot_exprs) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% plot_names) {
    eval(expr, envir = .GlobalEnv)
  }
}

set.seed(5)
true_mean <- c(5, 5)
true_cov <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
X <- mvtnorm::rmvnorm(n = 1500, mean = true_mean, sigma = true_cov)
B <- BuildHist(X)
null_params <- list(c(5, 5.15), matrix(c(1, 0.5, 0.5, 1), 2, 2))
flagged <- beta_tree_gof_local_deviations_minimal(X, null_norm, null_params)

p_tree <- PlotHist(X, B)
p_flagged <- PlotHist_with_min_fail(X, B, flagged$deviations,
                                    outline_color = "red", outline_size = 1.0)
ggplot2::ggsave(file.path(out_dir, "figure1_beta_tree.png"), p_tree,
                width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(out_dir, "figure1_beta_tree.pdf"), p_tree,
                width = 7, height = 5, device = grDevices::cairo_pdf)
ggplot2::ggsave(file.path(out_dir, "figure2_flagged_regions.png"), p_flagged,
                width = 7, height = 5, dpi = 300)
ggplot2::ggsave(file.path(out_dir, "figure2_flagged_regions.pdf"), p_flagged,
                width = 7, height = 5, device = grDevices::cairo_pdf)
write.csv(as.data.frame(flagged$deviations),
          file.path(out_dir, "figure2_minimal_regions.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c("seed = 5; n = 1500; true N2((5,5), [[1,.5],[.5,1]])",
             "Figure 1: Beta-tree for this sample.",
             "Figure 2: original flagged-region diagnostic under null mean (5,5.15).",
             "Plotting helpers extracted as definitions only; no top-level original code ran."),
           file.path(out_dir, "settings.txt"))
