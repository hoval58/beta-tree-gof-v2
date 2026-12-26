# SPDX-License-Identifier: AGPL-3.0-only
# Create a representative, explicitly labeled equivalent illustration of
# manuscript Figure 4 using one overlapping-mixture dataset. This does not
# rerun either 1,000-replicate mixture study or Experiment A. No saved original
# Figure 4 dataset/seed/fit bundle was found, so this is not pixel/data-exact.
args <- commandArgs(trailingOnly = TRUE)
out_dir <- if (length(args)) args[[1L]] else
  file.path("reproduced_results", "applications", "mixture_figure_equivalent")
if (dir.exists(out_dir) && length(list.files(out_dir, all.files = TRUE,
                                               no.. = TRUE))) {
  stop("Refusing to overwrite non-empty output directory: ", out_dir)
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
user_lib <- Sys.getenv("BETA_TREE_R_LIB", unset = "")
if (nzchar(user_lib) && dir.exists(user_lib)) .libPaths(c(user_lib, .libPaths()))
if (!requireNamespace("mvtnorm", quietly = TRUE)) stop("mvtnorm is required")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required")
suppressPackageStartupMessages(library(mvtnorm))
source("beta_tree_functions.R")

plot_exprs <- parse("plotting_toy_example.R")
for (expr in plot_exprs) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in%
        c("beta_tree_gof_local_deviations_minimal", "PlotHist",
          "PlotHist_with_min_fail")) eval(expr, envir = .GlobalEnv)
}

seed <- 1L
set.seed(seed)
n <- 10000L
weights <- c(0.4, 0.35, 0.25)
means <- rbind(c(0, 0), c(2.2, 1.8), c(3.2, -0.8))
covmats <- list(matrix(c(1.4, 0.8, 0.8, 1.2), 2, 2),
                matrix(c(1.2, -0.7, -0.7, 1.3), 2, 2),
                matrix(c(0.9, 0.4, 0.4, 1.1), 2, 2))
components <- sample(1:3, size = n, replace = TRUE, prob = weights)
X <- t(sapply(components, function(k) mvtnorm::rmvnorm(
  1, mean = means[k, ], sigma = covmats[[k]]
)))

mixture_probability <- function(lower, upper, fit) {
  sum(vapply(seq_along(fit$weights), function(k) {
    fit$weights[k] * as.numeric(mvtnorm::pmvnorm(
      lower = lower, upper = upper, mean = fit$means[k, ],
      sigma = fit$covariances[[k]]
    ))
  }, numeric(1)))
}
fits <- lapply(2:3, function(k) {
  km <- suppressWarnings(stats::kmeans(X, centers = k, nstart = 25,
                                       iter.max = 10,
                                       algorithm = "Hartigan-Wong"))
  list(k = k, weights = km$size / sum(km$size), means = km$centers,
       covariances = lapply(seq_len(k), function(j) stats::cov(
         X[km$cluster == j, , drop = FALSE]
       )))
})
B <- BuildHist(X)
passed <- logical(2L)
plots <- vector("list", 2L)
for (j in seq_along(fits)) {
  fit <- fits[[j]]
  out <- beta_tree_gof_local_deviations_minimal(
    X, function(lower, upper, params) mixture_probability(lower, upper, params),
    fit
  )
  passed[j] <- out$passed
  plots[[j]] <- PlotHist_with_min_fail(
    X, B, out$deviations, outline_color = "red", outline_size = 1
  ) + ggplot2::ggtitle(paste0("k = ", fit$k, " (all nodes compatible: ",
                              passed[j], ")"))
}
for (j in seq_along(plots)) {
  k <- fits[[j]]$k
  ggplot2::ggsave(file.path(out_dir, paste0("figure4_equivalent_k", k, ".png")),
                  plots[[j]], width = 6, height = 5, dpi = 300)
  ggplot2::ggsave(file.path(out_dir, paste0("figure4_equivalent_k", k, ".pdf")),
                  plots[[j]], width = 6, height = 5,
                  device = grDevices::cairo_pdf)
}
write.csv(data.frame(candidate = vapply(fits, `[[`, integer(1), "k"),
                     all_nodes_compatible = passed),
          file.path(out_dir, "compatibility.csv"),
          row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
writeLines(c("Equivalent illustration only; original Figure 4 inputs/seed were not found.",
             "One overlap-setting dataset, n=10000, seed=1 (newly designated for this reproduction).",
             "Mixture parameters and kmeans settings are from mixture_example.R.",
             "k=2 and k=3 fitted once each; this is not the 1000-replicate study or Experiment A."),
           file.path(out_dir, "settings.txt"))
