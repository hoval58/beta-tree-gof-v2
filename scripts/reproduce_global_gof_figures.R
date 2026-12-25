# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(script_dir)

args <- commandArgs(TRUE)
output_arg <- if (length(args) >= 1L) args[[1L]] else stop("Supply a new output directory.")
run_label <- if (length(args) >= 2L) args[[2L]] else "final_B1000"
if (!grepl("^[A-Za-z0-9_-]+$", run_label)) stop("Invalid run label.")
summary_dir <- file.path(project_dir, "results", "gof_comparison", "summaries", run_label)
summary_path <- file.path(summary_dir, paste0("aggregated_", run_label, ".rds"))
if (!file.exists(summary_path)) stop("Missing aggregated results: ", summary_path)
results <- readRDS(summary_path)
metadata <- readRDS(file.path(
  project_dir, "results", "gof_comparison", "raw", run_label,
  paste0("run_metadata_", run_label, ".rds")
))
figure_dir <- if (grepl("^([A-Za-z]:|/)", output_arg)) output_arg else file.path(project_dir, output_arg)
figure_dir <- normalizePath(figure_dir, winslash = "/", mustWork = FALSE)
if (file.exists(figure_dir)) stop("Refusing to overwrite an existing output path: ", figure_dir)
if (!dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)) stop("Could not create output directory: ", figure_dir)

methods <- c("Beta-tree", "Projection-CvM", "KSD", "Energy")
method_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
method_pch <- c(16, 17, 15, 18)
method_lty <- c(1, 2, 3, 4)
families <- c("location", "correlation", "heavy_tail", "multimodality")
family_titles <- c(
  location = "Location shift", correlation = "Correlation misspecification",
  heavy_tail = "Heavy tails", multimodality = "Multimodality"
)
x_labels <- c(location = expression(delta), correlation = expression(rho),
              heavy_tail = "Distribution", multimodality = expression(a))

panel_data <- function(family, n, alpha) {
  null <- results[
    results$alternative == "null" & results$n == n & results$alpha == alpha,
  ]
  alternative <- results[
    results$alternative == family & results$n == n & results$alpha == alpha,
  ]
  null$alternative <- family
  null$effect <- 0
  null$effect_label <- "Gaussian"
  combined <- rbind(null, alternative)
  if (family == "heavy_tail") {
    combined$x <- match(combined$effect_label, c("Gaussian", "t30", "t10", "t5", "t3")) - 1L
  } else {
    combined$x <- combined$effect
  }
  combined
}

draw_power_figure <- function(alpha) {
  layout(rbind(rep(1L, 3L), matrix(2:13, nrow = 4L, byrow = TRUE)),
         heights = c(0.22, rep(1, 4)))
  par(oma = c(1.5, 2.0, 0.5, 0.5), mar = c(0, 0, 0, 0),
      mgp = c(1.9, 0.55, 0), tcl = -0.25, family = "sans")
  plot.new()
  legend(
    "center", legend = methods, col = method_colors, pch = method_pch,
    lty = method_lty, lwd = 1.7, pt.cex = 0.9, horiz = TRUE, bty = "n", cex = 0.9
  )
  par(mar = c(3.2, 3.2, 2.1, 0.8))

  for (family_index in seq_along(families)) {
    family <- families[[family_index]]
    for (n_index in seq_along(c(250L, 500L, 1000L))) {
      n <- c(250L, 500L, 1000L)[[n_index]]
      panel <- panel_data(family, n, alpha)
      x_values <- sort(unique(panel$x))
      if (family == "heavy_tail") {
        x_limits <- c(-0.15, 4.15)
      } else {
        x_limits <- range(x_values)
      }
      plot(
        NA, xlim = x_limits, ylim = c(0, 1), axes = FALSE,
        xlab = "", ylab = "", xaxs = "i", yaxs = "i"
      )
      abline(h = alpha, col = "grey65", lty = 3, lwd = 0.9)
      axis(2, at = seq(0, 1, 0.2), labels = if (n_index == 1L) seq(0, 1, 0.2) else FALSE,
           las = 1, cex.axis = 0.75)
      if (family == "heavy_tail") {
        axis(1, at = 0:4, labels = c("Gaussian", "t30", "t10", "t5", "t3"),
             cex.axis = 0.7)
      } else {
        axis(1, at = x_values, labels = format(x_values, trim = TRUE), cex.axis = 0.72)
      }
      box()
      for (method_index in seq_along(methods)) {
        method_panel <- panel[panel$method == methods[[method_index]], ]
        method_panel <- method_panel[order(method_panel$x), ]
        lines(
          method_panel$x, method_panel$rejection_rate,
          col = method_colors[[method_index]], pch = method_pch[[method_index]],
          lty = method_lty[[method_index]], lwd = 1.7, type = "o", cex = 0.72
        )
      }
      if (family_index == 1L) title(main = paste0("n = ", n), cex.main = 0.9)
      if (n_index == 1L) {
        mtext(family_titles[[family]], side = 2, line = 2.25, cex = 0.82)
      }
      mtext(x_labels[[family]], side = 1, line = 1.9, cex = 0.78)
    }
  }
  mtext("Empirical rejection probability", side = 2, outer = TRUE, line = 0.25, cex = 0.95)
}

write_figure <- function(alpha, suffix) {
  pdf_path <- file.path(figure_dir, paste0("power_comparison_alpha_", suffix, ".pdf"))
  grDevices::pdf(pdf_path, width = 10.5, height = 11.5, useDingbats = FALSE)
  draw_power_figure(alpha)
  grDevices::dev.off()
  png_path <- file.path(figure_dir, paste0("power_comparison_alpha_", suffix, ".png"))
  grDevices::png(png_path, width = 3150, height = 3450, res = 300, type = "cairo")
  draw_power_figure(alpha)
  grDevices::dev.off()
}

write_figure(0.05, "05")
write_figure(0.10, "10")

writeLines(c(
  sprintf("Figure 1 (main, alpha = 0.05). Empirical rejection probabilities for the fully specified null N2(0,I2) under location shifts, correlation misspecification, standardized heavy-tailed alternatives, and moment-matched symmetric Gaussian mixtures. Curves compare Beta-tree, projection-averaged Cramer-von Mises, Kernel Stein Discrepancy, and energy-distance tests on the same simulated datasets. The horizontal dotted line marks the nominal level; each point is based on %s outer replicates.", format(metadata$B, big.mark = ",")),
  "",
  "Figure S1 (alpha = 0.10). Empirical rejection probabilities for the same fully specified Gaussian-null comparison at nominal level 0.10. Methods, alternatives, sample sizes, paired datasets, and plotting conventions are identical to Figure 1."
), file.path(figure_dir, "figure_captions.txt"))
message("Wrote comparison figures to ", figure_dir)
