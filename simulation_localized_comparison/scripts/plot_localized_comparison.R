# SPDX-License-Identifier: AGPL-3.0-only
# Publication figure using the established four-method visual conventions.

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", file_arg[[1L]])))
source(file.path(script_dir, "localized_comparison_utils.R"))
args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
summary_path <- file.path(RESULTS_ROOT, "summaries", run_label, "aggregated_power.rds")
figure_dir <- file.path(FIGURES_ROOT, run_label)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(summary_path)) stop("Missing aggregated results.")
results <- readRDS(summary_path)
methods <- LOCALIZED_COMPARISON_METHODS
method_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
method_pch <- c(16, 17, 15, 18)
method_lty <- c(1, 2, 3, 4)

draw_figure <- function() {
  old <- par(mar = c(4.4, 4.5, 1.0, 0.8), family = "sans", mgp = c(2.5, .7, 0), tcl = -.25)
  on.exit(par(old), add = TRUE)
  plot(NA, xlim = range(LOCALIZED_COMPARISON_EPSILONS), ylim = c(0, 1),
       xaxs = "i", yaxs = "i", xlab = expression(epsilon),
       ylab = "Empirical rejection probability", axes = FALSE)
  abline(h = LOCALIZED_COMPARISON_ALPHA, col = "grey55", lty = 2, lwd = 1)
  axis(1, at = LOCALIZED_COMPARISON_EPSILONS,
       labels = sprintf("%.2f", LOCALIZED_COMPARISON_EPSILONS))
  axis(2, at = seq(0, 1, .2), las = 1)
  box()
  for (i in seq_along(methods)) {
    x <- results[results$method == methods[[i]], ]
    x <- x[order(x$epsilon), ]
    lo <- pmax(0, x$rejection_probability - 1.96 * x$mcse)
    hi <- pmin(1, x$rejection_probability + 1.96 * x$mcse)
    arrows(x$epsilon, lo, x$epsilon, hi, angle = 90, code = 3, length = .035,
           col = method_colors[[i]], lwd = 1)
    lines(x$epsilon, x$rejection_probability, type = "o", col = method_colors[[i]],
          pch = method_pch[[i]], lty = method_lty[[i]], lwd = 1.7, cex = .8)
  }
  legend("topleft", methods, col = method_colors, pch = method_pch,
         lty = method_lty, lwd = 1.7, bty = "n", cex = .88)
}

pdf_path <- file.path(figure_dir, "localized_global_power.pdf")
png_path <- file.path(figure_dir, "localized_global_power.png")
if (file.exists(pdf_path) || file.exists(png_path)) stop("Refusing to overwrite figures.")
pdf(pdf_path, width = 7.2, height = 5.2, useDingbats = FALSE)
draw_figure(); dev.off()
png(png_path, width = 2160, height = 1560, res = 300, type = "cairo")
draw_figure(); dev.off()
writeLines(
  "Empirical global rejection probability under spatially localized alternatives. Competing methods are applied after the known coordinate-wise qnorm transformation. Error bars are +/- 1.96 Monte Carlo standard errors, truncated to [0,1]; the dashed line marks alpha=0.05.",
  file.path(figure_dir, "figure_caption.txt")
)
