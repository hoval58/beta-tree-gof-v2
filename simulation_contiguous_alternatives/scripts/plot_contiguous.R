# SPDX-License-Identifier: AGPL-3.0-only
# Publication figures using the established comparison colors and symbols.

command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
source(file.path(script_dir, "contiguous_utils.R"))

args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "final_B1000"
summary_path <- file.path(RESULTS_ROOT, "summaries", run_label, paste0("aggregated_", run_label, ".rds"))
figure_dir <- file.path(FIGURES_ROOT, run_label)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
if (!file.exists(summary_path)) stop("Missing aggregated results.")
results <- readRDS(summary_path)

methods <- CONTIGUOUS_METHODS
method_colors <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
method_pch <- c(16, 17, 15, 18)
method_lty <- c(1, 2, 3, 4)
n_colors <- c("#0072B2", "#D55E00", "#009E73")
n_pch <- c(16, 17, 15)
n_lty <- c(1, 2, 3)

error_bars <- function(x, y, se, color) {
  lo <- pmax(0, y - 1.96 * se)
  hi <- pmin(1, y + 1.96 * se)
  arrows(x, lo, x, hi, angle = 90, code = 3, length = 0.035,
         col = color, lwd = 1.0)
}

draw_by_n <- function() {
  layout(rbind(rep(1L, 3L), 2:4), heights = c(0.20, 1))
  par(oma = c(1.0, 1.2, 0.2, 0.2), mar = c(0, 0, 0, 0), family = "sans")
  plot.new()
  legend("center", legend = methods, col = method_colors, pch = method_pch,
         lty = method_lty, lwd = 1.7, horiz = TRUE, bty = "n", cex = 0.88)
  par(mar = c(3.5, 3.6, 2.3, 0.8), mgp = c(2.1, 0.6, 0), tcl = -0.25)
  for (j in seq_along(CONTIGUOUS_SAMPLE_SIZES)) {
    n <- CONTIGUOUS_SAMPLE_SIZES[[j]]
    plot(NA, xlim = range(CONTIGUOUS_C_GRID), ylim = c(0, 1), xaxs = "i", yaxs = "i",
         xlab = expression(c), ylab = if (j == 1L) "Empirical rejection probability" else "",
         main = paste0("n = ", n), axes = FALSE)
    abline(h = CONTIGUOUS_ALPHA, col = "grey60", lty = 3, lwd = 1)
    axis(1, at = CONTIGUOUS_C_GRID)
    axis(2, at = seq(0, 1, .2), labels = if (j == 1L) seq(0, 1, .2) else FALSE, las = 1)
    box()
    for (k in seq_along(methods)) {
      x <- results[results$n == n & results$method == methods[[k]], ]
      x <- x[order(x$c), ]
      error_bars(x$c, x$rejection_probability, x$mcse, method_colors[[k]])
      lines(x$c, x$rejection_probability, type = "o", col = method_colors[[k]],
            pch = method_pch[[k]], lty = method_lty[[k]], lwd = 1.7, cex = .75)
    }
  }
}

draw_by_method <- function() {
  layout(rbind(rep(1L, 2L), matrix(2:5, nrow = 2L, byrow = TRUE)), heights = c(.18, 1, 1))
  par(oma = c(.8, 1.2, .2, .2), mar = c(0, 0, 0, 0), family = "sans")
  plot.new()
  legend("center", legend = paste0("n = ", CONTIGUOUS_SAMPLE_SIZES), col = n_colors,
         pch = n_pch, lty = n_lty, lwd = 1.7, horiz = TRUE, bty = "n", cex = .9)
  par(mar = c(3.3, 3.6, 2.3, .8), mgp = c(2.1, .6, 0), tcl = -.25)
  for (k in seq_along(methods)) {
    plot(NA, xlim = range(CONTIGUOUS_C_GRID), ylim = c(0, 1), xaxs = "i", yaxs = "i",
         xlab = expression(c), ylab = if (k %in% c(1L, 3L)) "Empirical rejection probability" else "",
         main = methods[[k]], col.main = method_colors[[k]], axes = FALSE)
    abline(h = CONTIGUOUS_ALPHA, col = "grey60", lty = 3, lwd = 1)
    axis(1, at = CONTIGUOUS_C_GRID)
    axis(2, at = seq(0, 1, .2), labels = if (k %in% c(1L, 3L)) seq(0, 1, .2) else FALSE, las = 1)
    box()
    for (j in seq_along(CONTIGUOUS_SAMPLE_SIZES)) {
      n <- CONTIGUOUS_SAMPLE_SIZES[[j]]
      x <- results[results$n == n & results$method == methods[[k]], ]
      x <- x[order(x$c), ]
      error_bars(x$c, x$rejection_probability, x$mcse, n_colors[[j]])
      lines(x$c, x$rejection_probability, type = "o", col = n_colors[[j]],
            pch = n_pch[[j]], lty = n_lty[[j]], lwd = 1.7, cex = .75)
    }
  }
}

write_both <- function(stem, draw, width, height) {
  pdf_path <- file.path(figure_dir, paste0(stem, ".pdf"))
  png_path <- file.path(figure_dir, paste0(stem, ".png"))
  if (file.exists(pdf_path) || file.exists(png_path)) stop("Refusing to overwrite figures.")
  pdf(pdf_path, width = width, height = height, useDingbats = FALSE)
  draw(); dev.off()
  png(png_path, width = width * 300, height = height * 300, res = 300, type = "cairo")
  draw(); dev.off()
}
write_both("power_by_sample_size", draw_by_n, 10.5, 4.6)
write_both("power_by_method", draw_by_method, 8.0, 8.2)

writeLines(c(
  "Figure 1. Empirical rejection probability versus standardized contiguous departure c, with one panel per sample size. Error bars are +/- 1.96 Monte Carlo standard errors; the dotted horizontal line is alpha=0.05.",
  "Figure 2. Empirical rejection probability versus c, with one panel per method and curves for the three sample sizes. Error bars are +/- 1.96 Monte Carlo standard errors; the dotted horizontal line is alpha=0.05."
), file.path(figure_dir, "figure_captions.txt"))

