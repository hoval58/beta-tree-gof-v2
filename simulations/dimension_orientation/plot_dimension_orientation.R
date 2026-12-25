# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
study_label <- if (length(args)) args[[1L]] else "pilot_B100"
summary_dir <- file.path(project_dir, "results", "dimension_orientation", "summaries", study_label)
figure_dir <- file.path(project_dir, "figures", "dimension_orientation", study_label)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
summary <- readRDS(file.path(summary_dir, "power_runtime_summary.rds"))

open_devices <- function(stem, width = 8.5, height = 7) {
  grDevices::pdf(file.path(figure_dir, paste0(stem, ".pdf")), width = width, height = height,
                 family = "Helvetica", useDingbats = FALSE)
  grDevices::dev.control(displaylist = "enable")
}
copy_png <- function(stem, width = 2550, height = 2100) {
  displayed_plot <- grDevices::recordPlot()
  grDevices::dev.off()
  grDevices::png(file.path(figure_dir, paste0(stem, ".png")),
                 width = width, height = height, res = 300)
  grDevices::replayPlot(displayed_plot)
  grDevices::dev.off()
}
panel_axes <- function(main, xlab = "Dimension, d") {
  graphics::plot(NA, xlim = c(1, 4), ylim = c(0, 1), xaxt = "n",
                 xlab = xlab, ylab = "Empirical rejection probability", main = main,
                 bty = "l", las = 1)
  graphics::axis(1, at = 1:4, labels = c(2, 5, 10, 20))
  graphics::abline(h = 0.05, col = "grey65", lty = 3)
  graphics::grid(nx = NA, ny = 5, col = "grey90", lty = 1)
}
draw_series <- function(dat, label_col, labels, colors, pch, lty) {
  for (i in seq_along(labels)) {
    z <- dat[dat[[label_col]] == labels[[i]], ]
    z <- z[match(c(2, 5, 10, 20), z$d), ]
    graphics::lines(1:4, z$rejection_rate, type = "o", col = colors[[i]],
                    pch = pch[[i]], lty = lty[[i]], lwd = 2, cex = 0.8)
  }
}

orientation <- summary[summary$experiment == "orientation", ]
if (nrow(orientation)) {
  open_devices("figure_A_dimension_orientation")
  graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.4, 2.7, 1), oma = c(0, 0, 1.2, 0))
  for (delta in sort(unique(orientation$delta))) {
    z <- orientation[orientation$delta == delta, ]
    panel_axes(sprintf("Shift norm = %.2f", delta))
    draw_series(z, "orientation", c("axis", "diagonal"), c("#0072B2", "#D55E00"),
                c(16, 17), c(1, 2))
    if (delta == min(orientation$delta)) {
      graphics::legend("topleft", c("Axis-aligned", "Diagonal"),
                       col = c("#0072B2", "#D55E00"), pch = c(16, 17), lty = c(1, 2),
                       lwd = 2, bty = "n", cex = 0.88)
    }
  }
  graphics::mtext("Equal Euclidean mean-shift norms", outer = TRUE, cex = 1.05)
  copy_png("figure_A_dimension_orientation")
}

ordering <- summary[summary$experiment == "ordering", ]
if (nrow(ordering)) {
  open_devices("figure_B_coordinate_order")
  graphics::par(mfrow = c(2, 2), mar = c(4.2, 4.4, 2.7, 1), oma = c(0, 0, 1.2, 0))
  for (delta in sort(unique(ordering$delta))) {
    z <- ordering[ordering$delta == delta, ]
    panel_axes(sprintf("Shift norm = %.2f", delta))
    draw_series(z, "signal_position", c("first", "middle", "last"),
                c("#0072B2", "#009E73", "#D55E00"), c(16, 15, 17), c(1, 3, 2))
    if (delta == min(ordering$delta)) {
      graphics::legend("topleft", c("First", "Middle", "Last"),
                       col = c("#0072B2", "#009E73", "#D55E00"),
                       pch = c(16, 15, 17), lty = c(1, 3, 2), lwd = 2, bty = "n", cex = 0.88)
    }
  }
  graphics::mtext("Position of the one-coordinate signal", outer = TRUE, cex = 1.05)
  copy_png("figure_B_coordinate_order")
}

permutation <- summary[summary$experiment == "permutation", ]
if (nrow(permutation)) {
  open_devices("figure_C_explicit_permutation", width = 8.5, height = 4.5)
  deltas <- sort(unique(permutation$delta))
  graphics::par(mfrow = c(1, length(deltas)), mar = c(4.3, 4.4, 2.8, 1))
  for (delta in deltas) {
    z <- permutation[permutation$delta == delta, ]
    z <- z[order(z$signal_coordinate), ]
    graphics::plot(z$signal_coordinate, z$rejection_rate, type = "o", ylim = c(0, 1),
                   xlim = c(1, 10), xaxt = "n", pch = 16, lwd = 2, col = "#7A3E9D",
                   xlab = "Position of informative variable",
                   ylab = "Empirical rejection probability", bty = "l", las = 1,
                   main = sprintf("d = 10, shift norm = %.2f", delta))
    graphics::axis(1, at = 1:10)
    graphics::abline(h = 0.05, col = "grey65", lty = 3)
    graphics::grid(nx = NA, ny = 5, col = "grey90")
  }
  copy_png("figure_C_explicit_permutation", width = 2550, height = 1350)
}

runtime <- summary[
  summary$experiment == "null" |
    (summary$experiment == "orientation" & summary$orientation == "axis" & summary$delta == 0.20), ]
if (nrow(runtime)) {
  runtime$series <- ifelse(runtime$experiment == "null", "Null", "Axis shift, norm=0.20")
  open_devices("figure_D_runtime", width = 7, height = 5)
  graphics::par(mar = c(4.4, 4.7, 1.2, 1))
  ymax <- max(1000 * runtime$median_runtime, na.rm = TRUE) * 1.15
  graphics::plot(NA, xlim = c(1, 4), ylim = c(0, ymax), xaxt = "n",
                 xlab = "Dimension, d", ylab = "Median runtime (milliseconds)",
                 bty = "l", las = 1)
  graphics::axis(1, at = 1:4, labels = c(2, 5, 10, 20))
  graphics::grid(nx = NA, ny = 5, col = "grey90")
  draw_series(transform(runtime, rejection_rate = 1000 * median_runtime), "series",
              c("Null", "Axis shift, norm=0.20"), c("#333333", "#0072B2"),
              c(16, 17), c(1, 2))
  graphics::legend("topleft", c("Null", "Axis shift, norm = 0.20"),
                   col = c("#333333", "#0072B2"), pch = c(16, 17), lty = c(1, 2),
                   lwd = 2, bty = "n")
  copy_png("figure_D_runtime", width = 2100, height = 1500)
}

captions <- c(
  "Figure A. Empirical Beta-tree rejection probabilities for axis-aligned and diagonal Gaussian mean shifts with identical Euclidean norm. The null is fully specified N_d(0,I_d), n=1000, and alpha=0.05.",
  "Figure B. Empirical Beta-tree rejection probabilities when an equal one-coordinate mean shift occurs first, in the middle, or last in the deterministic coordinate cycle.",
  "Figure C. Paired d=10 coordinate-permutation sensitivity. Each underlying dataset is re-evaluated after placing its informative variable at every position 1,...,10.",
  "Figure D. Median end-to-end Beta-tree runtime, including tree construction, exact null rectangle probabilities, confidence intervals, and the global decision."
)
writeLines(captions, file.path(figure_dir, "figure_captions.txt"))
message("Figures written to: ", normalizePath(figure_dir))
