# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
summary_path <- file.path(project_dir, "results", "global_gof", "summaries",
                          run_label, "power_summary.csv")
summary_results <- read.csv(summary_path, stringsAsFactors = FALSE)
figure_dir <- file.path(project_dir, "figures", "global_gof")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

families <- c("location", "correlation", "heavy_tail", "multimodality")
family_titles <- c("Location shift", "Correlation change", "Heavy tails", "Multimodality")
sample_sizes <- c(250L, 500L, 1000L)
method_names <- unique(summary_results$method)
method_colors <- setNames(c("#0072B2", "#D55E00", "#009E73", "#CC79A7")[seq_along(method_names)],
                          method_names)
method_pch <- setNames(c(16, 17, 15, 18)[seq_along(method_names)], method_names)

plot_data_for_family <- function(family, n, alpha) {
  alt <- summary_results[summary_results$alternative == family &
                           summary_results$n == n & summary_results$alpha == alpha, ]
  null <- summary_results[summary_results$alternative == "null" &
                            summary_results$n == n & summary_results$alpha == alpha, ]
  if (family == "heavy_tail") {
    null$effect <- Inf; null$effect_label <- "Gaussian"
    out <- rbind(null, alt)
    order_index <- match(out$effect_label, c("Gaussian", "t30", "t10", "t5", "t3"))
    out$x <- order_index
  } else {
    null$effect <- 0; null$effect_label <- "0"
    out <- rbind(null, alt)
    out$x <- out$effect
  }
  out[order(out$x), ]
}

draw_figure <- function(alpha, filename, width = 11, height = 12) {
  pdf(file.path(figure_dir, paste0(filename, ".pdf")), width = width, height = height,
      family = "sans", pointsize = 9)
  old <- par(mfrow = c(4, 3), mar = c(3.4, 3.5, 2.2, 0.8), oma = c(1.5, 1.8, 1.5, 0.5),
             mgp = c(2.0, 0.65, 0), tcl = -0.25)
  on.exit({par(old); dev.off()}, add = TRUE)

  for (family_index in seq_along(families)) {
    family <- families[[family_index]]
    for (column_index in seq_along(sample_sizes)) {
      n <- sample_sizes[[column_index]]
      panel <- plot_data_for_family(family, n, alpha)
      x_values <- sort(unique(panel$x))
      x_labels <- panel$effect_label[match(x_values, panel$x)]
      plot(range(x_values), c(0, 1), type = "n", ylim = c(0, 1), xaxt = "n",
           xlab = "", ylab = "", axes = FALSE)
      axis(1, at = x_values, labels = x_labels, cex.axis = 0.78)
      axis(2, at = seq(0, 1, 0.2), labels = if (column_index == 1L) seq(0, 1, 0.2) else FALSE,
           las = 1, cex.axis = 0.8)
      box(col = "#555555")
      abline(h = alpha, col = "#999999", lty = 3, lwd = 0.8)
      for (method in method_names) {
        z <- panel[panel$method == method, ]
        lines(z$x, z$rejection_rate, type = "o", lwd = 1.6,
              col = method_colors[[method]], pch = method_pch[[method]], cex = 0.65)
      }
      if (family_index == 1L) title(main = paste0("n = ", n), font.main = 2)
      if (column_index == 1L) mtext(family_titles[[family_index]], side = 2, line = 2.5,
                                    font = 2, cex = 0.9)
      if (family_index == 4L) {
        label <- switch(family, location = expression(delta), correlation = expression(rho),
                        heavy_tail = "Distribution", multimodality = expression(a))
        mtext(label, side = 1, line = 2.1, cex = 0.85)
      }
      if (family_index == 1L && column_index == 3L) {
        legend("topleft", legend = method_names, col = method_colors, pch = method_pch,
               lty = 1, lwd = 1.6, bty = "n", cex = 0.78)
      }
    }
  }
  mtext("Empirical rejection probability", side = 2, outer = TRUE, line = 0.4)
  mtext(sprintf("Nominal level alpha = %.2f", alpha), side = 3, outer = TRUE, line = 0.2,
        font = 2)
}

draw_figure(0.05, "power_alpha_005")
draw_figure(0.10, "power_alpha_010")

# Create high-resolution PNG versions from the same plotting code.
for (alpha in c(0.05, 0.10)) {
  filename <- if (alpha == 0.05) "power_alpha_005.png" else "power_alpha_010.png"
  png(file.path(figure_dir, filename), width = 3300, height = 3600, res = 300,
      type = "cairo")
  old <- par(mfrow = c(4, 3), mar = c(3.4, 3.5, 2.2, 0.8), oma = c(1.5, 1.8, 1.5, 0.5),
             mgp = c(2.0, 0.65, 0), tcl = -0.25)
  for (family_index in seq_along(families)) for (column_index in seq_along(sample_sizes)) {
    family <- families[[family_index]]; n <- sample_sizes[[column_index]]
    panel <- plot_data_for_family(family, n, alpha)
    xv <- sort(unique(panel$x)); xl <- panel$effect_label[match(xv, panel$x)]
    plot(range(xv), c(0, 1), type = "n", ylim = c(0, 1), xaxt = "n", xlab = "", ylab = "", axes = FALSE)
    axis(1, at = xv, labels = xl, cex.axis = 0.78)
    axis(2, at = seq(0, 1, 0.2), labels = if (column_index == 1L) seq(0, 1, 0.2) else FALSE,
         las = 1, cex.axis = 0.8); box(col = "#555555")
    abline(h = alpha, col = "#999999", lty = 3, lwd = 0.8)
    for (method in method_names) { z <- panel[panel$method == method, ]; lines(z$x, z$rejection_rate,
      type = "o", lwd = 1.6, col = method_colors[[method]], pch = method_pch[[method]], cex = 0.65) }
    if (family_index == 1L) title(main = paste0("n = ", n), font.main = 2)
    if (column_index == 1L) mtext(family_titles[[family_index]], side = 2, line = 2.5, font = 2, cex = 0.9)
    if (family_index == 4L) mtext(switch(family, location = expression(delta), correlation = expression(rho),
      heavy_tail = "Distribution", multimodality = expression(a)), side = 1, line = 2.1, cex = 0.85)
    if (family_index == 1L && column_index == 3L) legend("topleft", legend = method_names,
      col = method_colors, pch = method_pch, lty = 1, lwd = 1.6, bty = "n", cex = 0.78)
  }
  mtext("Empirical rejection probability", side = 2, outer = TRUE, line = 0.4)
  mtext(sprintf("Nominal level alpha = %.2f", alpha), side = 3, outer = TRUE, line = 0.2, font = 2)
  par(old); dev.off()
}
