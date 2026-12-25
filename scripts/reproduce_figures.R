# SPDX-License-Identifier: AGPL-3.0-only
# Regenerate selected power figures from existing saved summaries only.
args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args)) args[[1L]] else
  file.path("reproduced_results", "stage4", "recalculated_run8")
if (!dir.exists(input_dir)) stop("Missing validated Stage 4 input directory: ", input_dir)
run_tag <- format(Sys.time(), "%Y%m%d_%H%M%S")
out_dir <- file.path("reproduced_results", "stage4", paste0("figures_", run_tag))
if (dir.exists(out_dir)) stop("Refusing to overwrite existing figure outputs: ", out_dir)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

methods <- c("Beta-tree", "Projection-CvM", "KSD", "Energy")
cols <- c("#1B6CA8", "#D95F02", "#2E8B57", "#7A5195")
draw_localized <- function() {
  x <- read.csv(file.path("simulation_localized_comparison", "results", "summaries",
                          "final_B1000", "aggregated_power.csv"), stringsAsFactors = FALSE)
  x <- x[x$n == 500L & x$alpha == 0.05, ]
  if (!setequal(unique(x$method), methods) || length(unique(x$epsilon)) != 7L)
    stop("Saved Experiment B summary does not contain its full method/epsilon grid.")
  plot(NA, xlim = range(x$epsilon), ylim = c(0, 1), xlab = expression(epsilon),
       ylab = "Empirical rejection probability", main = "Localized alternatives: global GOF power",
       las = 1, bty = "l", cex.lab = 1.05, cex.main = 1.1)
  for (j in seq_along(methods)) {
    z <- x[x$method == methods[j], ]; z <- z[order(z$epsilon), ]
    lines(z$epsilon, z$rejection_probability, type = "o", col = cols[j],
          lwd = 2, pch = c(16, 17, 15, 18)[j], cex = 1)
  }
  legend("topleft", methods, col = cols, lwd = 2, pch = c(16, 17, 15, 18),
         bty = "n", cex = 0.88)
}
pdf(file.path(out_dir, "experiment_B_localized_power.pdf"), width = 7.2, height = 5.2,
    family = "Helvetica", useDingbats = FALSE)
draw_localized(); dev.off()
png(file.path(out_dir, "experiment_B_localized_power.png"), width = 1800, height = 1300,
    res = 250, type = "cairo-png")
draw_localized(); dev.off()

cont <- read.csv(file.path(input_dir, "contiguous_summary.csv"), stringsAsFactors = FALSE)
draw_contiguous <- function() {
  oldpar <- par(mfrow = c(1, 3), mar = c(4, 4, 2.4, 1), oma = c(0, 0, 1, 0))
  on.exit(par(oldpar))
  for (n_value in sort(unique(cont$n))) {
    plot(NA, xlim = c(0, 4), ylim = c(0, 1), xlab = "c in delta_n = c/sqrt(n)",
         ylab = "Empirical rejection probability", main = paste("n =", n_value),
         las = 1, bty = "l", cex.lab = .92)
    for (j in seq_along(methods)) {
      z <- cont[cont$n == n_value & cont$method == methods[j], ]; z <- z[order(z$c), ]
      lines(z$c, z$rejection_probability, type = "o", col = cols[j],
            lwd = 1.8, pch = c(16, 17, 15, 18)[j], cex = .85)
    }
    if (n_value == min(cont$n)) legend("topleft", methods, col = cols, lwd = 1.8,
      pch = c(16, 17, 15, 18), bty = "n", cex = .72)
  }
  mtext("Contiguous Gaussian location alternatives", outer = TRUE, cex = 1.05, font = 2)
}
pdf(file.path(out_dir, "contiguous_alternatives_power.pdf"), width = 10.2, height = 4.3,
    family = "Helvetica", useDingbats = FALSE)
draw_contiguous(); dev.off()
png(file.path(out_dir, "contiguous_alternatives_power.png"), width = 2300, height = 1000,
    res = 250, type = "cairo-png")
draw_contiguous(); dev.off()

writeLines(c("Figures generated from saved result summaries only.",
  "Experiment B uses simulation_localized_comparison/results/summaries/final_B1000/aggregated_power.csv.",
  "Contiguous alternatives use the independent Stage 4 recalculation.",
  "No simulation or calibration was run. The corrected Monte Carlo results remain table-only."),
  file.path(out_dir, "README.txt"))
cat("Figures written to", normalizePath(out_dir, winslash = "/"), "\n")
