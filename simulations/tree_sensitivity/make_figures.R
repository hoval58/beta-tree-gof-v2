# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
summary <- readRDS(file.path(
  paper_root, "results", "tree_sensitivity", "summaries", tag,
  paste0("aggregated_results_", tag, ".rds")
))
figure_dir <- file.path(paper_root, "figures", "tree_sensitivity", tag)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)

variant_colors <- c(full = "#0072B2", leaves_only = "#D55E00")
n_lty <- c(`500` = 1, `1000` = 2)
variant_pch <- c(full = 16, leaves_only = 17)
variant_labels <- c(full = "Full tree", leaves_only = "Leaves only")

open_devices <- function(stem, width, height, draw) {
  grDevices::pdf(file.path(figure_dir, paste0(stem, ".pdf")),
                 width = width, height = height, family = "sans")
  draw(); grDevices::dev.off()
  grDevices::png(file.path(figure_dir, paste0(stem, ".png")),
                 width = width, height = height, units = "in", res = 300,
                 type = "cairo-png")
  draw(); grDevices::dev.off()
}

draw_series_panel <- function(data, x_name, y_name, x_ticks, x_labels,
                              y_lim, main, ylab) {
  plot(NA, xlim = range(x_ticks), ylim = y_lim, xaxt = "n",
       xlab = "", ylab = ylab, main = main, bty = "l", las = 1)
  axis(1, at = x_ticks, labels = x_labels)
  abline(h = pretty(y_lim), col = "grey90", lwd = 0.6)
  for (n_value in c(500, 1000)) for (variant in c("full", "leaves_only")) {
    z <- data[data$n == n_value & data$tree_variant == variant, ]
    z <- z[order(z[[x_name]]), ]
    lines(z[[x_name]], z[[y_name]], col = variant_colors[[variant]],
          lty = n_lty[[as.character(n_value)]], lwd = 1.6)
    points(z[[x_name]], z[[y_name]], col = variant_colors[[variant]],
           pch = variant_pch[[variant]], cex = 0.9)
  }
}

draw_all_nodes_vs_leaves <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  par(mfrow = c(1, 3), mar = c(3.8, 4.0, 2.6, 0.8),
      oma = c(2.0, 0.2, 0.4, 0.2), mgp = c(2.3, 0.7, 0), tcl = -0.25,
      cex.axis = 0.83, cex.lab = 0.9, cex.main = 0.95)
  global <- summary[summary$experiment == "global_multimodal" &
                      summary$threshold_multiplier == 4, ]
  localized <- summary[summary$experiment == "localized" &
                         summary$threshold_multiplier == 4, ]
  draw_series_panel(global, "effect", "rejection_rate", c(0.70, 0.85),
                    c("0.70", "0.85"), c(0, 1),
                    "A  Global alternative", "Rejection probability")
  mtext("Mixture separation a", side = 1, line = 2.2)
  draw_series_panel(localized, "effect", "rejection_rate", c(0.04, 0.08),
                    c("0.04", "0.08"), c(0, 1),
                    "B  Localized detection", "Rejection probability")
  mtext(expression(epsilon), side = 1, line = 2.2)
  draw_series_panel(localized, "effect", "mean_IoU_conditional_on_rejection",
                    c(0.04, 0.08), c("0.04", "0.08"), c(0, 0.35),
                    "C  Localized IoU", "Mean IoU | rejection")
  mtext(expression(epsilon), side = 1, line = 2.2)
  legend("topleft", legend = variant_labels, col = variant_colors,
         pch = variant_pch, lty = 1, lwd = 1.4, bty = "n", cex = 0.73)
  legend("topright", legend = c("n = 500", "n = 1000"), col = "grey30",
         lty = c(1, 2), lwd = 1.4, bty = "n", cex = 0.73)
  mtext(expression(paste("Threshold = 4 log ", n, "; B = 1000")),
        side = 1, outer = TRUE, line = 0.4, cex = 0.82)
}

open_devices("figure1_all_nodes_vs_leaves", 10.2, 3.5, draw_all_nodes_vs_leaves)

draw_threshold_sensitivity <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  par(mfrow = c(1, 3), mar = c(3.8, 4.0, 2.6, 0.8),
      oma = c(2.0, 0.2, 0.4, 0.2), mgp = c(2.3, 0.7, 0), tcl = -0.25,
      cex.axis = 0.83, cex.lab = 0.9, cex.main = 0.95)
  local <- summary[summary$experiment == "localized" & summary$effect == 0.04, ]
  draw_series_panel(local, "threshold_multiplier", "rejection_rate", c(2, 4, 8),
                    c("2", "4", "8"), c(0, 0.5),
                    "A  Detection", "Rejection probability")
  mtext("Threshold multiplier c", side = 1, line = 2.2)

  complexity <- unique(summary[summary$experiment == "null_size" &
                                 summary$tree_variant == "full",
                               c("n", "threshold_multiplier", "mean_number_of_nodes",
                                 "mean_maximum_depth")])
  plot(NA, xlim = c(2, 8), ylim = c(0, 270), xaxt = "n", xlab = "",
       ylab = "Number of nodes", main = "B  Tree complexity", bty = "l", las = 1)
  axis(1, at = c(2, 4, 8)); abline(h = pretty(c(0, 270)), col = "grey90", lwd = 0.6)
  complexity_colors <- c(`500` = "#009E73", `1000` = "#CC79A7")
  for (n_value in c(500, 1000)) {
    z <- complexity[complexity$n == n_value, ]; z <- z[order(z$threshold_multiplier), ]
    lines(z$threshold_multiplier, z$mean_number_of_nodes,
          col = complexity_colors[[as.character(n_value)]], lwd = 1.6)
    points(z$threshold_multiplier, z$mean_number_of_nodes,
           col = complexity_colors[[as.character(n_value)]], pch = if (n_value == 500) 15 else 18)
    text(z$threshold_multiplier, z$mean_number_of_nodes,
         labels = paste0("D=", z$mean_maximum_depth), pos = 3, cex = 0.7,
         col = complexity_colors[[as.character(n_value)]])
  }
  legend("topright", legend = c("n = 500", "n = 1000"),
         col = complexity_colors, pch = c(15, 18), lty = 1, lwd = 1.4,
         bty = "n", cex = 0.75)
  mtext("Threshold multiplier c", side = 1, line = 2.2)

  draw_series_panel(local, "threshold_multiplier", "mean_IoU_conditional_on_rejection",
                    c(2, 4, 8), c("2", "4", "8"), c(0, 0.22),
                    "C  Localization", "Mean IoU | rejection")
  mtext("Threshold multiplier c", side = 1, line = 2.2)
  legend("topleft", legend = variant_labels, col = variant_colors,
         pch = variant_pch, lty = 1, lwd = 1.4, bty = "n", cex = 0.73)
  legend("topright", legend = c("n = 500", "n = 1000"), col = "grey30",
         lty = c(1, 2), lwd = 1.4, bty = "n", cex = 0.73)
  mtext(expression(paste("Localized alternative: ", epsilon, " = 0.04; B = 1000")),
        side = 1, outer = TRUE, line = 0.4, cex = 0.82)
}

open_devices("figure2_threshold_sensitivity", 10.2, 3.5, draw_threshold_sensitivity)

draw_hd_depth <- function() {
  old <- par(no.readonly = TRUE); on.exit(par(old))
  par(mar = c(4.2, 4.2, 2.0, 0.8), mgp = c(2.5, 0.7, 0), tcl = -0.25,
      cex.axis = 0.9, cex.lab = 0.95)
  hd <- summary[summary$experiment == "hd_depth", ]
  threshold_colors <- c(`2` = "#0072B2", `4` = "#D55E00", `8` = "#009E73")
  threshold_pch <- c(`2` = 16, `4` = 17, `8` = 15)
  plot(NA, xlim = c(1, 10), ylim = c(0, 1), xaxt = "n",
       xlab = "Signal coordinate", ylab = "Rejection probability",
       bty = "l", las = 1)
  axis(1, at = c(1, 5, 10)); abline(h = c(0.05, seq(0.2, 1, 0.2)),
                                     col = "grey90", lwd = 0.6)
  abline(h = 0.05, col = "grey55", lty = 3)
  for (threshold in c(2, 4, 8)) {
    z <- hd[hd$threshold_multiplier == threshold, ]
    z <- z[order(z$signal_coordinate_if_applicable), ]
    lines(z$signal_coordinate_if_applicable, z$rejection_rate,
          col = threshold_colors[[as.character(threshold)]], lwd = 1.7)
    points(z$signal_coordinate_if_applicable, z$rejection_rate,
           col = threshold_colors[[as.character(threshold)]],
           pch = threshold_pch[[as.character(threshold)]], cex = 1.0)
  }
  legend("right", legend = c("2 log n  (D=7)", "4 log n  (D=6)", "8 log n  (D=5)"),
         col = threshold_colors, pch = threshold_pch, lty = 1, lwd = 1.5,
         bty = "n", cex = 0.83)
  mtext(expression(paste(n, " = 1000, d = 10, ", delta, " = 0.20; B = 1000")),
        side = 3, line = 0.3, cex = 0.85)
}

open_devices("figure3_high_dimensional_depth", 5.7, 4.2, draw_hd_depth)

captions <- c(
  "Figure 1. Full-tree versus leaf-only Beta-tree sensitivity at the manuscript stopping threshold 4 log n. Panel A shows power against the moment-matched symmetric Gaussian mixture, Panel B shows detection probability for the localized uniform-mixture alternative with A=[0.65,0.85]^2, and Panel C shows intersection-over-union of the union of minimal significant rectangles with A, conditional on rejection. Color and point shape identify the tested node collection; line type identifies sample size. Each point uses B=1000 replicates at alpha=0.05.",
  "Figure 2. Sensitivity to the minimum-node-size threshold c log n for c in {2,4,8}. Panels A and C show localized detection and conditional localization IoU at epsilon=0.04; Panel B reports total tree size, with maximum node depth D annotated at each point. Smaller c produces a deeper tree with more simultaneous comparisons, but neither detection nor localization changes monotonically. Each point uses B=1000 replicates at alpha=0.05.",
  "Figure 3. Targeted high-dimensional depth check for N_10(delta e_j,I_10), with n=1000, delta=0.20, and j in {1,5,10}. Curves compare stopping thresholds; legend annotations give maximum node depth. The corresponding split-coordinate sets are 1:7, 1:6, and 1:5 for thresholds 2 log n, 4 log n, and 8 log n. Lowering the threshold therefore reaches coordinate 7 but not coordinate 10. Each point uses B=1000 replicates at alpha=0.05."
)
writeLines(captions, file.path(figure_dir, "figure_captions.txt"))
message("Wrote figures to ", figure_dir)
