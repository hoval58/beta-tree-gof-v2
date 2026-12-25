# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
z <- read.csv(file.path(paper_root, "results", "tree_sensitivity", "summaries", tag,
                        paste0("aggregated_results_", tag, ".csv")), stringsAsFactors = FALSE)
fig_dir <- file.path(paper_root, "figures", "tree_sensitivity", tag)
png_path <- file.path(fig_dir, "figure2_threshold_sensitivity_v3.png")
pdf_path <- file.path(fig_dir, "figure2_threshold_sensitivity_v3.pdf")
if (file.exists(png_path) || file.exists(pdf_path)) stop("Refusing to overwrite v3 figure.")
cols <- c("#1B4F72", "#2E86C1", "#7D3C98", "#AF7AC5")
pch <- c(full = 16, leaves_only = 17)

metric_panel <- function(dat, y, main, ylab, ylim, labels, legend_xy) {
  configs <- unique(dat[c("n", "effect")]); configs <- configs[order(configs$n, configs$effect), ]
  plot(NA, xlim = c(1.8, 8.2), ylim = ylim, xaxt = "n", xlab = "Threshold multiplier, c",
       ylab = ylab, main = main, bty = "l")
  axis(1, c(2, 4, 8))
  for (i in seq_len(nrow(configs))) for (variant in c("full", "leaves_only")) {
    q <- dat[dat$n == configs$n[[i]] & dat$effect == configs$effect[[i]] &
               dat$tree_variant == variant, ]
    q <- q[order(q$threshold_multiplier), ]
    lines(q$threshold_multiplier, q[[y]], type = "b", col = cols[[i]], pch = pch[[variant]],
          lty = ifelse(variant == "full", 1, 2), lwd = 1.2)
  }
  legend(legend_xy[[1L]], legend_xy[[2L]], labels, col = cols, pch = 16, lty = 1,
         bty = "n", cex = 0.65, y.intersp = 0.9)
}

draw <- function() {
  old <- par(mfrow = c(1, 3), mar = c(4.4, 4.1, 2.5, 0.8))
  on.exit(par(old))
  global <- z[z$experiment == "global_multimodal", ]
  metric_panel(global, "rejection_rate", "A  Global power", "Rejection probability", c(0, 1),
               c("n=500, a=.70", "n=500, a=.85", "n=1000, a=.70", "n=1000, a=.85"),
               c(5.05, 0.57))
  legend(5.05, 0.29, c("Full tree", "Leaves only"), col = "grey25", pch = pch,
         lty = c(1, 2), bty = "n", cex = 0.67, y.intersp = 0.9)

  structure <- unique(z[z$experiment == "null_size" & z$tree_variant == "full",
                        c("n", "threshold_multiplier", "mean_number_of_nodes", "mean_maximum_depth")])
  plot(NA, xlim = c(1.8, 8.2), ylim = c(0, 285), xaxt = "n",
       xlab = "Threshold multiplier, c", ylab = "Number of nodes",
       main = "B  Tree complexity", bty = "l")
  axis(1, c(2, 4, 8))
  for (i in seq_along(sort(unique(structure$n)))) {
    n0 <- sort(unique(structure$n))[[i]]
    q <- structure[structure$n == n0, ]; q <- q[order(q$threshold_multiplier), ]
    lines(q$threshold_multiplier, q$mean_number_of_nodes, type = "b",
          col = c("#2E86C1", "#7D3C98")[[i]], pch = c(16, 17)[[i]], lwd = 1.3)
    text(q$threshold_multiplier, q$mean_number_of_nodes, paste0("D=", q$mean_maximum_depth),
         pos = 3, cex = 0.72, col = c("#2E86C1", "#7D3C98")[[i]])
  }
  legend("topright", c("n=500", "n=1000"), col = c("#2E86C1", "#7D3C98"),
         pch = c(16, 17), lty = 1, bty = "n", cex = 0.75)

  localized <- z[z$experiment == "localized", ]
  metric_panel(localized, "mean_IoU_conditional_on_rejection", "C  Localization",
               "Mean IoU | rejection", c(0, 0.45),
               c("n=500, eps=.04", "n=500, eps=.08", "n=1000, eps=.04", "n=1000, eps=.08"),
               c(5.0, 0.44))
}
grDevices::png(png_path, width = 12, height = 4.7, units = "in", res = 300, pointsize = 10)
draw(); grDevices::dev.off()
grDevices::pdf(pdf_path, width = 12, height = 4.7, pointsize = 10, useDingbats = FALSE)
draw(); grDevices::dev.off()
message("Wrote publication threshold figure to ", fig_dir)
