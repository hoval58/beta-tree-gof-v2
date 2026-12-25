# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
summary_path <- file.path(paper_root, "results", "tree_sensitivity", "summaries", tag,
                          paste0("aggregated_results_", tag, ".csv"))
fig_dir <- file.path(paper_root, "figures", "tree_sensitivity", tag)
z <- read.csv(summary_path, stringsAsFactors = FALSE)
png_path <- file.path(fig_dir, "figure2_threshold_sensitivity_v2.png")
pdf_path <- file.path(fig_dir, "figure2_threshold_sensitivity_v2.pdf")
if (file.exists(png_path) || file.exists(pdf_path)) stop("Refusing to overwrite v2 figure.")

config_cols <- c("#1B4F72", "#2E86C1", "#7D3C98", "#AF7AC5")
variant_pch <- c(full = 16, leaves_only = 17)
draw_metric <- function(dat, y, main, ylab, ylim) {
  configs <- unique(dat[c("n", "effect")])
  configs <- configs[order(configs$n, configs$effect), ]
  plot(NA, xlim = c(1.8, 8.2), ylim = ylim, xaxt = "n", xlab = "Threshold multiplier, c",
       ylab = ylab, main = main, bty = "l")
  axis(1, c(2, 4, 8))
  for (i in seq_len(nrow(configs))) for (variant in c("full", "leaves_only")) {
    q <- dat[dat$n == configs$n[[i]] & dat$effect == configs$effect[[i]] &
               dat$tree_variant == variant, ]
    q <- q[order(q$threshold_multiplier), ]
    lines(q$threshold_multiplier, q[[y]], type = "b", col = config_cols[[i]],
          pch = variant_pch[[variant]], lty = ifelse(variant == "full", 1, 2), lwd = 1.2)
  }
}
draw <- function() {
  old <- par(mfrow = c(1, 3), mar = c(4.4, 4.1, 2.5, 0.8), oma = c(4.2, 0, 0, 0))
  on.exit(par(old))
  global <- z[z$experiment == "global_multimodal", ]
  draw_metric(global, "rejection_rate", "A  Global power", "Rejection probability", c(0, 1))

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
    text(q$threshold_multiplier, q$mean_number_of_nodes,
         paste0("D=", q$mean_maximum_depth), pos = 3, cex = 0.72,
         col = c("#2E86C1", "#7D3C98")[[i]])
  }
  legend("topright", c("n=500", "n=1000"), col = c("#2E86C1", "#7D3C98"),
         pch = c(16, 17), lty = 1, bty = "n", cex = 0.78)

  localized <- z[z$experiment == "localized", ]
  draw_metric(localized, "mean_IoU_conditional_on_rejection", "C  Localization",
              "Mean IoU | rejection", c(0, 0.45))

  legend("bottom", inset = c(0, -0.34), xpd = NA, horiz = TRUE, bty = "n", cex = 0.72,
         legend = c("n=500, effect 1", "n=500, effect 2",
                    "n=1000, effect 1", "n=1000, effect 2"),
         col = config_cols, lty = 1, lwd = 1.4)
  legend("bottom", inset = c(0, -0.49), xpd = NA, horiz = TRUE, bty = "n", cex = 0.75,
         legend = c("Full tree", "Leaves only"), col = "grey25",
         pch = variant_pch, lty = c(1, 2))
}
grDevices::png(png_path, width = 12, height = 5.2, units = "in", res = 300, pointsize = 10)
draw(); grDevices::dev.off()
grDevices::pdf(pdf_path, width = 12, height = 5.2, pointsize = 10, useDingbats = FALSE)
draw(); grDevices::dev.off()
message("Wrote improved threshold figure to ", fig_dir)
