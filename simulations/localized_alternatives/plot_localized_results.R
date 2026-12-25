# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(project_dir, "beta_tree_functions.R"))
source(file.path(script_dir, "config.R"))
source(file.path(script_dir, "localized_utils.R"))
source(file.path(script_dir, "beta_tree_adapter.R"))

args <- commandArgs(TRUE)
run_label <- if (length(args)) args[[1L]] else "final_B1000"
summary_dir <- file.path(project_dir, "results", "localized_alternatives", "summaries", run_label)
raw_dir <- file.path(project_dir, "results", "localized_alternatives", "raw", run_label)
figure_dir <- file.path(project_dir, "figures", "localized_alternatives")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
summary <- readRDS(file.path(summary_dir, paste0("localized_summary_", run_label, ".rds")))
raw <- readRDS(file.path(raw_dir, paste0("localized_raw_", run_label, ".rds")))
summary <- summary[summary$region_label == "medium", ]
sample_sizes <- sort(unique(summary$n))
colors <- c("#0072B2", "#D55E00", "#009E73")

draw_power <- function() {
  old <- par(mfrow = c(1, length(sample_sizes)), mar = c(4.4, 4.3, 2.2, 1),
             oma = c(1.2, 1.5, 2.3, 0))
  on.exit(par(old), add = TRUE)
  for (i in seq_along(sample_sizes)) {
    z <- summary[summary$n == sample_sizes[[i]], ]
    z <- z[order(z$epsilon), ]
    plot(z$epsilon, z$rejection_rate, type = "o", pch = 16, lwd = 2,
         col = colors[[i]], ylim = c(0, 1), xlim = range(summary$epsilon),
         xlab = expression(epsilon), ylab = if (i == 1L) "Rejection probability" else "",
         main = paste0("n = ", sample_sizes[[i]]), las = 1)
    abline(h = LOCALIZED_ALPHA, lty = 2, col = "grey45")
    lower <- pmax(0, z$rejection_rate - 1.96 * z$MCSE_rejection_rate)
    upper <- pmin(1, z$rejection_rate + 1.96 * z$MCSE_rejection_rate)
    arrows(z$epsilon, lower, z$epsilon, upper, angle = 90, code = 3,
           length = 0.035, col = colors[[i]])
  }
  mtext("Detection power under a spatially localized alternative", side = 3,
        outer = TRUE, line = 0.6, font = 2, cex = 1.15)
  mtext("Affected region: [0.65, 0.85] x [0.65, 0.85]; nominal alpha = 0.05",
        side = 3, outer = TRUE, line = -0.8, cex = 0.83)
}

draw_localization <- function() {
  old <- par(mfrow = c(1, length(sample_sizes)), mar = c(4.4, 4.3, 2.2, 1),
             oma = c(1.2, 1.5, 2.3, 0))
  on.exit(par(old), add = TRUE)
  metric_colors <- c("#D55E00", "#0072B2")
  for (i in seq_along(sample_sizes)) {
    z <- summary[summary$n == sample_sizes[[i]], ]
    z <- z[order(z$epsilon), ]
    plot(z$epsilon, z$mean_precision_conditional_on_rejection, type = "o",
         pch = 16, lwd = 2, col = metric_colors[[1L]], ylim = c(0, 1),
         xlim = range(summary$epsilon), xlab = expression(epsilon),
         ylab = if (i == 1L) "Conditional mean" else "",
         main = paste0("n = ", sample_sizes[[i]]), las = 1)
    lines(z$epsilon, z$mean_recall_conditional_on_rejection, type = "o",
          pch = 17, lwd = 2, col = metric_colors[[2L]])
    if (i == length(sample_sizes)) {
      legend("topright", c("Precision", "Recall"), col = metric_colors,
             pch = c(16, 17), lwd = 2, bty = "n", cex = 0.87)
    }
  }
  mtext("Localization accuracy conditional on Beta-tree rejection", side = 3,
        outer = TRUE, line = 0.6, font = 2, cex = 1.15)
  mtext("Union of minimal significant rectangles", side = 3,
        outer = TRUE, line = -0.8, cex = 0.83)
}

save_two_formats <- function(stem, draw, width, height) {
  grDevices::pdf(file.path(figure_dir, paste0(stem, "_", run_label, ".pdf")),
                 width = width, height = height, useDingbats = FALSE)
  draw()
  grDevices::dev.off()
  grDevices::png(file.path(figure_dir, paste0(stem, "_", run_label, ".png")),
                 width = width, height = height, units = "in", res = 300)
  draw()
  grDevices::dev.off()
}

save_two_formats("figure1_detection_power", draw_power, 10.5, 4.1)
save_two_formats("figure2_localization_accuracy", draw_localization, 10.5, 4.1)

# Reproducible representative examples: n=500 and weak/moderate/strong epsilon
# values fixed in advance; within each setting choose the rejecting run whose
# IoU is closest to the median IoU among rejecting runs.
example_n <- 500L
example_epsilons <- c(0.02, 0.04, 0.10)
example_labels <- c("Weak", "Moderate", "Strong")
selections <- vector("list", length(example_epsilons))
for (i in seq_along(example_epsilons)) {
  candidates <- raw[raw$n == example_n & raw$region_label == "medium" &
                      abs(raw$epsilon - example_epsilons[[i]]) < 1e-12 & raw$reject, ]
  if (!nrow(candidates)) stop("No rejecting run is available for example epsilon ", example_epsilons[[i]])
  median_IoU <- stats::median(candidates$IoU)
  chosen <- candidates[which.min(abs(candidates$IoU - median_IoU)), , drop = FALSE]
  chosen$example_label <- example_labels[[i]]
  chosen$selection_target_median_IoU <- median_IoU
  selections[[i]] <- chosen
}
selections <- do.call(rbind, selections)
utils::write.csv(selections,
                 file.path(summary_dir, paste0("example_selection_", run_label, ".csv")),
                 row.names = FALSE, na = "")

draw_examples <- function() {
  old <- par(mfrow = c(1, 3), mar = c(4.2, 4.2, 3.2, 1), oma = c(0.5, 0.5, 2.5, 0))
  on.exit(par(old), add = TRUE)
  medium_row <- LOCALIZED_REGIONS[LOCALIZED_REGIONS$region_label == "medium", ]
  target <- region_row_to_rectangle(medium_row)
  for (i in seq_len(nrow(selections))) {
    z <- selections[i, ]
    set.seed(z$seed)
    X <- generate_localized_mixture(z$n, z$epsilon, target)
    fit <- run_beta_tree_localized(X, z$alpha)
    plot(X[, 1L], X[, 2L], pch = 16, cex = 0.34, col = grDevices::adjustcolor("black", 0.45),
         xlim = c(0, 1), ylim = c(0, 1), asp = 1, xlab = expression(x[1]),
         ylab = expression(x[2]), las = 1, main = "")
    mtext(sprintf("%s departure", z$example_label), side = 3, line = 1.45,
          font = 2, cex = 0.95)
    rect(target[["xmin"]], target[["ymin"]], target[["xmax"]], target[["ymax"]],
         border = "#0072B2", lwd = 2.3, lty = 2)
    rectangles <- fit$minimal_significant_rectangles
    if (nrow(rectangles)) {
      rect(rectangles[, "xmin"], rectangles[, "ymin"], rectangles[, "xmax"],
           rectangles[, "ymax"], border = "#D55E00", lwd = 2)
    }
    mtext(sprintf("epsilon = %.2f; replicate %d; IoU = %.3f",
                  z$epsilon, z$replicate, z$IoU), side = 3, line = 0.25, cex = 0.70)
    if (i == 1L) legend("topleft", c("True A", "Minimal significant"),
                        col = c("#0072B2", "#D55E00"), lty = c(2, 1), lwd = 2,
                        bty = "n", cex = 0.75)
  }
  mtext("Representative Beta-tree localizations (median-IoU rejecting runs)",
        side = 3, outer = TRUE, line = 0.45, font = 2, cex = 1.1)
}
save_two_formats("figure3_example_localizations", draw_examples, 10.5, 3.9)
message("Wrote Figures 1-3 to ", figure_dir)
