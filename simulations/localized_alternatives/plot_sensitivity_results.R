# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
args <- commandArgs(TRUE)
if (length(args) < 2L) stop("Usage: Rscript plot_sensitivity_results.R REGION_RUN LOCAL_RUN")
region_label <- args[[1L]]
local_label <- args[[2L]]
figure_dir <- file.path(project_dir, "figures", "localized_alternatives")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
read_summary <- function(label) readRDS(file.path(
  project_dir, "results", "localized_alternatives", "summaries", label,
  paste0("localized_summary_", label, ".rds")
))
region <- read_summary(region_label)
local <- read_summary(local_label)

# Keep this compact: n=500 is the central sample size, with one panel each for
# detection and conditional IoU and one curve per affected-region area.
draw_region <- function() {
  z <- region[region$n == 500, ]
  labels <- c(large = "area 0.16", medium = "area 0.04", small = "area 0.01")
  colors <- c(large = "#009E73", medium = "#0072B2", small = "#D55E00")
  old <- par(mfrow = c(1, 2), mar = c(4.3, 4.3, 2.3, 1), oma = c(0.7, 0.7, 2, 0))
  on.exit(par(old), add = TRUE)
  for (panel in c("rejection_rate", "mean_IoU_conditional_on_rejection")) {
    plot(NA, xlim = range(z$epsilon), ylim = c(0, 1), xlab = expression(epsilon),
         ylab = if (panel == "rejection_rate") "Rejection probability" else "Conditional mean IoU",
         main = if (panel == "rejection_rate") "Detection" else "Localization", las = 1)
    for (region_name in names(labels)) {
      zz <- z[z$region_label == region_name, ]
      zz <- zz[order(zz$epsilon), ]
      lines(zz$epsilon, zz[[panel]], type = "o", pch = 16, lwd = 2,
            col = colors[[region_name]])
    }
    if (panel == "rejection_rate") abline(h = 0.05, lty = 2, col = "grey50")
    if (panel != "rejection_rate") legend("topright", labels, col = colors,
                                           pch = 16, lwd = 2, bty = "n")
  }
  mtext("Affected-region size sensitivity (n = 500)", side = 3, outer = TRUE,
        line = 0.4, font = 2, cex = 1.1)
}

for (extension in c("pdf", "png")) {
  path <- file.path(figure_dir, paste0("figure4_region_size_", region_label, ".", extension))
  if (extension == "pdf") pdf(path, width = 8, height = 4.2, useDingbats = FALSE) else
    png(path, width = 8, height = 4.2, units = "in", res = 300)
  draw_region()
  dev.off()
}

local_table <- local[, c("n", "c", "epsilon", "number_of_replicates", "rejection_rate",
                         "MCSE_rejection_rate")]
local_table <- local_table[order(local_table$c, local_table$n), ]
utils::write.csv(local_table, file.path(
  project_dir, "results", "localized_alternatives", "summaries", local_label,
  paste0("local_sqrt_n_power_table_", local_label, ".csv")
), row.names = FALSE)

draw_local <- function() {
  ns <- sort(unique(local$n))
  colors <- c("#0072B2", "#D55E00", "#009E73")
  plot(NA, xlim = range(local$c), ylim = c(0, 1),
       xlab = expression(c ~ "in" ~ epsilon[n] == c / sqrt(n)),
       ylab = "Rejection probability", las = 1,
       main = expression("Local " * n^{-1/2} * " alternatives"))
  abline(h = 0.05, lty = 2, col = "grey50")
  for (i in seq_along(ns)) {
    z <- local[local$n == ns[[i]], ]
    z <- z[order(z$c), ]
    lines(z$c, z$rejection_rate, type = "o", pch = 15 + i, lwd = 2, col = colors[[i]])
  }
  legend("topleft", paste0("n = ", ns), col = colors, pch = 15 + seq_along(ns),
         lwd = 2, bty = "n")
}
for (extension in c("pdf", "png")) {
  path <- file.path(figure_dir, paste0("figure5_local_sqrt_n_", local_label, ".", extension))
  if (extension == "pdf") pdf(path, width = 5.5, height = 4.6, useDingbats = FALSE) else
    png(path, width = 5.5, height = 4.6, units = "in", res = 300)
  draw_local()
  dev.off()
}
message("Wrote region-size and local-alternative sensitivity outputs.")
