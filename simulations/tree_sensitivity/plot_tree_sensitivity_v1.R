# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"

summary_path <- file.path(paper_root, "results", "tree_sensitivity", "summaries", tag,
                          paste0("aggregated_results_", tag, ".csv"))
if (!file.exists(summary_path)) stop("Missing aggregate results: ", summary_path)
z <- read.csv(summary_path, stringsAsFactors = FALSE)
fig_dir <- file.path(paper_root, "figures", "tree_sensitivity", tag)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

outputs <- file.path(fig_dir, c(
  "figure1_full_vs_leaves.png", "figure1_full_vs_leaves.pdf",
  "figure2_threshold_sensitivity.png", "figure2_threshold_sensitivity.pdf",
  "figure3_high_dimensional_depth.png", "figure3_high_dimensional_depth.pdf",
  "figure_table_captions.txt"
))
if (any(file.exists(outputs))) stop("Refusing to overwrite existing figure output(s).")

variant_col <- c(full = "#1B4F72", leaves_only = "#C0392B")
variant_pch <- c(full = 16, leaves_only = 17)
open_pair <- function(stem, draw, width = 11, height = 4.2) {
  grDevices::png(file.path(fig_dir, paste0(stem, ".png")), width = width,
                 height = height, units = "in", res = 300, pointsize = 10)
  draw(); grDevices::dev.off()
  grDevices::pdf(file.path(fig_dir, paste0(stem, ".pdf")), width = width,
                 height = height, pointsize = 10, useDingbats = FALSE)
  draw(); grDevices::dev.off()
}

paired_panel <- function(dat, y, main, ylab, ylim = c(0, 1)) {
  dat$key <- if (dat$experiment[[1L]] == "global_multimodal") {
    sprintf("n=%d\na=%.2f", dat$n, dat$effect)
  } else {
    sprintf("n=%d\neps=%.2f", dat$n, dat$effect)
  }
  keys <- unique(dat$key)
  plot(NA, xlim = c(0.6, length(keys) + 0.4), ylim = ylim, xaxt = "n",
       xlab = "Configuration", ylab = ylab, main = main, bty = "l")
  axis(1, seq_along(keys), keys, cex.axis = 0.78)
  abline(h = 0.05, col = "grey70", lty = 3)
  for (v in c("full", "leaves_only")) {
    q <- dat[dat$tree_variant == v, ]
    x <- match(q$key, keys) + ifelse(v == "full", -0.08, 0.08)
    points(x, q[[y]], pch = variant_pch[[v]], col = variant_col[[v]], cex = 1.05)
    if (y == "rejection_rate") {
      arrows(x, pmax(0, q[[y]] - 1.96 * q$MCSE), x,
             pmin(1, q[[y]] + 1.96 * q$MCSE), angle = 90, code = 3,
             length = 0.035, col = variant_col[[v]])
    }
  }
}

draw1 <- function() {
  old <- par(mfrow = c(1, 3), mar = c(5.2, 4, 2.4, 0.8), oma = c(0, 0, 0.4, 0))
  on.exit(par(old))
  g <- z[z$experiment == "global_multimodal" & z$threshold_multiplier == 4, ]
  l <- z[z$experiment == "localized" & z$threshold_multiplier == 4, ]
  paired_panel(g, "rejection_rate", "A  Global detection", "Rejection probability")
  paired_panel(l, "rejection_rate", "B  Localized detection", "Rejection probability")
  paired_panel(l, "mean_IoU_conditional_on_rejection", "C  Localization",
               "Mean IoU | rejection", c(0, max(0.4, l$mean_IoU_conditional_on_rejection, na.rm = TRUE)))
  legend("topright", c("Full tree", "Leaves only"), col = variant_col,
         pch = variant_pch, bty = "n", cex = 0.82)
}
open_pair("figure1_full_vs_leaves", draw1)

threshold_panel <- function(dat, y, main, ylab, ylim = NULL) {
  if (is.null(ylim)) ylim <- range(dat[[y]], finite = TRUE)
  plot(NA, xlim = c(1.8, 8.2), ylim = ylim, xaxt = "n", xlab = "Threshold multiplier, c",
       ylab = ylab, main = main, bty = "l")
  axis(1, c(2, 4, 8))
  configs <- unique(dat[c("n", "effect", "tree_variant")])
  palette <- c("#1B4F72", "#2E86C1", "#7D3C98", "#AF7AC5")
  for (i in seq_len(nrow(configs))) {
    cfg <- configs[i, ]
    q <- dat[dat$n == cfg$n & dat$effect == cfg$effect &
               dat$tree_variant == cfg$tree_variant, ]
    q <- q[order(q$threshold_multiplier), ]
    color_index <- match(paste(cfg$n, cfg$effect),
                         unique(paste(configs$n, configs$effect)))
    lines(q$threshold_multiplier, q[[y]], type = "b",
          col = palette[[color_index]], pch = variant_pch[[cfg$tree_variant]],
          lty = ifelse(cfg$tree_variant == "full", 1, 2))
  }
}

draw2 <- function() {
  old <- par(mfrow = c(1, 3), mar = c(4.4, 4, 2.4, 0.8))
  on.exit(par(old))
  g <- z[z$experiment == "global_multimodal", ]
  threshold_panel(g, "rejection_rate", "A  Global power", "Rejection probability", c(0, 1))
  structure <- unique(z[z$experiment == "null_size" & z$tree_variant == "full",
                        c("n", "threshold_multiplier", "mean_number_of_nodes", "mean_maximum_depth")])
  plot(NA, xlim = c(1.8, 8.2), ylim = c(0, max(structure$mean_number_of_nodes) * 1.05),
       xaxt = "n", xlab = "Threshold multiplier, c", ylab = "Number of nodes",
       main = "B  Tree complexity", bty = "l")
  axis(1, c(2, 4, 8))
  for (i in seq_along(sort(unique(structure$n)))) {
    n0 <- sort(unique(structure$n))[[i]]
    q <- structure[structure$n == n0, ]; q <- q[order(q$threshold_multiplier), ]
    lines(q$threshold_multiplier, q$mean_number_of_nodes, type = "b",
          col = c("#2E86C1", "#7D3C98")[[i]], pch = c(16, 17)[[i]])
    text(q$threshold_multiplier, q$mean_number_of_nodes,
         labels = paste0("D=", q$mean_maximum_depth), pos = 3, cex = 0.72,
         col = c("#2E86C1", "#7D3C98")[[i]])
  }
  legend("topright", c("n=500", "n=1000"), col = c("#2E86C1", "#7D3C98"),
         pch = c(16, 17), lty = 1, bty = "n", cex = 0.8)
  l <- z[z$experiment == "localized", ]
  threshold_panel(l, "mean_IoU_conditional_on_rejection", "C  Localization",
                  "Mean IoU | rejection", c(0, max(0.4, l$mean_IoU_conditional_on_rejection, na.rm = TRUE)))
}
open_pair("figure2_threshold_sensitivity", draw2)

draw3 <- function() {
  hd <- z[z$experiment == "hd_depth", ]
  old <- par(mar = c(4.4, 4.2, 2.2, 1))
  on.exit(par(old))
  plot(NA, xlim = c(0.5, 10.5), ylim = c(0, 1), xaxt = "n",
       xlab = "Signal coordinate", ylab = "Rejection probability",
       main = "Targeted d=10 depth check", bty = "l")
  axis(1, c(1, 5, 10))
  cols <- c(`2` = "#1B4F72", `4` = "#C0392B", `8` = "#117864")
  pchs <- c(`2` = 16, `4` = 17, `8` = 15)
  for (threshold in c(2, 4, 8)) {
    q <- hd[hd$threshold_multiplier == threshold, ]
    q <- q[order(q$signal_coordinate_if_applicable), ]
    lines(q$signal_coordinate_if_applicable, q$rejection_rate, type = "b",
          col = cols[[as.character(threshold)]], pch = pchs[[as.character(threshold)]], lwd = 1.4)
    arrows(q$signal_coordinate_if_applicable, pmax(0, q$rejection_rate - 1.96 * q$MCSE),
           q$signal_coordinate_if_applicable, pmin(1, q$rejection_rate + 1.96 * q$MCSE),
           angle = 90, code = 3, length = 0.035, col = cols[[as.character(threshold)]])
  }
  legend("topright", paste0(c(2, 4, 8), " log(n)"), col = cols, pch = pchs,
         lty = 1, bty = "n")
}
open_pair("figure3_high_dimensional_depth", draw3, 6.8, 5.1)

captions <- c(
  "Figure 1. Full-tree versus leaf-only Beta-tree testing at the manuscript stopping threshold 4 log(n). Panel A shows power against the moment-matched Gaussian mixture, Panel B shows detection probability for the localized uniform-mixture alternative, and Panel C shows mean intersection-over-union conditional on rejection. Error bars in Panels A and B are pointwise 95% Monte Carlo intervals.",
  "",
  "Figure 2. Sensitivity to the minimum-node-size threshold c log(n), c in {2,4,8}. Panel A shows global-alternative power, Panel B reports total node counts with maximum depth D annotated, and Panel C reports localized IoU conditional on rejection. Solid-circle and dashed-triangle series distinguish full-tree and leaf-only testing.",
  "",
  "Figure 3. Targeted d=10 coordinate-depth experiment under sparse N_10(delta e_j,I_10) shifts with delta=0.20. Curves show rejection probability by signal coordinate for the three stopping thresholds; error bars are pointwise 95% Monte Carlo intervals.",
  "",
  "Table 1. Empirical size and Beta-tree complexity under N_2(0,I_2), by sample size, tested-node collection, and minimum-node-size threshold."
)
writeLines(captions, file.path(fig_dir, "figure_table_captions.txt"))
message("Wrote figures to ", fig_dir)
