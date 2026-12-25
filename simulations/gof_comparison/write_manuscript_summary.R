# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
.libPaths(c(file.path(script_dir, "library"), .libPaths()))

args <- commandArgs(TRUE)
run_label <- if (length(args) >= 1L) args[[1L]] else "final_B1000"
summary_dir <- file.path(project_dir, "results", "gof_comparison", "summaries", run_label)
aggregated <- readRDS(file.path(summary_dir, paste0("aggregated_", run_label, ".rds")))
size <- readRDS(file.path(summary_dir, paste0("empirical_size_", run_label, ".rds")))
runtime <- utils::read.csv(file.path(summary_dir, paste0("runtime_", run_label, ".csv")))
metadata <- readRDS(file.path(
  project_dir, "results", "gof_comparison", "raw", run_label,
  paste0("run_metadata_", run_label, ".rds")
))
calibration_metadata <- readRDS(file.path(
  project_dir, "results", "gof_comparison", "calibration", metadata$calibration_label,
  paste0("calibration_metadata_", metadata$calibration_label, ".rds")
))

markdown_table <- function(x, digits = 3L) {
  formatted <- x
  numeric_columns <- vapply(formatted, is.numeric, logical(1L))
  formatted[numeric_columns] <- lapply(formatted[numeric_columns], function(z) {
    ifelse(is.na(z), "NA", formatC(z, digits = digits, format = "f"))
  })
  c(
    paste0("| ", paste(names(formatted), collapse = " | "), " |"),
    paste0("| ", paste(rep("---", ncol(formatted)), collapse = " | "), " |"),
    apply(formatted, 1L, function(z) paste0("| ", paste(z, collapse = " | "), " |"))
  )
}

size_display <- size[c(
  "n", "method", "rejection_rate_alpha_05", "MCSE_alpha_05",
  "rejection_rate_alpha_10", "MCSE_alpha_10"
)]
names(size_display) <- c("n", "method", "size_.05", "MCSE_.05", "size_.10", "MCSE_.10")

power <- aggregated[aggregated$alternative != "null" & aggregated$alpha == 0.05, ]
family_average <- aggregate(
  rejection_rate ~ alternative + method, data = power, FUN = mean
)
family_configuration_counts <- aggregate(
  interaction(effect, n, drop = TRUE) ~ alternative,
  data = unique(power[c("alternative", "effect", "n")]), FUN = length
)
family_average <- family_average[order(
  match(family_average$alternative, c("location", "correlation", "heavy_tail", "multimodality")),
  match(family_average$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy"))
), ]

beta <- power[power$method == "Beta-tree", c(
  "alternative", "effect", "effect_label", "n", "rejection_rate", "MCSE"
)]
names(beta)[5:6] <- c("Beta_tree_power", "Beta_tree_MCSE")
competitors <- power[power$method != "Beta-tree", c(
  "alternative", "effect", "effect_label", "n", "method", "rejection_rate", "MCSE"
)]
contrasts <- merge(
  competitors, beta,
  by = c("alternative", "effect", "effect_label", "n"), all.x = TRUE
)
contrasts$difference_vs_Beta_tree <- contrasts$rejection_rate - contrasts$Beta_tree_power
competitor_advantages <- contrasts[order(-contrasts$difference_vs_Beta_tree), c(
  "alternative", "effect_label", "n", "method", "Beta_tree_power",
  "rejection_rate", "difference_vs_Beta_tree"
)]
beta_advantages <- contrasts[order(contrasts$difference_vs_Beta_tree), c(
  "alternative", "effect_label", "n", "method", "Beta_tree_power",
  "rejection_rate", "difference_vs_Beta_tree"
)]
competitor_advantages <- head(competitor_advantages[competitor_advantages$difference_vs_Beta_tree > 0, ], 8L)
beta_advantages <- head(beta_advantages[beta_advantages$difference_vs_Beta_tree < 0, ], 8L)

null_aggregated <- aggregated[aggregated$alternative == "null", ]
null_aggregated$standardized_deviation <- with(
  null_aggregated,
  ifelse(MCSE > 0, (rejection_rate - alpha) / MCSE, 0)
)
size_flags <- null_aggregated[abs(null_aggregated$standardized_deviation) > 2, c(
  "n", "alpha", "method", "rejection_rate", "MCSE", "standardized_deviation"
)]

runtime_display <- runtime[c("method", "n", "median_runtime_seconds")]
runtime_display <- runtime_display[order(
  match(runtime_display$method, c("Beta-tree", "Projection-CvM", "KSD", "Energy")),
  runtime_display$n
), ]

failures <- sum(aggregated$number_failed)
ksd_version <- as.character(utils::packageVersion("steinsampling"))
size_interpretation <- if (nrow(size_flags)) {
  c(
    "The following null estimates differ from nominal by more than two estimated Monte Carlo standard errors and should be considered when interpreting power:",
    "", markdown_table(size_flags)
  )
} else {
  "No empirical-size estimate differs from its nominal level by more than two estimated Monte Carlo standard errors."
}

lines <- c(
  "# Fully specified Gaussian-null GOF comparison", "",
  "## Design", "",
  paste0(
    "All methods test the same fully specified null, $H_0:F=N_2(0,I_2)$. No method estimates the mean or covariance from the observed sample. The study uses n = 250, 500, and 1000; alpha = 0.05 and 0.10; and ",
    metadata$B, " paired outer replicates per configuration. Each method receives the same reconstructed dataset for every alternative, effect, n, and replicate, using the original deterministic Beta-tree seeds. Existing Beta-tree results are imported from the earlier final simulation rather than recomputed."
  ), "",
  "The alternatives are: location shifts $N_2((delta,0)^T,I_2)$ with delta = 0.10, 0.20, 0.30, 0.40; correlation alternatives with rho = 0.10, 0.20, 0.30, 0.40; standardized bivariate t alternatives with degrees of freedom 30, 10, 5, 3 and covariance $I_2$; and symmetric moment-matched Gaussian mixtures with a = 0.25, 0.50, 0.70, 0.85. The Gaussian null is included as the reference point.", "",
  "## Implementations", "",
  "- **Beta-tree.** The unchanged repository implementation constructs the Beta-tree with weighted Bonferroni simultaneous intervals and applies its existing global rejection rule.", "",
  paste0("- **Projection-CvM.** The implementation follows the average-projection Cramer-von Mises construction for a specified multivariate distribution (Cui, 2002). In two dimensions it averages the ordinary one-sample CvM statistic of $Phi(u^T X)$ over 64 fixed, equally spaced unoriented directions $u=(cos(theta),sin(theta))$, $theta=k*pi/64$. Right-tail p-values use ", format(calibration_metadata$M, big.mark = ","), " independent $N_2(0,I_2)$ calibration datasets at each n, with the plus-one Monte Carlo correction. Directions and calibration are fixed across alternatives; no observed-data parameter is fitted."), "",
  paste0("- **KSD.** `steinsampling` ", ksd_version, " function `ksd_u_test` is used with exact standard-normal score $nabla log p_0(x)=-x$, a Gaussian RBF kernel, and the package's default squared median pairwise-distance bandwidth. The statistic is $nU_n$ (off-diagonal U-statistic). P-values use 1,000 centered-multinomial bootstrap draws and the plus-one right-tail correction. The bandwidth rule is identical in every configuration."), "",
  paste0("- **Energy.** The standard one-sample energy statistic is evaluated directly against the known $N_2(0,I_2)$ null: $n[2 n^{-1} sum_i E||X_i-Y||-E||Y-Y'||-2 n^{-2} sum_{i<j}||X_i-X_j||]$. Both null expectations are analytic (the first is the mean of a Rice distribution and $E||Y-Y'||=sqrt(pi)$), so there is no finite reference-sample noise and no centering or covariance standardization of X. Right-tail p-values use the same ", format(calibration_metadata$M, big.mark = ","), "-dataset parametric null-bank design as Projection-CvM."), "",
  "## Empirical type-I error", "", markdown_table(size_display), "", size_interpretation, "",
  "## Power", "",
  paste0("Mean empirical power over the available non-null configurations within each alternative family is shown below. Configuration counts by family are: ", paste(paste0(family_configuration_counts$alternative, " = ", family_configuration_counts[[2L]]), collapse = ", "), "."), "",
  markdown_table(family_average), "",
  "The largest observed competitor advantages over Beta-tree at alpha = 0.05 are:", "",
  markdown_table(competitor_advantages), "",
  "The largest observed Beta-tree advantages over an individual competitor at alpha = 0.05 are:", "",
  markdown_table(beta_advantages), "",
  "These are descriptive paired Monte Carlo comparisons. A difference in empirical power should not be read as universal dominance, and closely spaced curves are compatible with Monte Carlo variation.", "",
  "## Runtime", "",
  "Median per-dataset runtime under the null (seconds; alpha = 0.05 rows are used to avoid double-counting the shared competitor calculation):", "",
  markdown_table(runtime_display, digits = 4L), "",
  paste0("The final table contains ", failures, " recorded method failures across aggregated configurations. Failures, if any, remain in the raw results and are excluded from the successful-replicate denominator rather than silently discarded."), "",
  "## Limitations", "",
  "The comparison is limited to a bivariate, fully specified standard-normal null and four pre-specified alternative grids. Projection integration is approximated by 64 deterministic directions. Projection-CvM and Energy p-values have finite parametric-calibration error, and KSD p-values have finite bootstrap error. KSD's median bandwidth is a standard fixed rule but is not uniformly optimal over alternatives. Runtime comparisons depend on this R implementation and hardware. No localization comparison is made because the competitors do not return regions comparable to Beta-tree rectangles.", "",
  "## Figure and table captions", "",
  "**Main power figure (alpha = 0.05).** Empirical rejection probabilities for the fully specified null $N_2(0,I_2)$ under location shifts, correlation misspecification, standardized heavy-tailed alternatives, and moment-matched symmetric Gaussian mixtures. Curves compare Beta-tree, projection-averaged Cramer-von Mises, Kernel Stein Discrepancy, and energy-distance tests on the same simulated datasets. The horizontal dotted line marks the nominal level; each point is based on 1,000 outer replicates.", "",
  "**Supplementary power figure (alpha = 0.10).** Empirical rejection probabilities for the same fully specified Gaussian-null comparison at nominal level 0.10. Methods, alternatives, sample sizes, paired datasets, and plotting conventions are identical to the main figure.", "",
  "**Empirical-size table.** Empirical type-I error and Monte Carlo standard errors for four goodness-of-fit procedures under the fully specified $N_2(0,I_2)$ null, based on 1,000 paired replicates per sample size.", "",
  "## References for competitor definitions", "",
  "- Cui, H. (2002). A new test of goodness of fit for multivariate distributions. *Chinese Science Bulletin*, 47, 1305-1309. https://doi.org/10.1360/02ys9061", "",
  "- Liu, Q., Lee, J., and Jordan, M. (2016). A kernelized Stein discrepancy for goodness-of-fit tests. *Proceedings of ICML*. https://proceedings.mlr.press/v48/liub16.html", "",
  "- Szekely, G. J. and Rizzo, M. L. (2005). A new test for multivariate normality. *Journal of Multivariate Analysis*, 93, 58-80. https://doi.org/10.1016/j.jmva.2003.12.002"
)

output_path <- file.path(summary_dir, paste0("manuscript_summary_", run_label, ".md"))
writeLines(lines, output_path)
message("Wrote manuscript summary: ", output_path)
