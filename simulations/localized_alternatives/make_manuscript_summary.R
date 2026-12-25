# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
source(file.path(script_dir, "config.R"))
args <- commandArgs(TRUE)
main_label <- if (length(args) >= 1L) args[[1L]] else "final_B1000"
region_label <- if (length(args) >= 2L) args[[2L]] else NA_character_
local_label <- if (length(args) >= 3L) args[[3L]] else NA_character_
read_summary <- function(label) readRDS(file.path(
  project_dir, "results", "localized_alternatives", "summaries", label,
  paste0("localized_summary_", label, ".rds")
))
main <- read_summary(main_label)
output_dir <- file.path(project_dir, "results", "localized_alternatives", "summaries", main_label)
metadata <- readRDS(file.path(project_dir, "results", "localized_alternatives", "raw", main_label,
                              paste0("run_metadata_", main_label, ".rds")))

lines <- c(
  "# Spatially localized alternatives: manuscript-ready simulation summary", "",
  "## Design", "",
  paste0("The fully specified null was Uniform([0,1]^2). Under the alternative, ",
         "F_{epsilon,A} = (1-epsilon) Uniform([0,1]^2) + epsilon Uniform(A). ",
         "Equivalently, its density is 1-epsilon outside A and ",
         "1-epsilon+epsilon/area(A) inside A. Thus its total probability in A is ",
         "(1-epsilon) area(A)+epsilon."), "",
  paste0("The primary affected set was A_medium = [0.65,0.85] x [0.65,0.85], ",
         "with area 0.04. The optional comparable sets were A_large = ",
         "[0.55,0.95] x [0.55,0.95] (area 0.16) and A_small = ",
         "[0.70,0.80] x [0.70,0.80] (area 0.01)."), "",
  sprintf(paste0("The main experiment used n = 250, 500, 1000; epsilon = ",
                 "0, 0.01, 0.02, 0.04, 0.06, 0.08, 0.10; alpha = 0.05; ",
                 "and %d Monte Carlo replicates per configuration."), metadata$B), "",
  paste0("Detection is the unconditional rejection rate. Precision, recall, and IoU below are ",
         "means conditional on rejection, using the union of the minimal significant ",
         "Beta-tree rectangles. Non-rejections remain in the raw output and receive ",
         "unconditional IoU zero."), "",
  "## Main detection and localization results", "",
  "| n | epsilon | rejection (MCSE) | precision | recall | IoU | mean area(Ahat) |",
  "|---:|---:|---:|---:|---:|---:|---:|"
)
for (i in seq_len(nrow(main))) {
  z <- main[i, ]
  formatter <- function(value) if (is.na(value)) "NA" else sprintf("%.3f", value)
  lines <- c(lines, sprintf(
    "| %d | %.2f | %.3f (%.3f) | %s | %s | %s | %s |",
    z$n, z$epsilon, z$rejection_rate, z$MCSE_rejection_rate,
    formatter(z$mean_precision_conditional_on_rejection),
    formatter(z$mean_recall_conditional_on_rejection),
    formatter(z$mean_IoU_conditional_on_rejection),
    formatter(z$mean_area_Ahat_conditional_on_rejection)
  ))
}
lines <- c(lines, "",
  paste0("Detection increased strongly with epsilon and n. At epsilon=0.06, rejection ",
         "rates were 0.213, 0.402, and 0.859 for n=250, 500, and 1000; at epsilon=0.10 ",
         "they were 0.628, 0.914, and 0.999. Null rejection estimates ranged from 0.026 ",
         "to 0.040. Conditional localization was much less monotone than detection: the ",
         "largest conditional mean IoU in the main grid was 0.167. This distinction is ",
         "importantâ€”the procedure can detect concentrated excess mass reliably before its ",
         "minimal significant rectangles closely recover the affected set."))

if (!is.na(region_label) && nzchar(region_label)) {
  region <- read_summary(region_label)
  central <- region[region$n == 500 & region$epsilon %in% c(0.04, 0.08, 0.10), ]
  lines <- c(lines, "", "## Region-size sensitivity", "",
             "At n=500, the compact results were:", "",
             "| region | area | epsilon | rejection | conditional IoU |",
             "|:---|---:|---:|---:|---:|")
  for (i in seq_len(nrow(central))) lines <- c(lines, sprintf(
    "| %s | %.2f | %.2f | %.3f | %s |", central$region_label[i], central$area_A[i],
    central$epsilon[i], central$rejection_rate[i],
    ifelse(is.na(central$mean_IoU_conditional_on_rejection[i]), "NA",
           sprintf("%.3f", central$mean_IoU_conditional_on_rejection[i]))
  ))
  lines <- c(lines, "",
    paste0("At fixed mixture weight, the smaller region was generally easier to detect ",
           "because the same injected mass produced a larger density increase. This did not ",
           "translate into uniformly better set recovery: at n=500 and epsilon=0.08, rejection ",
           "rose from 0.590 for the large region to 0.930 for the small region, whereas ",
           "conditional mean IoU fell from 0.406 to 0.198."))
}

if (!is.na(local_label) && nzchar(local_label)) {
  local <- read_summary(local_label)
  lines <- c(lines, "", "## Local n^{-1/2} sensitivity", "",
             "Here epsilon_n = c/sqrt(n) for the medium rectangle.", "",
             "| n | c | epsilon_n | rejection (MCSE) |",
             "|---:|---:|---:|---:|")
  for (i in seq_len(nrow(local))) lines <- c(lines, sprintf(
    "| %d | %.1f | %.5f | %.3f (%.3f) |", local$n[i], local$c[i], local$epsilon[i],
    local$rejection_rate[i], local$MCSE_rejection_rate[i]
  ))
  lines <- c(lines, "",
    paste0("The c grid spans nearly null behavior through saturation: c=0.5 gave rejection ",
           "rates 0.063--0.086, c=1 gave 0.207--0.244, c=2 gave 0.812--0.890, and c=3 ",
           "gave 0.996--1.000. Thus c=3 is too strong for fine power comparisons but is ",
           "retained as a documented high-power endpoint."))
}

lines <- c(lines, "", "## Limitations", "",
  paste0("Localization is constrained to the data-adaptive Beta-tree rectangles and to the ",
         "paper's minimal-significance rule; it is not an estimator optimized directly for ",
         "set recovery. Conditional localization summaries can be unstable in configurations ",
         "with few rejections, especially at epsilon=0 or very weak departures. The injected ",
         "component adds mass throughout A but also reduces density outside A, so the distributional ",
         "departure is not supported only on A even though A is the known excess-mass region."), "",
  "## Figure captions", "",
  paste0("**Figure 1 (detection power).** Empirical rejection probability of the Beta-tree ",
         "goodness-of-fit test under F_{epsilon,A}, with A=[0.65,0.85]^2 and nominal ",
         "alpha=0.05. Panels show sample sizes; vertical bars are pointwise +/-1.96 Monte ",
         "Carlo standard errors, and the dashed line marks alpha=0.05."), "",
  paste0("**Figure 2 (localization accuracy).** Conditional mean precision and recall for the ",
         "union of minimal significant Beta-tree rectangles. Metrics are summarized only among ",
         "replicates in which the global Beta-tree test rejects."), "",
  paste0("**Figure 3 (example localizations).** Observed samples and minimal significant ",
         "Beta-tree rectangles for weak, moderate, and strong localized departures at n=500. ",
         "The blue dashed boundary is the true excess-mass rectangle and red boundaries are ",
         "minimal significant rectangles. Within each pre-specified epsilon setting, the shown ",
         "replicate has IoU closest to the median among rejecting runs."), ""
)
writeLines(lines, file.path(output_dir, "manuscript_ready_summary.md"))
message("Wrote manuscript-ready summary to ", output_dir)
