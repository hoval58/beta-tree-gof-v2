# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
summary_dir <- file.path(paper_root, "results", "tree_sensitivity", "summaries", tag)
input_path <- file.path(summary_dir, "manuscript_ready_summary.md")
output_path <- file.path(summary_dir, "manuscript_ready_summary_v2.md")
aggregate_path <- file.path(summary_dir, paste0("aggregated_results_", tag, ".csv"))
if (!file.exists(input_path) || !file.exists(aggregate_path)) stop("Missing v1 summary inputs.")
if (file.exists(output_path)) stop("Refusing to overwrite v2 manuscript summary.")
text <- paste(readLines(input_path, warn = FALSE), collapse = "\n")
z <- read.csv(aggregate_path, stringsAsFactors = FALSE)

old_size <- paste0(
  "Empirical size across all n/variant/threshold combinations ranged from 0.020 to 0.059. ",
  "Global power across the full grid ranged from 0.068 to 0.989, and localized detection ranged from 0.090 to 0.986. ",
  "The threshold effects are not uniformly monotone, so 4 log(n) should be viewed as a reasonable resolution/multiplicity ",
  "compromise rather than an empirically optimized constant."
)
new_size <- paste0(
  "Empirical size across all n/variant/threshold combinations ranged from 0.020 to 0.059. At n=500, full-tree size ",
  "was 0.042--0.044 and leaf-only size was 0.049--0.059. At n=1000, full-tree size was 0.020--0.023 while leaf-only ",
  "size was 0.038--0.042. Thus the full procedure is materially more conservative at n=1000; power comparisons between ",
  "the two node collections should not be attributed solely to multiplicity. Global power across the full grid ranged ",
  "from 0.068 to 0.989, and localized detection ranged from 0.090 to 0.986. Threshold effects are not uniformly monotone, ",
  "so 4 log(n) is a resolution/multiplicity compromise rather than an empirically optimized constant."
)
text <- sub(old_size, new_size, text, fixed = TRUE)

old_default <- paste0(
  "Yes as a compromise, but not as a demonstrated optimum. It retains one more level than 8 log(n), uses about half as ",
  "many nodes as 2 log(n), and did not show a universal size, power, or localization disadvantage. The non-monotone power ",
  "patterns rule out claiming that any of the three constants is uniformly best."
)
new_default <- paste0(
  "Yes as a pragmatic compromise, but not as a demonstrated optimum. It retains one more level than 8 log(n), uses about ",
  "half as many nodes as 2 log(n), and did not show a universal power or localization disadvantage. Its full-tree empirical ",
  "size at n=1000 was conservative (0.020), so the evidence supports defensibility rather than optimality. The non-monotone ",
  "power patterns rule out claiming that any constant is uniformly best."
)
text <- sub(old_default, new_default, text, fixed = TRUE)

hd <- z[z$experiment == "hd_depth", ]
structure <- aggregate(cbind(mean_number_of_nodes, mean_number_of_leaves,
                             mean_maximum_depth, median_runtime_seconds) ~
                         threshold_multiplier + split_coordinates_used,
                       data = hd, FUN = mean)
structure <- structure[order(structure$threshold_multiplier), ]
fmt <- function(x) formatC(x, digits = 3L, format = "f")
body <- vapply(seq_len(nrow(structure)), function(i) paste0(
  "| ", fmt(structure$threshold_multiplier[[i]]), " | ",
  fmt(structure$mean_number_of_nodes[[i]]), " | ",
  fmt(structure$mean_number_of_leaves[[i]]), " | ",
  fmt(structure$mean_maximum_depth[[i]]), " | ",
  structure$split_coordinates_used[[i]], " | ",
  fmt(structure$median_runtime_seconds[[i]]), " |"
), character(1))
new_structure <- paste(c(
  "## d=10 tree structure", "",
  "| c | nodes | leaves | maximum depth | split coordinates | median seconds |",
  "| --- | --- | --- | --- | --- | --- |", body, "", "## Size and complexity table"
), collapse = "\n")
text <- sub("## d=10 tree structure[\\s\\S]*?## Size and complexity table",
            new_structure, text, perl = TRUE)
writeLines(strsplit(text, "\n", fixed = TRUE)[[1L]], output_path)
message("Wrote ", output_path)
