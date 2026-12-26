#!/usr/bin/env Rscript
# SPDX-License-Identifier: AGPL-3.0-only
# Build table-data exports from saved summaries only. Does not launch runners.
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[[1L]] else "reproduced_results/paper_tables"
root <- normalizePath(getwd(), winslash = "/")
if (!grepl("^([A-Za-z]:|/)", out)) out <- file.path(root, out)
out <- normalizePath(out, winslash = "/", mustWork = FALSE)
if (file.exists(out)) stop("Refusing to overwrite an existing output directory: ", out)
if (!dir.create(out, recursive = TRUE, showWarnings = FALSE)) stop("Cannot create output directory: ", out)

read_csv <- function(path) {
  if (!file.exists(path)) stop("Required saved input is missing: ", path)
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
}
fmt_cell <- function(x) {
  if (is.numeric(x)) return(ifelse(is.na(x), "", formatC(x, digits = 3, format = "f")))
  ifelse(is.na(x), "", as.character(x))
}
write_one <- function(id, label, data, source) {
  csv_path <- file.path(out, paste0(id, ".csv"))
  tex_path <- file.path(out, paste0(id, ".tex"))
  utils::write.csv(data, csv_path, row.names = FALSE, na = "")
  heads <- names(data)
  lines <- c("% Generated from saved result summaries; see the CSV for full precision.",
             paste0("% Manuscript table label: ", label),
             paste0("% Saved source: ", source),
             paste0("\\begin{tabular}{", paste(rep("l", length(heads)), collapse = ""), "}"),
             paste(heads, collapse = " & "), "\\\\", "\\hline")
  for (i in seq_len(nrow(data))) {
    row <- vapply(data[i, , drop = FALSE], fmt_cell, character(1L))
    lines <- c(lines, paste(row, collapse = " & "), "\\\\")
  }
  lines <- c(lines, "\\end{tabular}")
  writeLines(lines, tex_path, useBytes = TRUE)
  data.frame(table_id = id, manuscript_label = label, source = source,
             csv = basename(csv_path), latex = basename(tex_path),
             rows = nrow(data), status = "generated_from_saved_summary",
             stringsAsFactors = FALSE)
}
same_num_na <- function(a, b, tol = 1e-12) {
  length(a) == length(b) && all((is.na(a) & is.na(b)) |
    (!is.na(a) & !is.na(b) & abs(a - b) <= tol))
}

outputs <- list()
size <- read_csv("results/gof_comparison/summaries/final_B1000/empirical_size_final_B1000.csv")
size05 <- size[, c("n", "method", "rejection_rate_alpha_05", "MCSE_alpha_05")]
names(size05) <- c("n", "method", "rate", "mcse")
size10 <- size[, c("n", "method", "rejection_rate_alpha_10", "MCSE_alpha_10")]
names(size10) <- c("n", "method", "rate", "mcse")
outputs[[1]] <- write_one("main_table_1", "tab:type1-global", size05,
  "results/gof_comparison/summaries/final_B1000/empirical_size_final_B1000.csv")
outputs[[2]] <- write_one("supp_table_S1", "tab:empirical_size_10", size10,
  "results/gof_comparison/summaries/final_B1000/empirical_size_final_B1000.csv")

loc <- read_csv("results/localized_alternatives/summaries/final_B1000/localized_summary_final_B1000.csv")
loc_out <- loc[, c("n", "epsilon", "A_xmin", "A_xmax", "A_ymin", "A_ymax", "number_of_replicates",
                   "number_rejections", "rejection_rate", "MCSE_rejection_rate",
                   "mean_precision_conditional_on_rejection", "SE_precision_conditional_on_rejection",
                   "mean_recall_conditional_on_rejection", "SE_recall_conditional_on_rejection",
                   "mean_IoU_conditional_on_rejection", "SE_IoU_conditional_on_rejection")]
outputs[[3]] <- write_one("main_table_2", "tab:localized-main", loc_out,
  "results/localized_alternatives/summaries/final_B1000/localized_summary_final_B1000.csv")
pr <- subset(loc_out, epsilon > 0)
outputs[[4]] <- write_one("supp_table_S2", "tab:precision_recall", pr,
  "results/localized_alternatives/summaries/final_B1000/localized_summary_final_B1000.csv")

mc <- read_csv("simulation_mc_sensitivity_corrected_alpha/results/aggregated_results_full_B1000.csv")
wide_mc <- reshape(mc[, c("condition", "m_over_n", "m", "empirical_rejection_probability", "mcse",
                          "binomial_ci_95_lower", "binomial_ci_95_upper", "median_runtime_seconds")],
                   idvar = c("m_over_n", "m"), timevar = "condition", direction = "wide")
names(wide_mc) <- make.names(names(wide_mc))
outputs[[5]] <- write_one("main_table_3", "tab:mc-sensitivity", wide_mc,
  "simulation_mc_sensitivity_corrected_alpha/results/aggregated_results_full_B1000.csv")
outputs[[6]] <- write_one("supp_table_S15", "tab:mc_sensitivity", mc,
  "simulation_mc_sensitivity_corrected_alpha/results/aggregated_results_full_B1000.csv")

region <- read_csv("results/localized_alternatives/summaries/region_size_B200/localized_summary_region_size_B200.csv")
outputs[[7]] <- write_one("supp_table_S3", "tab:region_size", region,
  "results/localized_alternatives/summaries/region_size_B200/localized_summary_region_size_B200.csv")
shrinking <- read_csv("results/localized_alternatives/summaries/local_sqrt_n_B1000/localized_summary_local_sqrt_n_B1000.csv")
outputs[[8]] <- write_one("supp_table_S4", "tab:shrinking_local", shrinking,
  "results/localized_alternatives/summaries/local_sqrt_n_B1000/localized_summary_local_sqrt_n_B1000.csv")

aggregate_saved_replicates <- function(raw, key_columns) {
  if (anyDuplicated(raw[c(key_columns, "replicate")])) stop("Duplicate replicate keys in saved raw input.")
  key <- do.call(paste, c(lapply(raw[key_columns], function(v) {
    z <- as.character(v); z[is.na(z)] <- "<NA>"; z
  }), sep = "|"))
  split_rows <- split(seq_len(nrow(raw)), key)
  do.call(rbind, lapply(split_rows, function(ix) {
    z <- raw[ix, , drop = FALSE]
    good <- !is.na(z$reject) & (is.na(z$error_message) | z$error_message == "")
    ok <- z[good, , drop = FALSE]
    p <- mean(ok$reject)
    rej <- ok[ok$reject, , drop = FALSE]
    ans <- z[1L, key_columns, drop = FALSE]
    ans$B <- nrow(z); ans$valid_replicates <- nrow(ok); ans$failures <- sum(!good)
    ans$rejection_rate <- p; ans$MCSE <- sqrt(p * (1 - p) / nrow(ok))
    ans$mean_runtime_seconds <- mean(ok$runtime_seconds)
    ans$median_runtime_seconds <- median(ok$runtime_seconds)
    node_name <- if ("number_of_nodes" %in% names(ok)) "number_of_nodes" else "number_of_tree_nodes"
    depth_name <- if ("maximum_depth" %in% names(ok)) "maximum_depth" else "maximum_tree_depth"
    ans$mean_nodes <- mean(ok[[node_name]]); ans$median_nodes <- median(ok[[node_name]])
    ans$mean_depth <- mean(ok[[depth_name]]); ans$median_depth <- median(ok[[depth_name]])
    ans$mean_leaves <- if ("number_of_leaves" %in% names(ok)) mean(ok$number_of_leaves) else NA_real_
    for (metric in c("precision", "recall", "IoU")) {
      # Some studies have no localization fields (for example dimension
      # sensitivity). Keep those summaries explicitly missing without emitting
      # a warning or accidentally treating the absent field as a zero.
      vals <- if (metric %in% names(rej)) rej[[metric]][!is.na(rej[[metric]])] else numeric()
      ans[[paste0("mean_", metric)]] <- if (length(vals)) mean(vals) else NA_real_
      ans[[paste0("se_", metric)]] <- if (length(vals) > 1L) stats::sd(vals) / sqrt(length(vals)) else NA_real_
    }
    ans
  }))
}

dimension_paths <- c(
  "results/dimension_orientation/raw/final_null_B1000/dimension_orientation_raw_final_null_B1000.csv",
  "results/dimension_orientation/raw/final_main_B1000/dimension_orientation_raw_final_main_B1000.csv",
  "results/dimension_orientation/raw/final_rotation_B1000/dimension_orientation_raw_final_rotation_B1000.csv",
  "results/dimension_orientation/raw/final_permutation_B1000/dimension_orientation_raw_final_permutation_B1000.csv")
dim_raw <- do.call(rbind, lapply(dimension_paths, read_csv))
dim_keys <- c("n", "d", "alpha", "delta", "experiment", "orientation", "signal_position",
              "signal_coordinate", "theta_if_applicable")
dim <- aggregate_saved_replicates(dim_raw, dim_keys)
dim_saved <- read_csv("results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv")
dim_key <- function(x) do.call(paste, c(lapply(x[dim_keys], function(v) {
  z <- as.character(v); z[is.na(z)] <- "<NA>"; z
}), sep = "|"))
dim_ix <- match(dim_key(dim), dim_key(dim_saved))
if (nrow(dim) != nrow(dim_saved) || anyNA(dim_ix) ||
    any(abs(dim$rejection_rate - dim_saved$rejection_rate[dim_ix]) > 1e-12) ||
    any(abs(dim$MCSE - dim_saved$MCSE[dim_ix]) > 1e-12) ||
    any(abs(dim$median_runtime_seconds - dim_saved$median_runtime[dim_ix]) > 1e-12) ||
    any(abs(dim$mean_runtime_seconds - dim_saved$mean_runtime[dim_ix]) > 1e-12) ||
    any(dim$median_nodes != dim_saved$median_tree_nodes[dim_ix]) ||
    any(dim$median_depth != dim_saved$median_maximum_tree_depth[dim_ix]))
  stop("Independent dimension/orientation raw recalculation disagrees with saved summary.")
dim_null <- subset(dim, experiment == "null")
outputs[[9]] <- write_one("supp_table_S5", "tab:dimension", dim_null,
  "results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv")
outputs[[10]] <- write_one("supp_table_S6", "tab:orientation", subset(dim, experiment == "orientation"),
  "results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv")
outputs[[11]] <- write_one("supp_table_S7", "tab:rotation", subset(dim, experiment == "rotation"),
  "results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv")
outputs[[12]] <- write_one("supp_table_S8", "tab:ordering", subset(dim, experiment == "ordering"),
  "results/dimension_orientation/summaries/final_B1000/power_runtime_summary.csv")
perm_pos <- subset(dim, experiment == "permutation")
perm_raw <- subset(dim_raw, experiment == "permutation")
perm_key_rows <- perm_raw[c("delta", "replicate", "signal_position")]
if (anyDuplicated(perm_key_rows)) stop("Duplicate coordinate-position row in paired permutation raw data.")
perm_key <- paste(perm_raw$delta, perm_raw$replicate, sep = "|")
perm_split <- split(seq_len(nrow(perm_raw)), perm_key)
if (!all(vapply(perm_split, length, integer(1L)) == 10L) ||
    !all(vapply(perm_split, function(ix) length(unique(perm_raw$seed[ix])) == 1L, logical(1L))) ||
    !all(vapply(perm_split, function(ix) setequal(perm_raw$signal_position[ix], paste0("position_", 1:10)), logical(1L))))
  stop("Paired permutation rows do not contain ten positions with a shared seed.")
perm_pair <- do.call(rbind, lapply(perm_split, function(ix) {
  z <- perm_raw[ix, , drop = FALSE]
  data.frame(delta = z$delta[[1L]], replicate = z$replicate[[1L]], seed = z$seed[[1L]],
    positions_completed = sum(!is.na(z$reject)), decision_changes = as.logical(diff(range(as.integer(z$reject), na.rm = TRUE))),
    stringsAsFactors = FALSE)
}))
perm_pair_summary <- do.call(rbind, lapply(split(perm_pair, perm_pair$delta), function(z) {
  p <- mean(z$decision_changes)
  data.frame(delta = z$delta[[1L]], B = nrow(z), complete_datasets = sum(z$positions_completed == 10L),
             proportion_decision_changes = p, MCSE_decision_changes = sqrt(p * (1 - p) / nrow(z)))
}))
saved_pair <- read_csv("results/dimension_orientation/summaries/final_B1000/permutation_paired_summary.csv")
if (nrow(saved_pair) != nrow(perm_pair_summary) ||
    any(abs(saved_pair$proportion_decision_changes - perm_pair_summary$proportion_decision_changes) > 1e-12) ||
    any(abs(saved_pair$MCSE_decision_changes - perm_pair_summary$MCSE_decision_changes) > 1e-12))
  stop("Independent paired-permutation recalculation disagrees with saved summary.")
perm_pair <- perm_pair_summary
outputs[[13]] <- write_one("supp_table_S9_positions", "tab:permutation", perm_pos,
  "results/dimension_orientation/summaries/final_B1000/permutation_position_summary.csv")
outputs[[14]] <- write_one("supp_table_S9_paired_changes", "tab:permutation", perm_pair,
  "results/dimension_orientation/summaries/final_B1000/permutation_paired_summary.csv")

tree_raw <- read_csv("results/tree_sensitivity/raw/final_B1000/tree_sensitivity_raw_final_B1000.csv")
tree_keys <- c("experiment", "null_distribution", "n", "d", "alpha", "tree_variant",
               "threshold_multiplier", "effect", "signal_coordinate_if_applicable")
tree <- aggregate_saved_replicates(tree_raw, tree_keys)
tree_saved <- read_csv("results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")
tree_key <- function(x) do.call(paste, c(lapply(x[tree_keys], function(v) {
  z <- as.character(v); z[is.na(z)] <- "<NA>"; z
}), sep = "|"))
tree_ix <- match(tree_key(tree), tree_key(tree_saved))
if (nrow(tree) != nrow(tree_saved) || anyNA(tree_ix) ||
    any(abs(tree$rejection_rate - tree_saved$rejection_rate[tree_ix]) > 1e-12) ||
    any(abs(tree$MCSE - tree_saved$MCSE[tree_ix]) > 1e-12) ||
    any(abs(tree$mean_runtime_seconds - tree_saved$mean_runtime_seconds[tree_ix]) > 1e-12) ||
    any(abs(tree$mean_nodes - tree_saved$mean_number_of_nodes[tree_ix]) > 1e-12) ||
    any(abs(tree$mean_leaves - tree_saved$mean_number_of_leaves[tree_ix]) > 1e-12) ||
    any(abs(tree$mean_depth - tree_saved$mean_maximum_depth[tree_ix]) > 1e-12) ||
    !same_num_na(tree$mean_precision, tree_saved$mean_precision_conditional_on_rejection[tree_ix]) ||
    !same_num_na(tree$mean_recall, tree_saved$mean_recall_conditional_on_rejection[tree_ix]) ||
    !same_num_na(tree$mean_IoU, tree_saved$mean_IoU_conditional_on_rejection[tree_ix]))
  stop("Independent tree sensitivity raw recalculation disagrees with saved summary.")
tree$mean_runtime_seconds <- tree$mean_runtime_seconds
tree$mean_number_of_nodes <- tree$mean_nodes
tree$mean_number_of_leaves <- tree$mean_leaves
tree$mean_maximum_depth <- tree$mean_depth
tree$mean_precision_conditional_on_rejection <- tree$mean_precision
tree$mean_recall_conditional_on_rejection <- tree$mean_recall
tree$mean_IoU_conditional_on_rejection <- tree$mean_IoU
outputs[[15]] <- write_one("supp_table_S10", "tab:tree_complexity", subset(tree, experiment == "null_size"),
  "results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")
outputs[[16]] <- write_one("supp_table_S11", "tab:tree_global_power", subset(tree, experiment == "global_multimodal"),
  "results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")
outputs[[17]] <- write_one("supp_table_S12", "tab:tree_local_power", subset(tree, experiment == "localized"),
  "results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")
outputs[[18]] <- write_one("supp_table_S13", "tab:tree_localization", subset(tree, experiment == "localized"),
  "results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")
outputs[[19]] <- write_one("supp_table_S14", "tab:tree_high_dimension", subset(tree, experiment == "hd_depth"),
  "results/tree_sensitivity/summaries/final_B1000/aggregated_results_final_B1000.csv")

mix <- read_csv("results/mixture_candidate_sensitivity/final_B1000/summary_results.csv")
outputs[[20]] <- write_one("supp_table_S16", "tab:candidate_sensitivity", mix,
  "results/mixture_candidate_sensitivity/final_B1000/summary_results.csv")
manifest <- do.call(rbind, outputs)
manifest <- rbind(manifest, data.frame(table_id = "main_table_4", manuscript_label = "tab:copula-scores",
  source = "real_data_example.R", csv = "", latex = "", rows = 0L,
  status = "not_generated_missing_saved_application_output", stringsAsFactors = FALSE))
utils::write.csv(manifest, file.path(out, "table_manifest.csv"), row.names = FALSE)
writeLines(c("Saved-result table exports. CSV values retain source precision.",
  "LaTeX files are generated data tables; they are not exact copies of manuscript formatting.",
  "Main Table 4 is not generated because no saved insurance application result exists.",
  "No simulation runner, refit, or calibration builder was called."), file.path(out, "README.txt"))
cat("Wrote saved-result table exports to ", out, "\n", sep = "")
