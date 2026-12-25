# SPDX-License-Identifier: AGPL-3.0-only
args_all <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[[1L]]))) else getwd()
paper_root <- normalizePath(file.path(script_dir, "..", ".."), mustWork = TRUE)
args <- commandArgs(trailingOnly = TRUE)
tag <- if (length(args)) args[[1L]] else "final_B1000"
out_path <- file.path(paper_root, "results", "tree_sensitivity",
                      "file_manifest_tree_sensitivity_v2.txt")
if (file.exists(out_path)) stop("Refusing to overwrite v2 manifest: ", out_path)
roots <- c(
  file.path(paper_root, "simulations", "tree_sensitivity"),
  file.path(paper_root, "results", "tree_sensitivity", "raw", tag),
  file.path(paper_root, "results", "tree_sensitivity", "summaries", tag),
  file.path(paper_root, "results", "tree_sensitivity", "validation"),
  file.path(paper_root, "figures", "tree_sensitivity", tag)
)
files <- sort(unique(unlist(lapply(roots[file.exists(roots)], function(root) {
  list.files(root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
}))))
files <- files[file.info(files)$isdir %in% FALSE]
root_text <- normalizePath(paper_root, winslash = "/")
relative <- substring(normalizePath(files, winslash = "/"), nchar(root_text) + 2L)
info <- file.info(files)
writeLines(c(
  paste0("Tree-sensitivity final file manifest: ", tag),
  paste0("Created: ", Sys.time()), paste0("Files listed: ", length(files)),
  "Format: relative_path | bytes | modified_time | md5",
  sprintf("%s | %d | %s | %s", relative, info$size,
          format(info$mtime, "%Y-%m-%d %H:%M:%S"), unname(tools::md5sum(files))),
  paste0("results/tree_sensitivity/file_manifest_tree_sensitivity_v2.txt | self | ",
         format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | not self-hashed")
), out_path)
message("Wrote ", out_path)
