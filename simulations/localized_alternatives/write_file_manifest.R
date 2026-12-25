# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
manifest <- file.path(project_dir, "results", "localized_alternatives", "file_manifest.txt")
dir.create(dirname(manifest), recursive = TRUE, showWarnings = FALSE)
if (!file.exists(manifest)) file.create(manifest)
roots <- c(
  file.path(project_dir, "simulations", "localized_alternatives"),
  file.path(project_dir, "results", "localized_alternatives"),
  file.path(project_dir, "figures", "localized_alternatives")
)
files <- sort(unique(unlist(lapply(roots, list.files, recursive = TRUE, full.names = TRUE))))
files <- files[file.info(files)$isdir %in% FALSE]
relative <- substring(normalizePath(files, winslash = "/"),
                      nchar(normalizePath(project_dir, winslash = "/")) + 2L)
writeLines(c(
  "Files created for the spatially localized alternative experiment",
  sprintf("Total: %d files", length(relative)), "", relative
), manifest)
message("Wrote manifest with ", length(relative), " files to ", manifest)
