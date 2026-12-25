# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))
roots <- c(
  file.path(project_dir, "simulations", "dimension_orientation"),
  file.path(project_dir, "results", "dimension_orientation"),
  file.path(project_dir, "figures", "dimension_orientation")
)
files <- unlist(lapply(roots, function(root) {
  if (!dir.exists(root)) return(character())
  list.files(root, recursive = TRUE, full.names = TRUE, all.files = FALSE)
}), use.names = FALSE)
files <- files[!dir.exists(files)]
manifest_path <- file.path(project_dir, "results", "dimension_orientation", "file_manifest.txt")
files <- setdiff(normalizePath(files, winslash = "/", mustWork = FALSE),
                 normalizePath(manifest_path, winslash = "/", mustWork = FALSE))
relative <- substring(files, nchar(normalizePath(project_dir, winslash = "/")) + 2L)
relative <- sort(relative)
writeLines(c(
  "Beta-tree dimension/orientation study file manifest",
  paste0("Generated: ", format(Sys.time())),
  paste0("Files (excluding this manifest): ", length(relative)), "", relative
), manifest_path)
message("Manifest written to: ", normalizePath(manifest_path))
