# SPDX-License-Identifier: AGPL-3.0-only
command_args <- commandArgs(FALSE)
script_path <- sub("^--file=", "", grep("^--file=", command_args, value = TRUE)[1L])
script_dir <- dirname(normalizePath(script_path))
project_dir <- dirname(dirname(script_dir))

roots <- c(
  file.path(project_dir, "simulations", "gof_comparison"),
  file.path(project_dir, "results", "gof_comparison"),
  file.path(project_dir, "figures", "gof_comparison")
)
files <- unlist(lapply(roots[dir.exists(roots)], function(root) {
  list.files(root, recursive = TRUE, full.names = TRUE, all.files = TRUE,
             include.dirs = FALSE, no.. = TRUE)
}), use.names = FALSE)
relative <- substring(normalizePath(files, winslash = "/"), nchar(normalizePath(project_dir, winslash = "/")) + 2L)
manifest_path <- file.path(project_dir, "results", "gof_comparison", "file_manifest.txt")
manifest_relative <- substring(normalizePath(manifest_path, winslash = "/", mustWork = FALSE),
                               nchar(normalizePath(project_dir, winslash = "/")) + 2L)
relative <- sort(unique(c(relative, manifest_relative)))
writeLines(c(
  "Files created for the fully specified Gaussian-null GOF comparison",
  sprintf("Generated: %s", format(Sys.time(), tz = "America/Los_Angeles")),
  sprintf("File count: %d", length(relative)), "", relative
), manifest_path)
message("Wrote file manifest: ", manifest_path)
