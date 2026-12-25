# SPDX-License-Identifier: AGPL-3.0-only
# Source this file from the repository root or by an explicit path.
.beta_tree_loader_file <- tryCatch(sys.frame(1)$ofile, error = function(e) NULL)
.beta_tree_candidates <- c(
  file.path(getwd(), "R", "beta_tree_core.R"),
  if (!is.null(.beta_tree_loader_file) && nzchar(.beta_tree_loader_file))
    file.path(dirname(normalizePath(.beta_tree_loader_file, winslash = "/",
                                    mustWork = TRUE)), "beta_tree_core.R")
)
.beta_tree_core_file <- .beta_tree_candidates[file.exists(.beta_tree_candidates)][1L]
if (is.na(.beta_tree_core_file)) stop("Cannot locate R/beta_tree_core.R.")
source(.beta_tree_core_file, local = .GlobalEnv)
rm(.beta_tree_loader_file, .beta_tree_candidates, .beta_tree_core_file)
