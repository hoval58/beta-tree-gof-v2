# SPDX-License-Identifier: AGPL-3.0-only

source("beta_tree_functions.R")

beta_tree_gof_local_deviations_minimal <- function(X, proba_content, params) {
  # X: n x d data matrix
  # proba_content: function(lower, upper, params) -> probability content under null
  # params: parameters for proba_content
  
  B <- BuildHist(X)
  d <- ncol(X)
  
  # Precompute null probs for every region in B
  probs <- numeric(nrow(B))
  for (i in seq_len(nrow(B))) {
    row <- B[i, ]
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d + 1):(2 * d)])
    
    # Replace NAs for probability computation
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <-  Inf
    
    probs[i] <- proba_content(lower, upper, params)
  }
  
  B <- cbind(B, prob = probs)
  
  # CI bounds from BuildHist: columns (2d+2) and (2d+3)
  lower_bounds <- as.numeric(B[, (2 * d + 2)])
  upper_bounds <- as.numeric(B[, (2 * d + 3)])
  theo_probs   <- as.numeric(B[, "prob"])
  
  tests <- (lower_bounds <= theo_probs) & (theo_probs <= upper_bounds)
  B <- cbind(B, test = tests)
  
  res <- sum(tests) / nrow(B)
  
  
  # Collect failing rectangles
  fail_idx <- which(!tests)
  
  if (length(fail_idx) == 0) {
    return(list(passed = TRUE, deviations = matrix(nrow = 0, ncol = 2 * d)))
  }
  
  failing_low <- as.matrix(B[fail_idx, 1:d, drop = FALSE])
  failing_up  <- as.matrix(B[fail_idx, (d + 1):(2 * d), drop = FALSE])
  
  # Use -Inf/Inf for containment comparisons too (safe if any NA exists)
  failing_low[is.na(failing_low)] <- -Inf
  failing_up[is.na(failing_up)]   <-  Inf
  
  failing_mat <- cbind(failing_low, failing_up)
  
  # Remove exact duplicates (optional but helpful)
  failing_mat <- unique(failing_mat)
  
  # ---- keep only minimal rectangles by inclusion ----
  # Rectangle i contains rectangle j iff:
  #   low_i <= low_j for all dims AND up_i >= up_j for all dims
  # i strictly contains j if additionally at least one dim is strict.
  m <- nrow(failing_mat)
  keep <- rep(TRUE, m)
  
  lows <- failing_mat[, 1:d, drop = FALSE]
  ups  <- failing_mat[, (d + 1):(2 * d), drop = FALSE]
  
  for (i in seq_len(m)) {
    if (!keep[i]) next
    
    contains_j <- rep(FALSE, m)
    
    for (j in seq_len(m)) {
      if (j == i) next
      
      nonstrict <- all(lows[i, ] <= lows[j, ]) && all(ups[i, ] >= ups[j, ])
      if (!nonstrict) next
      
      strict <- any(lows[i, ] < lows[j, ]) || any(ups[i, ] > ups[j, ])
      if (strict) {
        contains_j[j] <- TRUE
      }
    }
    
    # If i strictly contains ANY other failing rectangle, it's not minimal -> drop it
    if (any(contains_j)) keep[i] <- FALSE
  }
  
  minimal_failing_mat <- failing_mat[keep, , drop = FALSE]
  # -----------------------------------------------
  
  final_res <- list(
    passed     = (res == 1),
    deviations = minimal_failing_mat
  )
  return(final_res)
}




PlotHist <- function(X, B, nsample = 10000,
                     show_splits = TRUE,
                     split_linetype = "solid",
                     split_size = 0.4,
                     show_parent_outlines = TRUE,
                     ...) {
  
  n <- nrow(X)
  d <- ncol(X)
  if (d != 2) stop("PlotHist currently supports d = 2.")
  
  tree   <- attr(B, "kdtree")
  xrange <- attr(B, "xrange")
  if (is.null(xrange)) xrange <- apply(X, 2, range, na.rm = TRUE)
  
  # store ORIGINAL bounds (with NA)
  boundary <- data.frame(
    xmin = B[,1], ymin = B[,2],
    xmax = B[,3], ymax = B[,4],
    nobs = B[,8],
    mass = B[,5]
  )
  
  # which rectangles are truly bounded (no NA bounds)
  boundary$bounded <- !(is.na(boundary$xmin) | is.na(boundary$xmax) |
                          is.na(boundary$ymin) | is.na(boundary$ymax))
  
  # leaves under your stop rule
  boundary$is_leaf <- boundary$nobs < (4 * log(n))
  
  # We'll make a plotting copy where NA bounds are replaced by xrange
  boundary_plot <- boundary
  boundary_plot$xmin[is.na(boundary_plot$xmin)] <- xrange[1, 1]
  boundary_plot$xmax[is.na(boundary_plot$xmax)] <- xrange[2, 1]
  boundary_plot$ymin[is.na(boundary_plot$ymin)] <- xrange[1, 2]
  boundary_plot$ymax[is.na(boundary_plot$ymax)] <- xrange[2, 2]
  
  # density only makes sense for bounded rectangles (finite area)
  boundary_plot$area <- (boundary_plot$xmax - boundary_plot$xmin) *
    (boundary_plot$ymax - boundary_plot$ymin)
  boundary_plot$density <- boundary_plot$mass / boundary_plot$area
  
  # fill set: bounded leaves only
  boundary_leaf_fill <- boundary_plot[boundary_plot$is_leaf & boundary_plot$bounded, , drop = FALSE]
  
  # outline set: optional, bounded non-leaves only (no fake boxed unbounded nodes)
  boundary_parent_outline <- boundary_plot[(!boundary_plot$is_leaf) & boundary_plot$bounded, , drop = FALSE]
  
  # points subsample
  if (n > nsample) {
    x_small <- X[sample.int(n, nsample, replace = FALSE), , drop = FALSE]
  } else {
    x_small <- X
  }
  
  params <- list(...)
  if (is.null(params$low))  low  <- "#f7fbff" else low  <- params$low
  if (is.null(params$mid))  mid  <- "#6baed6" else mid  <- params$mid
  if (is.null(params$high)) high <- "#08306b" else high <- params$high
  
  g <- ggplot2::ggplot()
  
  # parent outlines (bounded only)
  if (show_parent_outlines && nrow(boundary_parent_outline) > 0) {
    g <- g + ggplot2::geom_rect(
      data = boundary_parent_outline,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = NA,
      color = "black",
      linewidth = 0.35
    )
  }
  
  # fill bounded leaves with DENSITY
  g <- g +
    ggplot2::geom_rect(
      data = boundary_leaf_fill,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = density),
      color = "black"
    ) +
    ggplot2::scale_fill_gradient2(
      low = low, mid = mid, high = high,
      midpoint = stats::median(boundary_leaf_fill$density, na.rm = TRUE),
      name = "Density",
      # --- NEW: make the colorbar taller so tick labels have more space ---
      guide = ggplot2::guide_colorbar(
        barheight = grid::unit(6, "cm"),   # increase/decrease as you like
        barwidth  = grid::unit(0.5, "cm")
      )
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = x_small[,1], y = x_small[,2]),
      size = 0.4,
      alpha = n^(-0.25)
    ) +
    ggplot2::xlab("x") + ggplot2::ylab("y") +
    # --- NEW: only shrink legend title/text; keep plot text size the same ---
    ggplot2::theme(
      text = ggplot2::element_text(size = 18),
      legend.title = ggplot2::element_text(size = 10),
      legend.text  = ggplot2::element_text(size = 9)
    )
  
  # split lines (unchanged)
  if (show_splits) {
    if (is.null(tree)) stop("Missing attr(B,'kdtree'). Use your patched BuildHist().")
    
    bound_or_range <- function(v, j, which_end) {
      if (is.na(v)) {
        if (which_end == "low") return(xrange[1, j])
        if (which_end == "up")  return(xrange[2, j])
      }
      v
    }
    
    collect_splits <- function(node) {
      if (isTRUE(node$leaf)) return(NULL)
      
      depth <- node$depth
      p     <- (depth %% 2) + 1
      split_val <- node$leftchild$up[p]
      
      low1 <- bound_or_range(node$low[1], 1, "low")
      up1  <- bound_or_range(node$up[1],  1, "up")
      low2 <- bound_or_range(node$low[2], 2, "low")
      up2  <- bound_or_range(node$up[2],  2, "up")
      
      seg <- if (p == 1) {
        data.frame(x = split_val, y = low2, xend = split_val, yend = up2)
      } else {
        data.frame(x = low1, y = split_val, xend = up1, yend = split_val)
      }
      
      rbind(seg, collect_splits(node$leftchild), collect_splits(node$rightchild))
    }
    
    splits <- collect_splits(tree)
    if (!is.null(splits) && nrow(splits) > 0) {
      g <- g + ggplot2::geom_segment(
        data = splits,
        ggplot2::aes(x = x, y = y, xend = xend, yend = yend),
        inherit.aes = FALSE,
        linetype = split_linetype,
        linewidth = split_size
      )
    }
  }
  
  g
}

PlotHist_with_min_fail <- function(X, B, min_fail_mat,
                                   outline_color = "red",
                                   outline_size = 1.1,
                                   outline_linetype = "solid",
                                   legend_label = "Significant region",
                                   legend_text_size = 10,
                                   legend_key_height = 0.35,  # in "lines"
                                   legend_key_width  = 0.9,   # in "lines"
                                   ...) {
  d <- ncol(X)
  if (d != 2) stop("This overlay helper currently supports d = 2.")
  
  p <- PlotHist(X, B, ...)
  
  if (is.null(min_fail_mat) || nrow(min_fail_mat) == 0) return(p)
  
  xrange <- attr(B, "xrange")
  if (is.null(xrange)) xrange <- apply(X, 2, range, na.rm = TRUE)
  xlim <- c(xrange[1,1], xrange[2,1])
  ylim <- c(xrange[1,2], xrange[2,2])
  
  dev <- as.data.frame(as.matrix(min_fail_mat))
  colnames(dev) <- c("xmin", "ymin", "xmax", "ymax")
  dev$xmin <- as.numeric(dev$xmin); dev$ymin <- as.numeric(dev$ymin)
  dev$xmax <- as.numeric(dev$xmax); dev$ymax <- as.numeric(dev$ymax)
  
  dev$xmin[is.na(dev$xmin)] <- -Inf
  dev$ymin[is.na(dev$ymin)] <- -Inf
  dev$xmax[is.na(dev$xmax)] <-  Inf
  dev$ymax[is.na(dev$ymax)] <-  Inf
  
  is_fin <- function(z) is.finite(z)
  
  segs <- data.frame(x=numeric(0), y=numeric(0), xend=numeric(0), yend=numeric(0))
  
  add_seg <- function(x, y, xend, yend) {
    if (any(!is.finite(c(x, y, xend, yend)))) return()
    if (x == xend && y == yend) return()
    segs <<- rbind(segs, data.frame(x=x, y=y, xend=xend, yend=yend))
  }
  
  for (i in seq_len(nrow(dev))) {
    xmin <- dev$xmin[i]; xmax <- dev$xmax[i]
    ymin <- dev$ymin[i]; ymax <- dev$ymax[i]
    
    if (is_fin(xmin)) {
      y0 <- if (is_fin(ymin)) ymin else ylim[1]
      y1 <- if (is_fin(ymax)) ymax else ylim[2]
      add_seg(xmin, y0, xmin, y1)
    }
    if (is_fin(xmax)) {
      y0 <- if (is_fin(ymin)) ymin else ylim[1]
      y1 <- if (is_fin(ymax)) ymax else ylim[2]
      add_seg(xmax, y0, xmax, y1)
    }
    
    if (is_fin(ymin)) {
      x0 <- if (is_fin(xmin)) xmin else xlim[1]
      x1 <- if (is_fin(xmax)) xmax else xlim[2]
      add_seg(x0, ymin, x1, ymin)
    }
    if (is_fin(ymax)) {
      x0 <- if (is_fin(xmin)) xmin else xlim[1]
      x1 <- if (is_fin(xmax)) xmax else xlim[2]
      add_seg(x0, ymax, x1, ymax)
    }
  }
  
  if (nrow(segs) == 0) return(p)
  
  segs$status <- legend_label
  
  p +
    ggplot2::geom_segment(
      data = segs,
      ggplot2::aes(x = x, y = y, xend = xend, yend = yend, color = status),
      inherit.aes = FALSE,
      linewidth = outline_size,
      linetype = outline_linetype
    ) +
    ggplot2::scale_color_manual(
      name = NULL,
      values = setNames(outline_color, legend_label)
    ) +
    ggplot2::guides(
      color = ggplot2::guide_legend(
        override.aes = list(linewidth = outline_size, linetype = outline_linetype)
      )
    ) +
    ggplot2::theme(
      legend.text = ggplot2::element_text(size = legend_text_size),
      legend.key.height = grid::unit(legend_key_height, "lines"),
      legend.key.width  = grid::unit(legend_key_width,  "lines"),
      legend.spacing.y  = grid::unit(0.1, "lines"),
      legend.margin     = ggplot2::margin(2, 2, 2, 2)
    )
}



set.seed(5)  
mean = c(5,5)
var =  matrix(c(1, 0.5, 0.5, 1), 2, 2)
X <- rmvnorm(n = 1500, mean = mean, sigma = var)

B<-BuildHist(X)

null_mu<-c(5,5.15)
null_var<-matrix(c(1, 0.5, 0.5, 1), 2, 2)
mean=null_mu
var=null_var
params=list(mean,var)



# Get minimal failing rectangles
out <- beta_tree_gof_local_deviations_minimal(X, null_norm, params)

# Plot beta tree + failing contours
p <- PlotHist_with_min_fail(X, B, out$deviations,
                            outline_color = "red",
                            outline_size = 1.0)


