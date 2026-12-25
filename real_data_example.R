# SPDX-License-Identifier: AGPL-3.0-only
library(gsl)
library(copula)
library(mvtnorm)


source("beta_tree_functions.R")
source("plotting_toy_example.R")



data(loss, package = "copula")

# Keep just the two main variables
X <- loss[, c("loss", "alae")]

# Keep only uncensored observations
X_unc <- subset(loss, censored == 0, select = c(loss, alae))


#transform to pseudo-observations

pseudo_obs <- function(X, ties.method = "average", denominator = c("n+1", "n")) {
  X <- as.matrix(X)
  storage.mode(X) <- "double"
  
  denominator <- match.arg(denominator)
  n <- nrow(X)
  d <- ncol(X)
  denom <- if (denominator == "n+1") n + 1 else n
  
  U <- vapply(
    seq_len(d),
    function(j) rank(X[, j], ties.method = ties.method) / denom,
    numeric(n)
  )
  
  U <- matrix(U, nrow = n, ncol = d)
  colnames(U) <- colnames(X)
  rownames(U) <- rownames(X)
  U
}

loss_unc <- subset(loss, censored == 0, select = c(loss, alae))
U <- pseudo_obs(loss_unc)

#probability content under the null

sanitize_copula_bounds <- function(lower, upper) {
  lower <- as.numeric(lower)
  upper <- as.numeric(upper)
  
  if (length(lower) != length(upper)) {
    stop("lower and upper must have the same length.")
  }
  
  # The beta tree uses -Inf / Inf for unbounded sides, for copulas the support is [0,1]^d
  lower[is.na(lower)] <- -Inf
  upper[is.na(upper)] <-  Inf
  
  lower[is.infinite(lower) & lower < 0] <- 0
  upper[is.infinite(upper) & upper > 0] <- 1
  
  # clip to [0,1]
  lower <- pmax(lower, 0)
  upper <- pmin(upper, 1)
  
  list(lower = lower, upper = upper)
}

copula_box_prob <- function(lower, upper, copula_cdf, params = NULL) {
  b <- sanitize_copula_bounds(lower, upper)
  lower <- b$lower
  upper <- b$upper
  d <- length(lower)
  
  
  if (any(lower >= upper)) return(0)
  
  # all 2^d corners
  corners01 <- as.matrix(expand.grid(rep(list(c(0, 1)), d)))
  
  # inclusion-exclusion sign
  signs <- (-1)^(d - rowSums(corners01))
  
  vals <- numeric(nrow(corners01))
  for (i in seq_len(nrow(corners01))) {
    z <- ifelse(corners01[i, ] == 1, upper, lower)
    vals[i] <- copula_cdf(z, params)
  }
  
  out <- sum(signs * vals)
  
  # numerical cleanup
  out <- max(min(out, 1), 0)
  out
}

#copula CDFs

gumbel_cdf <- function(u, params) {
  theta <- params$theta
  u <- as.numeric(u)
  
  if (theta < 1) stop("For a Gumbel copula, theta must be >= 1.")
  if (any(u <= 0)) return(0)
  if (any(u > 1)) stop("u must lie in [0,1]^d.")
  
  exp(-(sum((-log(u))^theta))^(1 / theta))
}

null_gumbel_box <- function(lower, upper, params) {
  copula_box_prob(lower, upper, copula_cdf = gumbel_cdf, params = params)
}

clayton_cdf <- function(u, params) {
  theta <- params$theta
  u <- as.numeric(u)
  d <- length(u)
  
  if (theta == 0) return(prod(u))
  if (theta <= -1 / (d - 1)) {
    stop("For a d-dimensional Clayton copula, theta must be > -1/(d-1).")
  }
  if (any(u <= 0)) return(0)
  if (any(u > 1)) stop("u must lie in [0,1]^d.")
  
  val <- sum(u^(-theta)) - d + 1
  max(val, 0)^(-1 / theta)
}

null_clayton_box <- function(lower, upper, params) {
  copula_box_prob(lower, upper, copula_cdf = clayton_cdf, params = params)
}

frank_cdf <- function(u, params) {
  theta <- params$theta
  u <- as.numeric(u)
  d <- length(u)
  
  if (abs(theta) < 1e-12) return(prod(u))
  if (any(u < 0 | u > 1)) stop("u must lie in [0,1]^d.")
  
  num <- prod(exp(-theta * u) - 1)
  den <- (exp(-theta) - 1)^(d - 1)
  
  val <- -log1p(num / den) / theta
  as.numeric(val)
}

null_frank_box <- function(lower, upper, params) {
  copula_box_prob(lower, upper, copula_cdf = frank_cdf, params = params)
}


params_clayton <- list(theta = 0.939)
params_frank   <- list(theta = 3.143)
params_gumbel  <- list(theta = 1 / (1 - 0.319))


# run the Beta-tree GOF on the pseudo-observations

gumbel_score <- beta_tree_gof(U, null_gumbel_box, params_gumbel)
frank_score <- beta_tree_gof(U, null_frank_box, params_frank)
clayton_score <- beta_tree_gof(U, null_clayton_box, params_clayton)

cat("Gumbel score: ", gumbel_score,"\n")
cat("Frank score: ", frank_score,"\n")
cat("Clayton score: ", clayton_score,"\n")

beta_tree_gof_local_deviations_minimal_copula <- function(
    X, proba_content, params, verbose = TRUE
) {
  # X: n x d matrix of pseudo-observations in (0,1)^d
  # proba_content: function(lower, upper, params) -> probability content under null
  # params: parameters for proba_content
  
  B <- BuildHist(X)
  d <- ncol(X)
  
  # Compute null probabilities for every region
  probs <- numeric(nrow(B))
  for (i in seq_len(nrow(B))) {
    row <- B[i, ]
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d + 1):(2 * d)])
    
    # For copula support [0,1]^d
    lower[is.na(lower)] <- 0
    upper[is.na(upper)] <- 1
    
    lower <- pmax(lower, 0)
    upper <- pmin(upper, 1)
    
    # empty box
    if (any(lower >= upper)) {
      probs[i] <- 0
    } else {
      probs[i] <- proba_content(lower, upper, params)
    }
  }
  
  B <- cbind(B, prob = probs)
  
  # CI bounds from BuildHist
  lower_bounds <- as.numeric(B[, (2 * d + 2)])
  upper_bounds <- as.numeric(B[, (2 * d + 3)])
  theo_probs   <- as.numeric(B[, "prob"])
  
  tests <- (lower_bounds <= theo_probs) & (theo_probs <= upper_bounds)
  
  pass_rate <- mean(tests)
  
  if (verbose) {
    cat("Score:", pass_rate, "\n")
  }
  
  fail_idx <- which(!tests)
  
  # If everything passes
  if (length(fail_idx) == 0) {
    return(list(
      passed = TRUE,
      pass_rate = pass_rate,
      minimal_failing_matrix = matrix(nrow = 0, ncol = 2 * d)
    ))
  }
  
  # Collect failing rectangles
  failing_low <- as.matrix(B[fail_idx, 1:d, drop = FALSE])
  failing_up  <- as.matrix(B[fail_idx, (d + 1):(2 * d), drop = FALSE])
  
  # For copula support [0,1]^d
  failing_low[is.na(failing_low)] <- 0
  failing_up[is.na(failing_up)]   <- 1
  
  failing_mat <- cbind(failing_low, failing_up)
  
  # Remove duplicates
  failing_mat <- unique(failing_mat)
  
  # Keep only minimal rectangles by inclusion
  m <- nrow(failing_mat)
  keep <- rep(TRUE, m)
  
  lows <- failing_mat[, 1:d, drop = FALSE]
  ups  <- failing_mat[, (d + 1):(2 * d), drop = FALSE]
  
  for (i in seq_len(m)) {
    if (!keep[i]) next
    
    for (j in seq_len(m)) {
      if (j == i) next
      
      nonstrict <- all(lows[i, ] <= lows[j, ]) && all(ups[i, ] >= ups[j, ])
      strict <- nonstrict && (any(lows[i, ] < lows[j, ]) || any(ups[i, ] > ups[j, ]))
      
      # if i strictly contains j, then i is not minimal
      if (strict) {
        keep[i] <- FALSE
        break
      }
    }
  }
  
  minimal_failing_mat <- failing_mat[keep, , drop = FALSE]
  
  return(list(
    passed = FALSE,
    pass_rate = pass_rate,
    minimal_failing_matrix = minimal_failing_mat
  ))
}



# Plot beta tree + overlay failing contours
B<-BuildHist(U)
out <- beta_tree_gof_local_deviations_minimal_copula(
  U,
  proba_content = null_clayton_box,
  params = params_clayton
)
p <- PlotHist_with_min_fail(U, B, out$minimal_failing_matrix,
                            outline_color = "red",
                            outline_size = 1.0)

print(p)




