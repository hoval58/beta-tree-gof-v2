# SPDX-License-Identifier: AGPL-3.0-only
# code for the second example: Monte Carlo-based GOF

library(mvtnorm)
source("beta_tree_functions.R")

null_beta <- function(lower, upper, params) {
  alpha <- params[[1]]
  beta  <- params[[2]]
  
  # handle infinities (pmvnorm-style bounds)
  if (is.infinite(lower) && lower < 0) lower <- 0
  if (is.infinite(upper) && upper > 0) upper <- 1
  
  # clip to Beta support [0, 1]
  lower <- max(lower, 0)
  upper <- min(upper, 1)
  
  # empty interval => probability 0
  if (upper <= lower) return(0)
  
  pbeta(upper, shape1 = alpha, shape2 = beta) -
    pbeta(lower, shape1 = alpha, shape2 = beta)
}


beta_sampler<-function(n,params,seed=NULL){
  a1<-params[[1]]
  a2<-params[[2]]
  b1<-params[[3]]
  b2<-params[[4]]
  mu<-params[[5]]
  sigma<-params[[6]]
  set.seed(seed)
  eta <- rnorm(n, mean = mu, sd = sigma)
  rho <- tanh(eta)  # in (-1,1)
  
  # correlated normals with per-row rho
  z1 <- rnorm(n)
  z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(n)
  
  # uniforms then Beta marginals
  u1 <- pnorm(z1)
  u2 <- pnorm(z2)
  
  X<-cbind(
    qbeta(u1, shape1 = a1, shape2 = b1),
    qbeta(u2, shape1 = a2, shape2 = b2)
  )
  
  return (X)
  
}



#Power
n_rep <- 1000
cpt <- 0

for (i in 1:n_rep) {
  cat("Power - running iteration:", i, "\n")
  
  params <- c(5, 1, 10, 3, 0, 0.8)
  X <- beta_sampler(n = 2000, params, seed = i)
  
  params_null <- c(5, 1, 10, 3.8, 0, 0.8)
  
  res <- beta_tree_gof_mc_CI(
    beta_sampler,
    X,
    params_null,
    10000,
    seed = 100000 + i
  )
  
  if (res < 1) {
    cpt <- cpt + 1
  }
}

power_mc <- cpt / n_rep

# Type I error
n_rep <- 1000
cpt <- 0

for (i in 1:n_rep) {
  cat("Type I error - running iteration:", i, "\n")
  
  params <- c(5, 1, 10, 3, 0, 0.8)
  X <- beta_sampler(n = 2000, params, seed = i)
  
  params_null <- c(5, 1, 10, 3, 0, 0.8)
  
  res <- beta_tree_gof_mc_CI(
    beta_sampler,
    X,
    params_null,
    10000,
    seed = 100000 + i
  )
  
  if (res < 1) {
    cpt <- cpt + 1
  }
}

type_1_mc<- cpt / n_rep


