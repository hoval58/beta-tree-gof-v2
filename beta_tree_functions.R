# SPDX-License-Identifier: AGPL-3.0-only
# BetaTree attribution: Qian Zhao; see NOTICE and LICENSE.

BuildKDTree <- function(X, bounded = FALSE, ...) {
  n <- nrow(X)
  d <- ncol(X)
  
  
  if (bounded) {
    params <- list(...)
    if (is.null(params$option)) stop("Please define bounding box (option = 'ndat' or 'qt')")
    if (is.null(params$q))      stop("Please input number/quantile of points excluded in the bounding box")
    
    option <- params$option
    q      <- params$q
    
    Xinside <- X
    nn      <- n
    bounds  <- matrix(NA, nrow = d, ncol = 2)
    
    for (i in seq_len(d)) {
      Xsorted <- Xinside[order(Xinside[, i]), , drop = FALSE]
      bounds[i, 1] <- switch(option,
                             ndat = Xsorted[q[i], i],
                             qt   = Xsorted[ceiling(nn * q[i]), i])
      bounds[i, 2] <- switch(option,
                             ndat = Xsorted[nn - q[i] + 1, i],
                             qt   = Xsorted[nn - ceiling(nn * q[i]) + 1, i])
      Xinside <- switch(option,
                        ndat = Xsorted[(q[i] + 1):(nn - q[i]), , drop = FALSE],
                        qt   = Xsorted[(ceiling(nn * q[i]) + 1):(nn - ceiling(nn * q[i])), , drop = FALSE])
      nn <- nrow(Xinside)
    }
    
    rootnode <- list(
      leftchild = NULL, rightchild = NULL,
      ndat      = nrow(Xinside), depth = 0,
      low       = bounds[, 1], up = bounds[, 2],
      lower     = NA, upper = NA,
      leaf      = FALSE, bounded = TRUE
    )
    
  } else {
    rootnode <- list(
      leftchild = NULL, rightchild = NULL,
      ndat      = n, depth = 0,
      low       = rep(NA, d), up = rep(NA, d),
      lower     = NULL, upper = NULL,
      leaf      = FALSE, bounded = FALSE
    )
    Xinside <- X
  }
  
  # --- initialize nodeâ€counts per depth ---
  nd <- integer(0)
  
  # --- recursive splitter ---
  add_node <- function(x, node, n, d) {
    depth <- node$depth
    
    # ensure 'nd' has an entry for this depth
    if (length(nd) < depth + 1) {
      nd <<- c(nd, rep(0L, depth + 1 - length(nd)))
    }
    # count *every* node at this depth
    nd[depth + 1] <<- nd[depth + 1] + 1
    
    # stopâ€criterion
    if (node$ndat < 4 * log(n)) {
      node$leaf <- TRUE
      return(node)
    }
    
    # split along dimension p
    p     <- (depth %% d) + 1
    depth_child <- depth + 1
    
    x_sorted <- x[order(x[, p]), , drop = FALSE]
    m        <- node$ndat
    
    # how many go left vs right?
    left_n   <- ceiling(m / 2) - 1
    right_n  <- m - ceiling(m / 2)
    
    xleft    <- x_sorted[1:left_n, , drop = FALSE]
    xright   <- x_sorted[(ceiling(m / 2) + 1):m, , drop = FALSE]
    
    # create children
    leftnode  <- node; leftnode$depth  <- depth_child; leftnode$ndat  <- left_n
    rightnode <- node; rightnode$depth <- depth_child; rightnode$ndat <- right_n
    
    # inherit and update bounds
    leftnode$up[p]   <- x_sorted[ceiling(m / 2), p]
    rightnode$low[p] <- x_sorted[ceiling(m / 2), p]
    
    node$leftchild  <- add_node(xleft,  leftnode,  n, d)
    node$rightchild <- add_node(xright, rightnode, n, d)
    
    node
  }
  
  kdtree <- add_node(Xinside, rootnode, n, d)
  list(kdtree = kdtree, nd = nd)
}


ConfLevel <- function(nd, alpha, method) {
  DmaxP1 <- length(nd)
  DminP1 <- max(min(which(nd > 0)), 2)
  ahat   <- numeric(DmaxP1) #initializes all values at 0 so alpha_0=0 in particular
  
  for (l in DminP1:DmaxP1) {
    ahat[l] <- switch(method,
                      bonferroni = alpha / ((DmaxP1 - DminP1 + 1) * nd[l]),
                      weighted_bonferroni = {
                        wsum <- sum(1 / (2:(DmaxP1 - DminP1 + 2)))
                        alpha / ((DmaxP1 - l + 2) * nd[l] * wsum)
                      })
  }
  
  ahat
}


SelectNodes <- function(node, B, ahat, n) {
  depth      <- node$depth
  alpha_hat  <- ahat[depth + 1]
  mass_hat   <- (node$ndat + 1) / n
  lower_mass <- qbeta(alpha_hat / 2,           node$ndat + 1, n - node$ndat)
  upper_mass <- qbeta(1 - alpha_hat / 2, node$ndat + 1, n - node$ndat)
  
  # Append row with alpha_hat
  B <- rbind(
    B,
    c(node$low, node$up,
      mass_hat, lower_mass, upper_mass,
      node$ndat, depth, alpha_hat) #I added a column for the alpha_level
  )
  
  if (!node$leaf) {
    B <- SelectNodes(node$leftchild,  B, ahat, n)
    B <- SelectNodes(node$rightchild, B, ahat, n)
  }
  
  B
}


SetBounds <- function(node, ahat, n) {
  # only used if you still want to propagate numeric lower/upper down the tree
  lower <- qbeta(ahat[node$depth + 1] / 2,           node$ndat + 1, n - node$ndat)
  upper <- qbeta(1 - ahat[node$depth + 1] / 2, node$ndat + 1, n - node$ndat)
  
  if (node$leaf) {
    if (node$bounded) {
      node$lower <- lower
      node$upper <- upper
    }
  } else {
    node$leftchild  <- SetBounds(node$leftchild,  ahat, n)
    node$rightchild <- SetBounds(node$rightchild, ahat, n)
    if (node$bounded) {
      node$lower <- max(lower, node$leftchild$lower, node$rightchild$lower)
      node$upper <- min(upper, node$leftchild$upper, node$rightchild$upper)
    }
  }
  node
}


BuildHist <- function(X, alpha = 0.1,
                      method  = "weighted_bonferroni",
                      bounded = FALSE,
                      plot    = FALSE,
                      ...) {
  n  <- nrow(X)
  d  <- ncol(X)
  
  kdt  <- BuildKDTree(X, bounded, ...)
  ahat <- ConfLevel(kdt$nd, alpha, method)
  # (optional) propagate nodeâ€wise numeric bounds
  kdt$kdtree <- SetBounds(kdt$kdtree, ahat, n)
  # collect every node's CI
  B <- matrix(nrow = 0, ncol = 2*d + 6)  # +1 to include ahat
  B <- SelectNodes(kdt$kdtree, B, ahat, n)
  
  attr(B, "kdtree") <- kdt$kdtree
  attr(B, "xrange") <- apply(X, 2, range, na.rm = TRUE)
  
  if (plot && d == 2) {
    print(PlotHist(X, B, ...))
  }
  
  # return: columns = low[1:d], up[1:d], estimate, lower, upper, ndat, depth, alpha_depth
  B
}

beta_tree_gof <- function(X, null_dist, params = NULL, alpha = 0.1,
                          method = "weighted_bonferroni") {
  #X: an n x d matrix of data
  #null_dist: the null distribution function, takes coordinates of a region to compute the probability of
  #params: parameters of the null distribution
  
  #first contruct the Beta tree given the X data
  B <- BuildHist(X, alpha = alpha, method = method)
  d=ncol(X)
  #compute proba content of each region under the null (a mixture of MVNs)
  probs <- apply(B, 1, function(row) {
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d+1):(2*d)])
    
    # Replace NAs 
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <-  Inf
    probas<-null_dist(lower = lower, upper = upper,params)
    return(probas)})
  
  B <- cbind(B,prob = as.numeric(probs))#add a column of probabilities
  
  #test if theoretical proba falls into the CI given by the beta-tree
  tests<-apply(B,1,function(row){
    lower_bound <- as.numeric(row[(2*d+2)])
    upper_bound <- as.numeric(row[(2*d+3)])
    theo_prob<-row[ncol(B)]
    return((lower_bound<=theo_prob)&&(theo_prob<=upper_bound))
  })
  B <- cbind(B, test=tests)
  return(sum(B[, ncol(B)]) / nrow(B)) #counts the proportion of probabilities that fell in the CI
  
}


# for the toy example

mixture_dist<- function(theo_means,theo_vars,theo_weights,lower,upper){
  K<-length(theo_weights)
  probas <- numeric(K)
  for (k in 1:K){
    probas[[k]]<-pmvnorm(lower = lower, upper = upper, mean = theo_means[k,], sigma = theo_vars[[k]])
  }
  return(sapply(1:K, function(k) theo_weights[k] * probas[[k]]))
}

null_norm<-function(lower,upper,params){
  mean=params[[1]]
  var=params[[2]]
  return(pmvnorm(lower = lower, upper = upper, mean = mean, sigma = var))
}


# Monte Carlo based-GOF

beta_tree_gof_mc_CI <- function(sampler,X,params,N,seed=NULL){
  #sampler: function to sample from the null distribution
  #N: MC sample size
  #X: an n x d matrix of data
  #params: a list of parameters for the null distribution to test (e.g. theo_means,theo_vars,theo_weights)
  #Clopper-Pearson CI to use for F(R_k)
  
  
  
  #first contruct the Beta tree given the X data
  B=BuildHist(X)
  d=ncol(X)
  mc_samples<-sampler(N,params,seed=seed) #one global MC sample
  
  #compute proba content of each region under the null using the MC sample
  probs <- apply(B, 1, function(row) {
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d+1):(2*d)])
    
    # Replace NAs 
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <-  Inf
    
    
    
    
    
    if(d==1){
      mc_samples<-matrix(mc_samples, ncol = 1)
    }
    successes<-sum(apply(mc_samples, 1, function(pt) all(pt >= lower & pt <= upper)))
    estimated_proba<-successes/N
    levels<-as.numeric(row[2*d+6])
    lower_bis<-qbeta(levels/2,successes,N-successes+1)
    upper_bis<-qbeta(1-levels/2,successes+1,N-successes)
    
    
    width=upper_bis-lower_bis
    
    return(c(lower_bis,upper_bis,successes,estimated_proba,width))
    
  })
  probs<-t(probs)
  
  B <- cbind(B,
             mc_lower = as.numeric(probs[,1]),
             mc_upper = as.numeric(probs[,2]),
             successes=as.numeric(probs[,3]),
             estimated_proba=as.numeric(probs[,4]),
             width=as.numeric(probs[,5]))
  
  #test if theoretical proba falls into the CI given by the beta-tree
  tests<-apply(B,1,function(row){
    lower_1 <- as.numeric(row[(2*d+2)])
    upper_1 <- as.numeric(row[(2*d+3)])
    lower_2 <- as.numeric(row[(2*d+7)])
    upper_2 <- as.numeric(row[(2*d+8)])
    intersect <- !(upper_1 < lower_2 || upper_2 < lower_1)
    return(intersect)
  })
  B <- cbind(B, test=tests)
  
  
  return(sum(B[, ncol(B)]) / nrow(B)) #counts the proportion of probabilities that fell in the CI

}
