# SPDX-License-Identifier: AGPL-3.0-only
library(mvtnorm)

#beta-tree GOF for MVN 
beta_tree_gof <- function(X,theo_means,theo_vars,theo_weights){
  #X: an n x d matrix of data
  #theo_means: a matrix of means of the mixture components (under the null)
  #theo_vars: a list of covariance matrices of the mixture components (under the null)
  #theo_weights: a vector of mixture components weights (under the null)
  
  #first contruct the Beta tree given the X data
  B=BuildHist(X)
  K<-length(theo_weights)
  d=ncol(X)
  #compute proba content of each region under the null (a mixture of MVNs)
  probs <- colSums(apply(B, 1, function(row) {
    lower <- as.numeric(row[1:d])
    upper <- as.numeric(row[(d+1):(2*d)])
    
    # Replace NAs 
    lower[is.na(lower)] <- -Inf
    upper[is.na(upper)] <-  Inf
    probas<-numeric(K)
    for (k in 1:K){
      probas[[k]]<-pmvnorm(lower = lower, upper = upper, mean = theo_means[k,], sigma = theo_vars[[k]])
    }
    return(sapply(1:K, function(k) theo_weights[k] * probas[[k]]))}))
  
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




#distinct clusters 

n_rep=1000
success=0
cpt_1 = 0
for(i in 1:n_rep){
  set.seed(i)
  n <- 5000
  
  weights <- c(1/4, 1/2, 1/4)
  mu1 <- c( -1.5,  0.6, 1)
  mu2 <- c( 2,  -1.5, 0)
  mu3 <- c(-2.6,-3,-2)
  # Updated means â€“ make sure they're well-separated
  means <- list(mu1,mu2,mu3)
  means<-do.call(rbind,means)
  # Covariance matrices
  Sigma1 <- matrix(c(1, 0.5, 0.5, 0.5,1,0.5,0.5,0.5,1 ), 3, 3)
  Sigma2 <- matrix(c(1, 0,   0,   0,1,0,0,0,1 ), 3, 3)
  Sigma3 <- matrix(c(1, -0.4,   0.6,   -0.4,1,0,0.6,0,1 ), 3, 3)
  covmats <- list(Sigma1,Sigma2,Sigma3)
  
  # Sample component labels
  components <- sample(1:3,
                       size    = n,
                       replace = TRUE,
                       prob    = weights)
  
  # Generate data
  X <- t(sapply(components, function(k) {
    rmvnorm(1, means[k,], covmats[[k]])
  }))
  k=1
  res=0
  res_list=numeric(0)
  while(res<1 && k<10){
    k=k+1
    km<-suppressWarnings(kmeans(X, centers = k,nstart=25))
    theo_weights <- km$size / sum(km$size)
    theo_vars <- lapply(1:max(km$cluster), function(j) {
      cov(X[km$cluster == j, ])
    })
    theo_means<-km$centers
    res<-beta_tree_gof(X,theo_means,theo_vars,theo_weights)
    res_list<-c(res_list,res)
    
  }
  winner=which.max(res_list)+1
  if(winner == 3){
    success=success+1
  }
  if (max(res_list)==1){
    cpt_1= cpt_1+1
  }
  
}

successes_distinct<- cpt_1


#overlapping clusters

n_rep=1000
success=0
for(i in 1:n_rep){
  set.seed(i)
  print(i)
  n <- 10000
  
  weights <- c(0.4, 0.35, 0.25)
  
  # Updated means â€“ components 1 and 2 are close together
  means <- list(
    c(0, 0),
    c(2.2, 1.8),
    c(3.2, -0.8)
  )
  means <- do.call(rbind, means)
  
  # Covariance matrices â€“ more overlap between 1 and 2
  covmats <- list(
    matrix(c(1.4, 0.8,
             0.8, 1.2), 2, 2),
    matrix(c(1.2, -0.7,
             -0.7,  1.3), 2, 2),
    matrix(c(0.9, 0.4,
             0.4, 1.1), 2, 2)
  )
  components <- sample(1:3,
                       size    = n,
                       replace = TRUE,
                       prob    = weights)
  
  # Generate data
  X <- t(sapply(components, function(k) {
    MASS::mvrnorm(1, mu = means[k,], Sigma = covmats[[k]])
  }))
  
  k=1
  res=0
  res_list=list()
  while(res<1 && k<10){
    k=k+1
    km<-suppressWarnings(kmeans(X, centers = k,nstart=25))
    theo_weights <- km$size / sum(km$size)
    theo_vars <- lapply(1:max(km$cluster), function(j) {
      cov(X[km$cluster == j, ])
    })
    theo_means<-km$centers
    res<-beta_tree_gof(X,theo_means,theo_vars,theo_weights)
    res_list<-append(res_list,res)
    
  }
  winner=which.max(res_list)+1
  if(winner == 3){
    success=success+1
  }
  
}
successes_overlap <- success