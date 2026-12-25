# SPDX-License-Identifier: AGPL-3.0-only
library(mvtnorm)

source("beta_tree_functions.R")


#type I error
n_rep=1000
cpt<-0
for (i in 1:n_rep){
  set.seed(i)
  print(i)
  mean = c(5,5)
  var =  matrix(c(1, 0.5, 0.5, 1), 2, 2)
  X <- rmvnorm(n = 1500, mean = mean, sigma = var)
  null_mu<-c(5,5)
  null_var<-matrix(c(1, 0.5, 0.5, 1), 2, 2)
  params=list(null_mu,null_var)
  res<-beta_tree_gof(X,null_norm,params)
  if (res<1){
    cpt<-cpt+1
  }
  
  
}
type_1_error <-cpt/n_rep

cat("type-I error:", type_1_error, "\n")

#Power

n_rep=1000
cpt<-0
for (i in 1:n_rep){
  set.seed(i)
  mean = c(5,5)
  var =  matrix(c(1, 0.5, 0.5, 1), 2, 2)
  X <- rmvnorm(n = 1500, mean = mean, sigma = var)
  null_mu<-c(5,5.15)
  null_var<-matrix(c(1, 0.5, 0.5, 1), 2, 2)
  params=list(null_mu,null_var)
  res<-beta_tree_gof(X,null_norm,params)
  if (res<1){
    cpt<-cpt+1
  }
  
  
}
power_gof <- cpt/n_rep

cat("Power:", power_gof, "\n")
