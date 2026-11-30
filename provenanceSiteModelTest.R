library(rstan)
library(dplyr)
library(tidyverse)

set.seed(123)
#Only one site with one MAT value
#Simulate 10 trees (N=10)
n_trees <- 10

#Set parameter values
alpha <- 3
beta1<- 0.5 
beta2 <- -0.05
sigma <- 0.25

#Set temperature values?
MAT_P <- 7
MAT_S <- -4

#Calculate temperature difference
Temp_dif <- MAT_S-MAT_P

#Calculate expected log(height)
mu <- alpha+beta1 * Temp_dif + beta2 * Temp_dif^2

#Create a dataframe for one site
d <- data.frame (
  tree_ID = 1:n_trees,
  Site="S1",
  Prov="P1",
  Temp = Temp_dif
)

#Generate N random height from a normal distribution 
#based on mu as mean and sigma as SD
d$HT <- exp(rnorm(nrow(d), mu, sigma))

#Create a list for stan model to read
stanData <- list (N=nrow(d), 
                  height=d$HT, 
                  Temp=d$Temp)

mod <- stan_model (file="treeGrowth.stan")
fit <- sampling(mod, stanData, 
                iter=2000, warmup=1000, chains=4)