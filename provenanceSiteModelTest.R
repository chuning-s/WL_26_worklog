library(rstan)
library(dplyr)
library(tidyverse)

set.seed(123)
#Only one site with one MAT value
#Simulate 10 trees (N=10)
n_trees <- 10

#Set parameter values
S <- 5 #Number of Sites
n_per_site <-10 #Number of trees per site
alpha <- 3
beta1<- 0.5 
beta2 <- -0.05
sigma <- 0.25

#Make the provenance temperature constant
MAT_P <- 7

#Create a dataframe for Site temperature, with 5 site with 5 different MAT
sclim <- data.frame (Site=paste0("S", 1:S),
                     MAT_S = seq(4,11,length.out=S))
#Create another dataframe for provenance
pclim <- data.frame (Prov="P1", MAT_P)

#Tree Dataframe, each site has 10 trees
d<- data.frame (tree_ID = rep(1:n_per_site, times=S),
                Site = rep (sclim$Site, each = n_per_site),
                Prov = "P1")



#Calculate temperature difference
Temp_dif <- sclim$MAT_S [match (d$Site, sclim$Site)] - pclim$MAT_P [match(d$Prov, pclim$Prov)]

#Create a new dataframe and change tree ID into unique key
treeData <- data.frame(key=paste(d$Site, d$tree_ID, sep = "_"))
#Calculate expected log(height)
mu <- alpha+beta1 * Temp_dif + beta2 * Temp_dif^2

#Generate N random height from a normal distribution 
#based on mu as mean and sigma as SD
d$HT <- exp(rnorm(nrow(d), mu, sigma))

d<-merge(d, sclim[,c("Site", "MAT_S")], by="Site", all.x=TRUE)
d<-merge(d,pclim[,c("Prov", "MAT_P")], by="Prov", all.x=TRUE)
d$Temp <- d$MAT_S - d$MAT_P

#Create a list for stan model to read
stanData <- list (N=nrow(d), 
                  height=d$HT, 
                  Temp=d$Temp)

mod <- stan_model (file="treeGrowth.stan")
fit <- sampling(mod, stanData, 
                iter=2000, warmup=1000, chains=4)

pairs(
  fit,
  pars = c("alpha", "beta1", "beta2", "sigma")
)

#Create an environment for plot
util <- new.env()
source('mcmc_analysis_tools_rstan.R', local=util)
source('mcmc_visualization_tools.R', local=util)

#pre-iteration, pre-chain information about the HMC
diagnostics <- util$extract_hmc_diagnostics(fit)
print(util$check_all_hmc_diagnostics(diagnostics))
#Divergent Hamiltonian transitions result from unstable numerical trajectories

samples<- util$extract_expectand_vals(fit)
names(samples)

#Select parameters
names <- c(grep('alpha', names(samples), value=TRUE),
           grep('beta1', names(samples), value=TRUE),
           grep('beta2', names(samples), value=TRUE),
           grep('sigma', names(samples), value=TRUE))

#Check parameters
base_samples <- util$filter_expectands(samples,names)
print(util$check_all_expectand_diagnostics(base_samples))
#All expectands checked appear to be behaving well enough for reliable

# Print out mean, sd, 2.5%, 25%, 50%, 75%, 97.5%, n_eff and Rhat for all the parameters
print(util$check_all_expectand_diagnostics(base_samples))
print(fit, pars=names)

#making pairs plot
pdf("pairsPlotSimpleAge.pdf", height=9, width=9)
#3 graph per row, 3 rows intotal
par(mfrow=c(3,3))
util$plot_div_pairs(names, names, samples, diagnostics)
dev.off()

pdf("priorPosteriorPlotSimple.pdf", height = 9, width = 9)
par(mfrow=c(3,3))
#Plot the posterior, 50 indicates the resolution of parameter
util$plot_expectand_pushforward(samples[['alpha']], 50, display_name = "alpha(intercept)")

#In 'dnorm' are values from .stan model
#blue line: the set distribution of parameter (prior) in .stan
#brown curve: the simulated parameter value distribution (posterior) by model
curve(dnorm(x, 5,3),
      add = TRUE,
      col = "blue",
      lwd = 2)
#abline: value from previous setting, indicated as red vertical line
abline(v = 3, col = "red", lwd = 2)

util$plot_expectand_pushforward(samples[['beta1']], 50, display_name = "beta1(linear coefficient)")
curve(dnorm(x, 1, 0.5),
      add = TRUE,
      col = "blue",
      lwd = 2,
      lty = 2)
abline(v = 0.5, col = "red", lwd = 2)

util$plot_expectand_pushforward(samples[['beta2']], 50, display_name = "beta2(quadratic coefficient)")
curve(dnorm(x,0, 0.5),
      add = TRUE,
      col = "blue",
      lwd = 2)
abline(v = -0.05, col = "red", lwd = 2)

util$plot_expectand_pushforward(samples[['sigma']], 50, display_name = "sigma(SD)")
curve(dexp(x,rate=1),
      add = TRUE,
      col = "blue",
      lwd = 2)
abline(v = 0.25, col = "red", lwd = 2)
dev.off()

