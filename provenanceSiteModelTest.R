library(rstan)
library(dplyr)
library(tidyverse)
library(colormap)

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

#Create an environment for plot
util <- new.env()
source('mcmc_analysis_tools_rstan.R', local=util)
source('mcmc_visualization_tools.R', local=util)

diagnostics <- util$extract_hmc_diagnostics(fit)

print(util$check_all_hmc_diagnostics(diagnostics))
samples<- util$extract_expectand_vals(fit)
names(samples)

names <- c(grep('alpha', names(samples), value=TRUE),
           grep('beta1', names(samples), value=TRUE),
           grep('beta2', names(samples), value=TRUE),
           grep('sigma', names(samples), value=TRUE))

base_samples <- util$filter_expectands(samples,names)
print(util$check_all_expectand_diagnostics(base_samples))
util$plot_div_pairs(names, names, samples, diagnostics)

pdf("priorPosteriorPlotSimple.pdf", height = 9, width = 9)

#Graph according to settings, 50 indicates the resolution of parameter
util$plot_expectand_pushforward(samples[['alpha']], 50, display_name = "alpha(intercept)")

#dnorm value from stan model
#blue line: the set distribution of parameter in .stan
#brown curve: the simulated parameter value distribution by model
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
