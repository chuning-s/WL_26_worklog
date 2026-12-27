library(rstan)
library(dplyr)
library(tidyverse)
library("readxl")

data_raw_prov <- read_excel ("../genecologypicea/data/fromGregONeill/Sx CC genecology masterfile ver_21.xlsx", sheet = "Sx_provclim7.6 1961-1990",  col_types = "text")
data_clean_prov <- data_raw_prov|>
  select (prov, MAT_P)|>
  rename (Prov = prov)|>
  mutate (MAT_P = as.numeric (MAT_P))

data_raw_site <- read_excel ("../genecologypicea/data/fromGregONeill/Sx CC genecology masterfile ver_21.xlsx", sheet = "Sx_CC_sites_ClimBC7.6_2005_2020",  col_types = "text")
data_clean_site <- data_raw_site|>
  filter (Site %in% c("Cran", "Dunc", "Ftne", "Harr","High", "Jord", "Kala", "Mayo", "Naku", "Pars", "Pine", "Reve", "Skim", "Terr", "Tete","Well", "Whit"))|>
  select (Year, Site, MAT_S)|>
  mutate(MAT_S = as.numeric(MAT_S)) |>
  group_by(Site)|>
  summarise(MAT_S_average = mean(MAT_S, na.rm=TRUE))

data_raw <- read_excel ("../genecologypicea/data/fromGregONeill/Sx CC genecology masterfile ver_21.xlsx", sheet = "growth",  col_types = "text")
data_10 <- data_raw |>
  filter (!HT10 %in% c (".","0"))|>
  select(Tree_ID, Site, Prov, HT10) |>
  mutate(HT10 = as.numeric(HT10))|>
  filter(Prov %in% c(311, 315, 323, 324, 325, 334, 343, 345, 346, 349, 358, 370, 371, 372, 388, 427), 
         Site %in% c("Harr", "Kala", "Terr", "Reve", "Tete", "Whit", "Pine", "High"))
head(data_10)

order_data_10 <- data_10 |>
  merge (data_clean_site, by = "Site")|>
  merge (data_clean_prov, by = "Prov")|>
  mutate (diff_temp= MAT_S_average - MAT_P)

stanData <- list (N=nrow(order_data_10), 
                  height=order_data_10$HT10, 
                  Temp=order_data_10$diff_temp)

mod <- stan_model (file="treeGrowth.stan")

fit <- sampling(mod, stanData, 
                iter=2000, warmup=1000, chains=4)

util <- new.env()
source('mcmc_analysis_tools_rstan.R', local=util)
source('mcmc_visualization_tools.R', local=util)

diagnostics <- util$extract_hmc_diagnostics(fit)
print(util$check_all_hmc_diagnostics(diagnostics))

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

# Print out mean, sd, 2.5%, 25%, 50%, 75%, 97.5%, n_eff and Rhat for all the parameters
print(util$check_all_expectand_diagnostics(base_samples))
print(fit, pars=names)

pdf("pairsPlotAgeTen.pdf", height=9, width=9)
par(mfrow=c(3,3))
util$plot_div_pairs(names, names, samples, diagnostics)
dev.off()

pdf("priorPosteriorPlotAgeTen.pdf", height = 9, width = 9)
par(mfrow=c(3,3))
#Plot the posterior, 50 indicates the resolution of parameter
util$plot_expectand_pushforward(samples[['alpha']], 50, display_name = "alpha")

curve(dnorm(x, 5,3),
      add = TRUE,
      col = "blue",
      lwd = 2)

util$plot_expectand_pushforward(samples[['beta1']], 50, display_name = "beta1")
curve(dnorm(x, 1, 0.5),
      add = TRUE,
      col = "blue",
      lwd = 2,
      lty = 2)

util$plot_expectand_pushforward(samples[['beta2']], 50, display_name = "beta2")
curve(dnorm(x,0, 0.5),
      add = TRUE,
      col = "blue",
      lwd = 2)

util$plot_expectand_pushforward(samples[['sigma']], 50, display_name = "sigma")
curve(dexp(x,rate=1),
      add = TRUE,
      col = "blue",
      lwd = 2)
dev.off()

