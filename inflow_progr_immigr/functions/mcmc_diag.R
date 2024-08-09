# mcmc diagnost
install.packages("coda"); library(coda)

mcmc_obj <- mcmc(df_mcmc_params %>% filter(ACCEPT) %>% select(l_mcmc_loop$fit_col_names))
summary(mcmc_obj)
1 - rejectionRate(mcmc_obj)