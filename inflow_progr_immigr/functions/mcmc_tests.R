### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
library(mcmc)

# h <- function(x) if (all(x >= 0) && sum(x) <= 1) return(1) else return(-Inf)
# out <- metrop(obj=h, initial = rep(0, 5),nbatch = 1000)
# # acceptance rate too low
# out <- metrop(out, scale = 0.1)
# out$accept
# t.test(out$accept.batch)$conf.int
# plot(out$batch[ , 1])
# # but run length too short (few excursions from end to end of range)
# out <- metrop(out, nbatch = 1e4)
# out$accept
# out <- metrop(out, blen = 250, nbatch = 100)
# apply(out$batch, 2, mean) 
# apply(out$batch, 2, sd) / sqrt(out$nbatch) # Monte Carlo standard errors
# t.test(out$accept.batch)$conf.int
# acf(out$batch[ , 1]) # appears that blen is long enough
# 
# plot(out$batch[,1])

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# example

data(logit)
out_glm <- glm(y ~ x1 + x2 + x3 + x4, data = logit, family = binomial, x = TRUE)

# LLH calculation
# lupost_factory <- function(x, y) function(beta) {
#   eta <- as.numeric(x %*% beta)
#   logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
#   logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
#   logl <- sum(logp[y == 1]) + sum(logq[y == 0])
#   return(logl - sum(beta^2) / 8)
# }

# lupost with all arguments
lupost_multivar <- function(x, y, beta) {
  eta <- as.numeric(x %*% beta)
  logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
  logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
  logl <- sum(logp[y == 1]) + sum(logq[y == 0])
  return(logl - sum(beta^2) / 8)
}

# to get reproducible results
set.seed(42) 
# with factory
# out <- metrop(obj = lupost_factory(out_glm$x, out_glm$y), 
#               initial = as.numeric(coefficients(out_glm)), 
#               nbatch = 1e3)
# names(out)
# # acceptance rate
# out$accept

### ### ### ### ### ### 
# with multivar fcn
out_multivar <- metrop(obj = lupost_multivar,
              initial = as.numeric(coefficients(out_glm)), 
              nbatch = 1e3, x=out_glm$x, y=out_glm$y)
out_multivar$accept

### ### ### ### ### ### 

out_multivar <- metrop(obj=out_multivar, scale = 0.4, nbatch = 1e3, 
                       initial = as.numeric(coefficients(out_glm)), 
                       x=out_glm$x, y=out_glm$y)
out_multivar$accept

out_multivar <- metrop(out_multivar, nbatch = 1e4, 
                       initial = out_multivar$initial,
                       x=out_glm$x, y=out_glm$y)
t.test(out_multivar$accept.batch)$conf.int

# time series of chain
plot(ts(out_multivar$batch))
# autocorr plot
acf(out_multivar$batch)

tic(); out_multivar <- metrop(out_multivar, nbatch = 500, blen = 400,
                              initial = as.numeric(coefficients(out_glm)), 
                              x=out_glm$x, y=out_glm$y); toc()
# means of posteriors 
plot(apply(out_multivar$batch, 2, mean),out_glm$coefficients,
     xlim=c(0.3,1.25),ylim=c(0.3,1.25),col="red"); abline(a=0,b=1)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# adapt to our functions

# define fitting params
# l_fit_params <- list(p_F=0.95, sigma_F=1/2,slowprogr_baseval=1.7/1e3,
#                      slow_progr_expdep=0.04,k_recov=1/3,
#                      foi_init=list("India"=0.12,"Pakistan"=0.18,
#                                    "Bangladesh"=0.14,"Sub_Saharan_Africa"=0.15) ) 

# weave into metrop
# out_multivar <- metrop(obj = lupost_multivar,
#                        initial = as.numeric(coefficients(out_glm)), 
#                        nbatch = 1e3, x=out_glm$x, y=out_glm$y)
#
# LLH calc
# lupost_multivar(x=out_glm$x, y=out_glm$y, beta = as.numeric(coefficients(out_glm)) )

l_array <- c(p_F=0.5, sigma_F=1/2,slowprogr_baseval=1/1e3,
             slow_progr_expdep=0.04,k_recov=1/3, 
             India=0.12,Pakistan=0.18,
             Bangladesh=0.14,Sub_Saharan_Africa=0.15)

# fcn_calc_joint_all_groups_LLH(joint_params=joint_CoB_UK_params,
#                               list_cntr_spec_params=l_cntr_spec_params,
#                               list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
#                               fit_params_array = l_array,
#                               names_fit_params_array = names(l_array) )

out_metrop <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(l_array),
                     nbatch = 1e3, scale = 1/1e4, # blen = 50, 
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
# scale as matrix
tic()
out_metrop_scalematr <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(tail(out_metrop_scalematr$batch,1)), # as.numeric(l_array),
                     nbatch = 1e5, 
                     scale = diag( c(p_F=1/1e2, sigma_F=1/1e2,
                                     slowprogr_baseval=1/1e4,
                                     slow_progr_expdep=1/1e2,k_recov=1/1e3,
                                     India=1/1e3,Pakistan=1/1e3,
                                     Bangladesh=1/1e2,Sub_Saharan_Africa=1/1e2)/7 ), # blen=50
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
toc()
# 35244.743/1e5=0.35 sec/calculation
# plot time series
plot(ts(out_metrop_scalematr$batch)) # [1e3:2e3,]

data.frame(out_metrop_scalematr$batch) %>%
  setNames(names(l_array)) %>%
  rownames_to_column(var = "n_it") %>%
  pivot_longer(!n_it) %>%
  mutate(n_it=as.numeric(n_it),
         name=case_when(grepl("India",name) ~ "FOI.IND",
                        grepl("Pakistan",name) ~ "FOI.PAK",
                        grepl("Bangladesh",name) ~ "FOI.BGD",
                        grepl("Sub_Saharan_Africa",name) ~ "FOI.SSAfr",
                        .default = name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) + geom_line() + facet_wrap(~name,scales = "free_y") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
paste0("output/inflow_progr_immigr/mcmc/joint_fits/foi_const/out_metrop_scalematr_1e5/","ts.png") %>%
  ggsave(width=33,height=16,units="cm")

# speed of convergence (as fraction of value)
plot( ts(( out_metrop_scalematr$batch[-1,]-out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),])/
  out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),]) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# drjacoby
# https://mrc-ide.github.io/drjacoby/articles/example.html
library(drjacoby); check_drjacoby_loaded()

# set random seed
set.seed(1)
# define true parameter values
# mu_true <- 3; sigma_true <- 2
# draw example data
# data_list <- list(x = rnorm(10, mean = 3, sd = 2))

# df_params <- define_params(name = "mu", min = -10, max = 10,
#                            name = "sigma", min = 0, max = Inf)

# define log-likelihood function
r_loglike <- function(params, data, misc) {
  # extract parameter values
  mu <- params["mu"]
  sigma <- params["sigma"]
  # calculate log-probability of data
  ret <- sum(dnorm(data$x, mean = mu, sd = sigma, log = TRUE))
  # return
  return(ret)
}

# define log-prior function
r_logprior <- function(params, misc) {
  # extract parameter values
  mu <- params["mu"]; sigma <- params["sigma"]
  # calculate log-prior
  ret <- dunif(mu, min = -10, max = 10, log = TRUE) +
    dlnorm(sigma, meanlog = 0, sdlog = 1.0, log = TRUE)
  # return
  return(ret)
}

# run MCMC
drjacob_output_mcmc <- run_mcmc(
                 data = list(x = rnorm(10, mean = 3, sd = 2) ),
                 df_params = define_params(name = "mu", min = -10, max = 10,
                      name = "sigma", min = 0, max = Inf),
                 loglike = r_loglike,
                 logprior = r_logprior,
                 burnin = 1e3,
                 samples = 1e3,
                 pb_markdown = TRUE)

plot_trace(drjacob_output_mcmc, show = "sigma", phase = "burnin")

# output as matrix
xx = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
  flag_reshape=F)

# function to calc likelihood
fcn_llh_joint_drjac <- function(params,data,misc) {
  # sum_data <- sum(data)
  names_fit_params_array <- names(params)
  l_params = c( params[setdiff(names_fit_params_array,
                               paste0("foi_init.",names(misc$list_cntr_spec_params)) )],
          foi_init=list(params[grep("foi",names(params),value = T)]) )
  names(l_params$foi_init) <- names(misc$list_cntr_spec_params)
  l_params$foi_init = as.list(l_params$foi_init)
  # print(l_params$foi_init)
  # if (F) {
  # CALC
  x_out = fcn_calc_joint_params_all_groups(
    joint_params=misc$joint_params,
    fit_params=l_params,
    list_cntr_spec_params=misc$list_cntr_spec_params,
    list_ets_all_cntrs=misc$list_ets_all_cntrs,
    flag_reshape=F)
  
  sum(unlist(lapply(names(x_out), function(x_n) x_out[[x_n]]$LLH)))
  # }
}

# test
fcn_llh_joint_drjac(params = unlist(l_mcmc_loop$priors$means),
                    data = NA,
          misc = list("list_cntr_spec_params"=l_cntr_spec_params,
                      "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
                      "joint_params"=joint_CoB_UK_params))

# priors
# probability calc from prior
fcn_prior_llh_drjac <- function(params, misc) {
  sum(log(misc$llh_function(prop_par=params,
                            prior_means=unlist(misc$priors$means),
                            prior_SD=misc$priors$SD,
                            param_up_lims=misc$priors$param_upper_lims)))
}

# test
fcn_prior_llh_drjac(params = unlist(l_mcmc_loop$priors$means),
                    misc = list(llh_function=calc_prior_prob,
                                priors=l_mcmc_loop$priors) )

# calc_prior_prob(prop_par=l_int_mcmc$proposedx, 
#                 prior_means=unlist(list_mcmc_params$priors$means), 
#                 prior_SD=list_mcmc_params$priors$SD,
#                 param_up_lims=list_mcmc_params$priors$param_upper_lims)

# 
# list(x=unlist(lapply(names(l_cntr_spec_params), 
#                      function(x) c(as.matrix(l_data$l_ets_plot_multi_cntr[[x]]$matr_ets[,-(1:2)])) )))

df_params_min_max <- data.frame(name=names(unlist(l_mcmc_loop$priors$means)),
                                min=c(p_F=0, sigma_F=0,slowprogr_baseval=0,
                                      slow_progr_expdep=0,k_recov=0, 
                                      foi_init.India=0,foi_init.Pakistan=0,
                                      foi_init.Bangladesh=0,foi_init.Sub_Saharan_Africa=0),
                                max=c(p_F=Inf, sigma_F=Inf,slowprogr_baseval=Inf,
                                      slow_progr_expdep=Inf,k_recov=Inf,
                                      foi_init.India=Inf,foi_init.Pakistan=Inf,
                                      foi_init.Bangladesh=Inf,foi_init.Sub_Saharan_Africa=Inf))
rownames(df_params_min_max) <- c()

out_drjacob <- run_mcmc(
  data = list(x=1),
  df_params = df_params_min_max,
  loglike = fcn_llh_joint_drjac,
  logprior = fcn_prior_llh_drjac,
  burnin = 10,
  samples = 100,
  pb_markdown = TRUE,
  misc = list("llh_function"=calc_prior_prob,
              "priors"=l_mcmc_loop$priors,
              "list_cntr_spec_params"=l_cntr_spec_params,
              "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
              "joint_params"=joint_CoB_UK_params) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# 2016-18 prevalences

lapply(c(2011,2021), function(flag_ons)
lapply(names(l_cntr_spec_params), function(x)
left_join(l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
  filter(year %in% as.numeric(ifelse.zoo(flag_ons==2011,2009:2011,2016:2018))) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>%
  mutate(age_num=as.numeric(age)) %>%
    rename(case=value),
l_data$l_ONS_data[[ifelse(flag_ons==2011,"ons_2021_ethn_age_ROB","ons_2021_ethn_age_ROB")]] %>%
  filter(Ethnicity %in% gsub("_","-",x) & grepl("foreign",ROB)) %>%
  mutate(age_num=as.numeric(agegroup)) %>%
  rename(pop=value) ) %>%
  mutate(rate=100*case/pop) ) ) %>%
  bind_rows() %>%
ggplot(aes(x=age,y=rate,group=year,color=year)) + facet_wrap(~Ethnicity) +
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("% of popul") + 
  ggtitle( paste0("2009-2011/2016-2018",
                 " case numbers per 2011/2021 census popul") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","prevalence_forborn_2011_2021_census.png") %>%
  ggsave(width=33,height=22,units="cm")

# normalise by inflows
lapply(c(1,3,5,10,15), function(n_yr_lag) 
  lapply(names(l_cntr_spec_params), function(x)
left_join(
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% rename(year_ets=year) %>%
    mutate(age_num=as.numeric(age)),
  data.frame(sapply(seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
           function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
            mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
      pivot_longer(!year,names_to = "age_num") %>% 
      mutate(age_num=as.numeric(gsub("X","",age_num)),
             year_ets=year+n_yr_lag) %>%
      rename(year_imm_data=year,n_imm=value) ) %>%
  mutate(Ethnicity=x,rate=value/n_imm,lag_yrs=n_yr_lag) ) ) %>% 
  bind_rows() %>% # filter(age_num<=9) %>%
ggplot(aes(x=age,y=rate,group=year_ets,color=year_ets)) + 
  facet_grid(lag_yrs~Ethnicity) + # scales = "free_y"
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("cases / imm inflow") + 
  geom_hline(yintercept = c(1/100,1/10,1),color="red",linewidth=1/2,alpha=1/2) +
  scale_x_discrete(breaks=show_every_nth(n=2)) + scale_y_log10() +
  ggtitle( paste0("2006-2018 case numbers per immigrant inflow N yrs ago") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme

# ETS cases
lapply(names(l_cntr_spec_params), function(x) 
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% 
    mutate(Ethnicity=x) ) %>%
  bind_rows() %>%
  group_by(Ethnicity,year) %>%
  mutate(prop=value/sum(value,na.rm=T)) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# cases") + 
  scale_y_log10() + #scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 case numbers (foreign_born)") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","foreign_born_case_numbers.png") %>%
  ggsave(width=33,height=25,units="cm")

# PLOT
lapply(names(l_cntr_spec_params), function(x) 
data.frame(sapply(
  seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
        function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
  mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
  pivot_longer(!year,names_to="age_num") %>%
  mutate(age_num=as.numeric(gsub("X","",age_num)),
         age=unique(l_data$l_ets_plot_multi_cntr$India$df_ets_plot$age)[age_num],
         Ethnicity=x) ) %>%
  bind_rows() %>%
  filter(year %in% 1991:2018 & year %% 3 == 2) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# immigrants") + 
  scale_y_log10() + # scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 immigration") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","immigr_inflows_byage_2006_2018.png") %>%
  ggsave(width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# mcmc diagnost with coda
# install.packages("coda"); library(coda)

mcmcTrace <- mcmc(df_mcmc_params %>% select(l_mcmc_loop$fit_col_names))
summary(mcmcTrace)
1 - rejectionRate(mcmcTrace)

effectiveSize(mcmcTrace)
# plot(mcmcTrace)

# all iters (incl rejected)
if (F) {
df_mcmc_params %>% 
    select(contains(l_mcmc_loop$fit_col_names)) %>%
    rownames_to_column(var="it") %>% 
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    # filter(it>1500) %>%
ggplot(aes(x=it,y=value,group=1)) + facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_trace.png") %>%
    ggsave(width=33,height=16,units="cm")
}

# geom_hline(data=data.frame(name=rep(l_mcmc_loop$fit_col_names,1),
#         value=with(l_mcmc_loop$priors,c(param_lower_lims))) %>% # ,param_upper_lims
#         filter(!is.infinite(value)),aes(yintercept=value),color="red") +

if (F) {
  # steps when mcmc moves
  df_mcmc_params %>% # filter(ACCEPT) %>%
    select(l_mcmc_loop$fit_col_names) %>%
    rownames_to_column(var = "it") %>%
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    group_by(name) %>%
    mutate(diff_val=value-lag(value),
           diff_val_prop=diff_val/lag(value)) %>%
  ggplot(aes(x=it,y=diff_val_prop,group=1)) + 
    facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + 
    ylab("") + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_parvalfractchange.png") %>%
    ggsave(width=33,height=16,units="cm")
}
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot(mcmcTrace)
mcmcTraceBurned <- burnAndThin(mcmcTrace, burn =250)
autocorr.plot(mcmcTraceBurned)

plotEssBurn(mcmcTrace)


# adaptive MCMC
l_adapt <- list()
l_adapt$scaling = 1
l_adapt$scaling_max=10
l_adapt$n_accept=0; l_adapt$accept_rate=0
l_adapt$threshold=0.2
l_adapt$it_ct=0
l_adapt$length=1e5
l_adapt$thinning_const=l_adapt$length/100
l_adapt$thin=l_adapt$length/l_adapt$thinning_const
l_adapt$offset_const=l_adapt$threshold*2.5
l_adapt$exp_base=1-1/l_adapt$thinning_const

for (i in 1:l_adapt$length) {
  if (runif(1,min = 0,max = 1)>(1-l_adapt$threshold)) {
    l_adapt$n_accept=l_adapt$n_accept+1 }
  # thinning
  if( (i %% l_adapt$thin)==0){
    l_adapt$it=i/l_adapt$thin
    l_adapt$it_ct=l_adapt$it_ct+1
    # psav[it,]=p_curr
    # adaptive MCMC
    if(i>l_adapt$thin*2){
      # covariance_matrix=cov(psav[1:it,])
      l_adapt$accept_rate <- l_adapt$n_accept/i
      l_adapt$offset[l_adapt$it_ct] = l_adapt$accept_rate-l_adapt$offset_const
      # l_adapt$scaling = exp( log(l_adapt$scaling) + (0.9999)^(i)*(acceptance/(i)-0.234))
      l_adapt$scaling = l_adapt$scaling*exp( (l_adapt$exp_base^i)*l_adapt$offset[l_adapt$it_ct] )
      l_adapt$scaling = min(l_adapt$scaling, l_adapt$scaling_max)
      l_adapt$scaling_vect[l_adapt$it_ct] = l_adapt$scaling
    }
  }
}

plot(l_adapt$scaling_vect[1:(l_adapt$thinning_const/10)],ylim=c(0,1),cex=1/3,type="b")
abline(h=c(0,1),col="red")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# truncated distrib in mcmc

m_prop_distr <- matrix(NA,ncol = length(unlist(l_mcmc_loop$priors$means)),nrow = 1e3)

for (k_t in 1:nrow(m_prop_distr)) {
  tic(); m_prop_distr[k_t,] <- fcn_prop_distrib_covar(list_mcmc_loop = l_mcmc_loop,list_int_mcmc=l_int_mcmc); toc()
  print(k_t)
}

colnames(m_prop_distr) <- names(unlist(l_mcmc_loop$priors$means))
# k_recov
hist(m_prop_distr[,"k_recov"],breaks = 20)
hist(df_mcmc_params$k_recov,breaks = 20)
#
hist(m_prop_distr[,"slowprogr_baseval"],breaks=20)
hist(df_mcmc_params$slowprogr_baseval,breaks = 20)
