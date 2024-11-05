### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_cntr_spec_params`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# load country-specific params into the list `l_cntr_spec_params`
# should we use an initial condition for 1975?
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
flag_init_cond=T; flag_init_cond_corr=F
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

# with k_recov
# LLH: -23672.4 (params: 0.135,0.115,0.000166,0.123,0.162,0.158,0.39,0.238,0.29)
# LLH: -23270.8 (params: 0.154,0.12,9.42e-05,0.148,0.193,0.145,0.177,0.32,0.426)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# list(p_F=0.37, sigma_F=0.35,slowprogr_baseval=1/3000,slow_progr_expdep=0.11,k_recov=1/4,
#      foi_init=list("India"=0.09,"Pakistan"=0.09,"Bangladesh"=0.09,"Sub_Saharan_Africa"=0.09) )
#
# SET MCMC params
if (exists("df_mcmc_params")) {
  # last accepted iter from mcmc
  l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    df_mcmc = df_mcmc_params,
    fit_param_names = joint_CoB_UK_params$fit_param_names,
    folder_path = "output/inflow_progr_immigr/mcmc/joint_fits/",
    cntr_names = names(l_cntr_spec_params),
    upper_lim_pars = c("p_F"=1,"sigma_F"=1,"slow_progr_expdep"=1/3),
    lower_lim_pars = c("p_F"=0, "sigma_F"=0,"k_recov"=0),
    foi_upperlim_vals=0.65,
    foi_lowerlim_vals = 0,
    rel_step_size=1/1e3, # 1/3.5e6 # 1/6e8
    covar_use_flag=T,
    covar_start=20,
    covar_range=20,
    covar_def_weight=0.05,
    # scaling_fact=0.65,
    # l_adapt=list("adapt_T_F"=T,"epsilon"=1/1e4,
    #              "exp_acc_rate"=1/3,"start"=50,"max_scaling"=3),
    use_trunc_distrib=T)
} else {
# set manually
  # 0.135,0.184,0.00115,0.0183,0.1, 0.13,0.148,0.324,0.339
  # set up list of mcmc parameters
  l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    l_prior_means=list(
      p_F=0.18, sigma_F=0.25,slowprogr_baseval=1/1e3,
      slow_progr_expdep=1/45,k_recov=1/9,
      foi_init=list("India"=0.1,"Pakistan"=0.12,
                    "Bangladesh"=0.14,"Sub_Saharan_Africa"=0.15) ),
    ### ### other params
    fit_param_names = joint_CoB_UK_params$fit_param_names,
    folder_path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/",
    foi_sel_opt="const",
    CoB_model_type = joint_CoB_UK_params$CoB_model_type,
    cntr_names = names(l_cntr_spec_params),
    upper_lim_pars = c("p_F"=1,"sigma_F"=1,"slow_progr_expdep"=1/3),
    lower_lim_pars = c("p_F"=0, "sigma_F"=0,"k_recov"=0),
    foi_upperlim_vals=0.65,
    foi_lowerlim_vals = 0,
    rel_step_size=1/1e4, # 1/3.5e6 # 1/6e8
    covar_use_flag=T,
    covar_start=20,
    covar_range=10,
    covar_def_weight=0.05,
    # scaling_fact=1,
    # list_adapt = list("adapt_T_F"=T,"epsilon"=1/1e4,
    #                   "exp_acc_rate"=1/3,"start"=20,"max_scaling"=3),
    use_trunc_distrib=T)
}

# TRUNCATE DATA?
# remove cases with t_since_entr > n_t_since*5 yrs
if (F){
l_ets_truncated <- fcn_trunc_ets_by_tsince_age(type="age", 
                            n_age = 10, # n_t_since=3,
                            list_ets=l_data$l_ets_plot_multi_cntr)
}

### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
# tic(); source("inflow_progr_immigr/functions/run_joint_fit_mcmc_loop.R"); toc()
df_mcmc_params <- fcn_run_mcmc(
                   list_mcmc_params = l_mcmc_loop,
                   joint_params = joint_CoB_UK_params,
                   # !!!! FULL DATASET OR TRUNCATED?
                   list_ets_data=l_data$l_ets_plot_multi_cntr, # l_ets_truncated 
                   list_cntr_spec=l_cntr_spec_params,
                   niter=1e4,
                   l_adapt = list("adapt_T_F"=T,"epsilon"=1/1e4,
                                  "exp_acc_rate"=1/4,"start"=20,"max_scaling"=3),
                   print_freq_every_nth = c(1,10), # display every nth acc / rejected parsets
                   print_flags_acc_rej=c(T,F) )

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results 

if (T) {
  fcn_df_mcmc_filename(foldername = l_mcmc_loop$folder_path,
                       list_mcmc_loop=l_mcmc_loop,
                       # list_foi_estimates = l_foi_estimates,
                       joint_pars=joint_CoB_UK_params) %>% 
    write_csv(x=df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in results from CSV
if (F){
  df_mcmc_params <- read_csv( paste0("output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/",
                       "df_mcmc_priors_pF0.091_sigmaF0.14_slowprogr0.0015_expdep0.00014_krecov0.09_",
                       "IND0.068_PAK0.089_BGD0.62_SSAfr0.24_noscaleinflow.csv") )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH",cex=1/3)  # 
# select burn-in threshold
l_mcmc_loop$n_burn_in=round(0.85*sum(df_mcmc_params$ACCEPT,na.rm=T))
abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(list_mcmc_loop = l_mcmc_loop,
                                        df_mcmc_results = df_mcmc_params,
                                        joint_par=joint_CoB_UK_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution
if (F) {
  dir.create(path = l_mcmc_loop$full_path)
  png(paste0(l_mcmc_loop$full_path,"/mcmc_thread_llh.png"),
      width=33,height=23,units="cm",res = 100)
  plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH",cex=1/3)
  abline(v=l_mcmc_loop$n_burn_in,col="red")
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters (what logLLH cutoff?)
fcn_plot_mcmc_posterior_histogr(datafr_mcmc = df_mcmc_params,
                                list_mcmc = l_mcmc_loop,
                                joint_params = joint_CoB_UK_params)
if (F) {
  paste0(l_mcmc_loop$full_path,"/param_histograms.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# caterpillar plot
fcn_caterpillar_plot(datafr_mcmc = df_mcmc_params %>% filter(),
                     list_mcmc = l_mcmc_loop,
                     joint_params = joint_CoB_UK_params,
                     cntr_names = names(l_cntr_spec_params))
if (F) {
  paste0(l_mcmc_loop$full_path,"param_traces.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# FOI separately
df_mcmc_params %>% filter(ACCEPT) %>%
  select(contains("foi")) %>% 
  rownames_to_column(var = "n_it") %>% mutate(n_it=as.numeric(n_it)) %>%
  pivot_longer(!n_it) %>%
ggplot(aes(x=n_it,y=value,group=1)) + facet_wrap(~name,scales="free_y") +
  geom_line() + theme_bw()
if (F) {
  paste0(l_mcmc_loop$full_path,"FoI_evolution.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# cumul accept rate
if (F) {
png(paste0(l_mcmc_loop$full_path,"/cumul_accept_rate.png"),
    width=33,height=23,units="cm",res = 100)
plot(100*( (df_mcmc_params %>% rownames_to_column(var="it") %>% 
            mutate(cumul_acc_rate=cumsum(ACCEPT)/as.numeric(it)))$cumul_acc_rate),
    ylab="accept %",cex=1/4,type="l",ylim=c(0,100))
abline(h=c(0,25),col="red") #,ylim=c(0,1)  ,log="y"
dev.off()
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

if (F) {
  ifelse( loadedNamespaces() %in% "psych", "",  library(psych) )
  png(paste0(l_mcmc_loop$full_path,"corr_plots.png"),
      width=44,height=22,units="cm",res=150) 
  pairs.panels( (df_mcmc_params %>% 
                   filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),l_mcmc_loop$fit_col_names], 
                method="pearson", # correlation method
                hist.col="lightgrey",cex.labels=1.5, # 
                density=TRUE,  # show density plots
                ellipses=TRUE,cex.cor=10,cex=1/2,alpha=1/3) # cex.cor adjust?
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# sample from posterior distrib
l_mcmc_loop$l_post_sample_results = fcn_sample_poster_run_sims(
  df_mcmc = df_mcmc_params,
  sample_size = 20, 
  list_mcmc_loop = l_mcmc_loop,
  list_cntr_spec_params = l_cntr_spec_params,
  list_ets_data = l_data$l_ets_plot_multi_cntr )

# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
# log_flag=F
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr", 
                             list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                             # l_data$l_ets_plot_multi_cntr l_ets_truncated
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
                             llh_label_y=0.9,flag_xlab = "yrs-since-entry",
                             hjust_val=0.12,geomtext_size=3,
                             flag_log_y=F,flag_ets_line=T,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"sampling_from_post_TSINCE.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)
fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                             # l_data$l_ets_plot_multi_cntr, l_ets_truncated
                             list_ets_data=l_data$l_ets_plot_multi_cntr, 
                             llh_label_y=1,
                             sel_var="age", flag_ets_line=T,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_AGE.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                             list_ets_data=l_data$l_ets_plot_multi_cntr,
                             llh_label_y=0.9,hjust_val = 0.05,
                             sel_var="age", x_var="year",
                             facet_2nd_var="age",k_age=13,
                             flag_ets_line=T,flag_aggreg_age=T,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path,"sampling_from_post_YEAR_AGE.png",collapse="") %>%
  ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(
                    list_post_sample_results = l_mcmc_loop$l_post_sample_results,
                    list_ets_data=l_data$l_ets_plot_multi_cntr,
                    sel_var="n_t_5yr", x_var="year",
                    llh_label_y=1,hjust_val = -0.1,
                    facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
                    flag_ets_line=T, 
                    list_mcmc_loop=l_mcmc_loop,
                    list_cntr_spec_params=l_cntr_spec_params,
                    plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$full_path, "sampling_from_post_YEAR_TSINCE.png",collapse="") %>%
  ggsave(width=33,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### plot immigr inflow
if (F) {
fcn_plot_immigr_totals(joint_pars=joint_CoB_UK_params,
                       l_cntr_spec_pars=l_cntr_spec_params,
                       flag_plot_return=T)

# SAVE
if (F) {
  ggsave(paste0(l_mcmc_loop$folder_path,"immigr_flows.png"),
         width=33,height=22,units="cm")
}
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dustbin of history
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# constant elements of mcmc param list
# l_mcmc_loop <- fcn_create_l_mcmc(joint_params = joint_CoB_UK_params, 
#                   folder_path = "output/inflow_progr_immigr/mcmc/joint_fits/",
#                   foi_sel_opt="const",
#                   CoB_model_type = joint_CoB_UK_params$CoB_model_type,
#                   cntr_names = names(l_cntr_spec_params),
#                   list_prior_means = list(p_F=0.37, sigma_F=0.35,slowprogr_baseval=1/3000, 
#                                           slow_progr_expdep=0.11,k_recov=1/4,
#                                           foi_init=list("India"=0.09,"Pakistan"=0.09,
#                                                         "Bangladesh"=0.09,"Sub_Saharan_Africa"=0.09) ) )
#
# dataframe for results
# df_mcmc_params <- fcn_create_df_mcmc(list_mcmc_loop = l_mcmc_loop,
#                                      cntr_names = names(l_cntr_spec_params))
#
# ,foi_exp_last_yrs=list("India"=1, "Pakistan"=1, 
#                      "Bangladesh"=1, "Sub_Saharan_Africa"=1)  
#
# list(
#   "India"=l_post_sample_results$df_sel$foi_exp_last_yrs.India[k_par],
#   "Pakistan"=l_post_sample_results$df_sel$foi_exp_last_yrs.Pakistan[k_par], 
#   "Bangladesh"=l_post_sample_results$df_sel$foi_exp_last_yrs.Bangladesh[k_par],
#   "Sub_Saharan_Africa"=l_post_sample_results$df_sel$foi_exp_last_yrs.Sub_Saharan_Africa[k_par])
# [[  ifelse(any(is.na(l_post_sample_results$df_sel$foi_exp_last_yrs.India)),2,1) ]]
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# allow FOI to change in last 6 yrs when we have no data?
# l_mcmc_loop$adj_foi_last_yrs=F
# if (l_mcmc_loop$adj_foi_last_yrs){
#   l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0.5/100
# } else { 
#   l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0 
# }
