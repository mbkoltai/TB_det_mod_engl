### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# stored in `l_cntr_spec_params`: 
# "cont_matr", "K_death", "m_CoB_deaths_by_age", "CoB_pop_dyn", "birth_rate_pre1950",
# "ann_births", "m_inflow_total_volumes", "K_emigr"

# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_mcmc_loop$priors$means <- list(p_F=0.37, sigma_F=0.35,
                                sigma_S_baseval=4/1e4, slow_progr_expdep=0.12,
                                foi_init=list(
                                  "India"=0.069,"Pakistan"=0.067,
                                  "Bangladesh"=0.063,"Sub_Saharan_Africa"=0.068) )
if (F) {
  tail(df_mcmc_params %>% filter(ACCEPT),1)$post_LLH
  l_mcmc_loop$priors$means$foi_init <- as.list(tail(df_mcmc_params %>% filter(ACCEPT),1)[,
                                  paste0("foi_init.",names(l_mcmc_loop$priors$means$foi_init))])
  names(l_mcmc_loop$priors$means$foi_init) <- gsub("foi_init.","",names(l_mcmc_loop$priors$means$foi_init))
  l_mcmc_loop$priors$means[1:4] <- tail(df_mcmc_params %>% filter(ACCEPT),1)[
                                    names(l_mcmc_loop$priors$means[1:4])]
  
}

l_mcmc_loop$foi_sel_opt <-  "const"
l_mcmc_loop$CoB_model_type <- joint_CoB_UK_params$CoB_model_type
l_mcmc_loop$fit_col_names <- names(unlist(l_mcmc_loop$priors$means))

# LLH: -24156.2 (params:  0.132,0.171,0.000267,0.0995,    0.391,0.425,0.268,0.385)
# LLH: -25952.8 (params:  0.311,0.329,0.000446,0.11,      0.0859,0.0837,0.0817,0.0831)
# LLH: -24110.2 (params:  0.325,0.117, 7.97e-05,0.164,    0.07,0.0802,0.0744,0.0873)
# LLH: -24478.62 (params: 0.393,0.126, 0.000318,0.1186    0.0518,0.0586,0.0561,0.0627)
# LLH: -24092.2 (params: 0.355,0.109, 5.52e-05,0.182,     0.0623,0.0706,0.067,0.0767)
# LLH: -23682.9 (params: 0.268,0.0734,2.18e-06,0.286,     0.0974,0.114,0.108,0.127)
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
l_mcmc_loop$niter=5e4
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=l_mcmc_loop$niter,
                                 ncol=length(c(names(unlist(l_mcmc_loop$priors$means)),
                                               paste0("LLH.",names(l_data$l_ets_plot_multi_cntr)), 
                                               "prior_LLH","LLH_sum", "post_LLH","ACCEPT")) ) )
colnames(df_mcmc_params) <- c(names(unlist(l_mcmc_loop$priors$means)),
                              paste0("LLH.",names(l_data$l_ets_plot_multi_cntr)), 
                              "prior_LLH","LLH_sum", "post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,names(unlist(l_mcmc_loop$priors$means))] <- c(unlist(l_mcmc_loop$priors$means))
df_mcmc_params$ACCEPT[1]=T
class(df_mcmc_params$ACCEPT)="logical"

# upper limits for (some) parameters
l_mcmc_loop$priors$param_upper_lims = c("p_F"=1,"slow_progr_expdep"=1/3,
                                        "foi_init"=0.65) # ,"foi_exp_last_yrs"=1.1
#
# standard deviations of the proposal distribution (using a lognorm!)
l_mcmc_loop$rel_sep_size <- 0.5/100
l_mcmc_loop$priors$SD=with(l_mcmc_loop, lapply( priors$means, function(x) if (length(x)>1) { 
  lapply(x, function(x_l) x_l*rel_sep_size)} else { x*rel_sep_size } ))

# allow FOI to change in last 6 yrs when we have no data?
l_mcmc_loop$adj_foi_last_yrs=F
if (l_mcmc_loop$adj_foi_last_yrs){
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0.5/100
} else { 
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0 
}

### ### ### ### ### ### ### ### ### ### ### ### 

# RUN THE LOOP
source("inflow_progr_immigr/functions/run_joint_fit_mcmc_loop.R")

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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH",cex=1/5) 
# select burn-in threshold
l_mcmc_loop$n_burn_in=round(0.3*sum(df_mcmc_params$ACCEPT,na.rm=T))
abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(list_mcmc_loop = l_mcmc_loop,
                                        # list_foi_estimates=l_foi_estimates,
                                        df_mcmc_results = df_mcmc_params,
                                        joint_par=joint_CoB_UK_params,
                                        k_fit_pars_name = 8)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters (what logLLH cutoff?)
source("inflow_progr_immigr/functions/plot_mcmc_posterior_histogr.R",print.eval=T)
if (F) {
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/param_histograms.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution
if(F) {
  png(paste0(l_mcmc_loop$folder_path,
             l_mcmc_loop$param_subfolder,"/mcmc_thread_llh.png"),
      width=33,height=23,units="cm",res = 100)
  plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH",cex=1/3)
  abline(v=l_mcmc_loop$n_burn_in,col="red")
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# caterpillar plot
source("inflow_progr_immigr/functions/plot_mcmc_trace_caterpillar.R",print.eval=T)
if (F) {
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/param_traces.png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

if (F) {
  ifelse( loadedNamespaces() %in% "psych", "",  library(psych) )
  png(paste0(l_mcmc_loop$folder_path,l_mcmc_loop$param_subfolder,"/corr_plots.png"),
      width=44,height=22,units="cm",res=150) 
  pairs.panels( (df_mcmc_params %>% 
                   filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),l_mcmc_loop$fit_col_names], 
                method="pearson", # correlation method
                hist.col="lightgrey",cex.labels=1.5, # 
                density=TRUE,  # show density plots
                ellipses=TRUE,cex.cor=10,cex=1/2,alpha=1/3) # cex.cor adjust?
  dev.off()
}

# sample from posterior distrib
l_mcmc_loop$l_post_sample_results = fcn_sample_poster_run_sims(
  df_mcmc = df_mcmc_params,
  sample_size = 20, 
  list_mcmc_loop = l_mcmc_loop,
  list_cntr_spec_params = l_cntr_spec_params,
  list_ets_data = l_data$l_ets_plot_multi_cntr )
# list_foi_estimates = l_foi_estimates

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
# log_flag=F
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr", 
                             list_mcmc_loop=l_mcmc_loop,
                             list_ets_data=l_data$l_ets_plot_multi_cntr,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$folder_path,l_mcmc_loop$param_subfolder,
         "/sampling_from_post_TSINCE.png") %>% ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)
# log_flag=F
fcn_plot_multiple_joint_fits(sel_var="age", flag_ets_line=T,
                             list_mcmc_loop=l_mcmc_loop,
                             list_ets_data=l_data$l_ets_plot_multi_cntr,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$folder_path,l_mcmc_loop$param_subfolder,
         "/sampling_from_post_AGE.png") %>% ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(list_mcmc_loop=l_mcmc_loop,
                             sel_var="age", x_var="year",
                             facet_2nd_var="age",k_age=13,
                             flag_ets_line=T,flag_aggreg_age=T,
                             list_ets_data=l_data$l_ets_plot_multi_cntr,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  paste0(with(l_mcmc_loop,folder_path,param_subfolder),
         "sampling_from_post_YEAR_AGE.png",collapse="") %>%
  ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(list_mcmc_loop=l_mcmc_loop,
                    sel_var="n_t_5yr", x_var = "year",
                    facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
                    flag_ets_line=T,
                    list_ets_data=l_data$l_ets_plot_multi_cntr,
                    list_cntr_spec_params=l_cntr_spec_params,
                    plot_theme=joint_CoB_UK_params$standard_theme)
# SAVE
if (F) {
  with(l_mcmc_loop,paste0(folder_path,param_subfolder,
      "/sampling_from_post_YEAR_TSINCE.png",collapse="")) %>%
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
# ,foi_exp_last_yrs=list("India"=1, "Pakistan"=1, 
#                      "Bangladesh"=1, "Sub_Saharan_Africa"=1)  
#
# list(
#   "India"=l_post_sample_results$df_sel$foi_exp_last_yrs.India[k_par],
#   "Pakistan"=l_post_sample_results$df_sel$foi_exp_last_yrs.Pakistan[k_par], 
#   "Bangladesh"=l_post_sample_results$df_sel$foi_exp_last_yrs.Bangladesh[k_par],
#   "Sub_Saharan_Africa"=l_post_sample_results$df_sel$foi_exp_last_yrs.Sub_Saharan_Africa[k_par])
# [[  ifelse(any(is.na(l_post_sample_results$df_sel$foi_exp_last_yrs.India)),2,1) ]]
