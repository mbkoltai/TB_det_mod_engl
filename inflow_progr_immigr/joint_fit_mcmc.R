### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# need to be pre-generated and stored:
# contact_matr=joint_CoB_UK_params$cont_matr,
# death_rate_1950=joint_CoB_UK_params$death_rate_1950,
# K_death=joint_CoB_UK_params$K_death,
# m_CoB_deaths_by_age=joint_CoB_UK_params$m_CoB_deaths_by_age,
# birth_rate_pre1950=joint_CoB_UK_params$birth_rate_pre1950,
# ann_births=joint_CoB_UK_params$ann_births,
# m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
# CoB_init_cond=with(joint_CoB_UK_params,CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-sim_start_yr),]),
# K_emigr=joint_CoB_UK_params$K_emigr

# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_mcmc_loop$priors$means = list(p_F=0.13, sigma_F=0.17,
                    sigma_S_baseval=2/1e4, slow_progr_expdep=0.1,
                    foi_init=list("India"=0.39,"Pakistan"=0.42,
                              "Bangladesh"=0.27,"Sub_Saharan_Africa"=0.38))
# p_F=0.23, sigma_F=0.26, sigma_S_baseval=5/1e4, slow_progr_expdep=0.05,
# foi_init=list("India"=0.3,"Pakistan"=0.33, "Bangladesh"=0.08,"Sub_Saharan_Africa"=0.25)
# select if FoI in CoB is time-dep, exponential or constant
# LLH: -24156.2 (params: 0.132,0.171,0.000267,0.0995, 0.391,0.425,0.268,0.385)
l_foi_estimates$sel_opt = "const"

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
l_mcmc_loop$niter=300
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=l_mcmc_loop$niter,
             ncol=length(c(names(unlist(l_mcmc_loop$priors$means)),
              paste0("LLH.",names(l_ets_plot_multi_cntr)), 
              "prior_LLH","LLH_sum", "post_LLH","ACCEPT")) ) )
colnames(df_mcmc_params) <- c(names(unlist(l_mcmc_loop$priors$means)),
              paste0("LLH.",names(l_ets_plot_multi_cntr)), 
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
l_mcmc_loop$priors$SD=lapply(l_mcmc_loop$priors$means, function(x) if (length(x)>1) 
                             {lapply(x, function(x_l) x_l*4/100)} else {x*4/100} )

# allow FOI to change in last 6 yrs when we have no data?
l_mcmc_loop$adj_foi_last_yrs=F
if (l_mcmc_loop$adj_foi_last_yrs){
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0.5/100
} else { 
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0 
}

### ### ### ### ### ### ### ### ### ### ### ### 

# col names
l_mcmc_loop$fit_col_names <- colnames(df_mcmc_params %>% select(contains(names(l_mcmc_loop$priors$means))))
# RUN THE LOOP
source("inflow_progr_immigr/functions/run_joint_fit_mcmc_loop.R")

# 0.129	0.0917	3.252-06	0.2	  0.48	0.44	0.40	0.5
# accept (8/28). LLH: -23759.1 (params: 
# 0.134,0.144,9.8e-05,0.144,   0.426,0.397,0.326,0.465)

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results 

if (T) {
  fcn_df_mcmc_filename(foldername = l_mcmc_loop$folder_path,
                       list_mcmc_loop=l_mcmc_loop,
                       list_foi_estimates = l_foi_estimates,
                       joint_pars=joint_CoB_UK_params) %>% 
    write_csv(x=df_mcmc_params )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH") 
# select burn-in threshold
l_mcmc_loop$n_burn_in=round(0.7*sum(df_mcmc_params$ACCEPT,na.rm=T))
abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_appendto_l_mcmc_loop(list_mcmc_loop = l_mcmc_loop,
                      list_foi_estimates=l_foi_estimates,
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
  plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH")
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
  pairs.panels( (df_mcmc_params %>% filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),
                                                    l_mcmc_loop$fit_col_names], 
                method="pearson", # correlation method
                hist.col="lightgrey",cex.labels=1.5, # 
                density=TRUE,  # show density plots
                ellipses=TRUE,cex.cor=33,cex=1/2,alpha=1/3)
  dev.off()
}

# sample from posterior distrib
l_post_sample_results = fcn_sample_poster_run_sims(
  sample_size = 20, df_mcmc = df_mcmc_params,
  list_mcmc_loop = l_mcmc_loop,list_cntr_spec_params = l_cntr_spec_params,
  list_ets_data = l_ets_plot_multi_cntr,
  list_foi_estimates = l_foi_estimates)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
log_flag=F
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr", 
                             list_post_sample_results=l_post_sample_results,
                             list_ets_data=l_ets_plot_multi_cntr,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$folder_path,l_mcmc_loop$param_subfolder,"/sampling_from_post_TSINCE.png") %>%
  ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)
log_flag=F
fcn_plot_multiple_joint_fits(sel_var="age", flag_ets_line = T,
                             list_post_sample_results=l_post_sample_results,
                             list_ets_data=l_ets_plot_multi_cntr,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=standard_theme)
# SAVE
if (F) {
  paste0(l_mcmc_loop$folder_path,l_mcmc_loop$param_subfolder,
         "/sampling_from_post_AGE.png") %>% ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(sel_var="age", x_var = "year",
                             facet_2nd_var="age",flag_aggreg_age = T,k_age = 13,
                             flag_ets_line = T,
                             list_post_sample_results=l_post_sample_results,
                             list_ets_data=l_ets_plot_multi_cntr,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=standard_theme)

# SAVE
if (F) {
  paste0(c(with(l_mcmc_loop,c(folder_path,param_subfolder)),
         "/sampling_from_post_YEAR_AGE.png"),collapse="") %>%
  ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
fcn_plot_multiple_joint_fits(sel_var="n_t_5yr", x_var = "year",
                             facet_2nd_var="n_t_5yr",# flag_aggreg_age = T,k_age = 13,
                             flag_ets_line = T,
                             list_post_sample_results=l_post_sample_results,
                             list_ets_data=l_ets_plot_multi_cntr,
                             list_mcmc_loop=l_mcmc_loop,
                             list_cntr_spec_params=l_cntr_spec_params,
                             plot_theme=standard_theme)
# SAVE
if (F) {
  paste0(with(l_mcmc_loop,c(folder_path,param_subfolder,
      "/sampling_from_post_YEAR_TSINCE.png")),collapse="") %>%
  ggsave(width=33,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# CoB?


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### plot immigr inflow
bind_rows(lapply(names(l_cntr_spec_params), function(x)
       data.frame(year=1975:2020,CoB=x,
         n_imm=rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes)[1:46]))) %>%
ggplot(aes(x=year,y=n_imm)) + facet_wrap(~CoB,scales = "free_y") +
  geom_line() + geom_point() + 
  geom_vline(data=data.frame(CoB=names(l_cntr_spec_params),max_year=1974+unlist(
    lapply(names(l_cntr_spec_params), function(x) 
          which.max(rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes)) ))),
    aes(xintercept = max_year),color="red") +
  geom_text(data=data.frame(CoB=names(l_cntr_spec_params),max_val=0.9*c(95829,45640, 20966,65215),
        max_year=1974+unlist(lapply(names(l_cntr_spec_params), function(x) 
      which.max(rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes)) ))),
    aes(label = max_year,x=max_year-2,y=max_val),color="red") +
  scale_y_continuous(limits = c(0,NA)) + xlab("") +
  theme_bw()

# SAVE
if (F) {
  ggsave(paste0(l_mcmc_loop$folder_path,"immigr_flows.png"),
         width=33,height=22,units="cm")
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

