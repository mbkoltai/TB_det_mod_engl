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

# load ETS data
l_ets_plot_multi_cntr <- list()
for (x in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {
  l_ets_plot_multi_cntr[[x]] = fcn_df_ETS_plot(
    ETS_tsince_aggr = joint_CoB_UK_params$ETS_time_since_entry_aggr,
    sel_eth = x, joint_params = joint_CoB_UK_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# assign the fitting params
l_fit_params = list(p_F=0.2, sigma_F=0.2, 
                    sigma_S_baseval=6.5/1e4, slow_progr_expdep=0.05,
                    foi_init=list("India"=0.3,"Pakistan"=0.33,
                                  "Bangladesh"=0.095,"Sub_Saharan_Africa"=0.27),
                    foi_exp_last_yrs=list("India"=1,"Pakistan"=1,
                                          "Bangladesh"=1,"Sub_Saharan_Africa"=1))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
niter=5000
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=niter, 
             ncol=length(c(names(unlist(l_fit_params)),
              paste0("LLH.",names(l_ets_plot_multi_cntr)), 
              "prior_LLH","LLH_sum", "post_LLH","ACCEPT")) ) )
colnames(df_mcmc_params) <- c(names(unlist(l_fit_params)),
              paste0("LLH.",names(l_ets_plot_multi_cntr)), 
              "prior_LLH","LLH_sum", "post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,names(unlist(l_fit_params))] <- c(unlist(l_fit_params))
df_mcmc_params$ACCEPT[1]=T
class(df_mcmc_params$ACCEPT)="logical"

# upper limits of parameters
l_prior_vals=list()
# mean values for priors
l_prior_vals$means = unlist(c((
  df_mcmc_params[1,-((ncol(df_mcmc_params)-2):ncol(df_mcmc_params))]) )) 
# upper limits for some parameters
l_prior_vals$param_upper_lims = c("p_F"=1,"slow_progr_expdep"=1/5,
                                  "foi_init"=0.5,"foi_exp_last_yrs"=1.1)
#
# standard deviations of the proposal distribution
l_prior_vals$SD=l_prior_vals$means/30; names(l_prior_vals$SD)=names(l_prior_vals$means)
# allow FOI to change in last 6 yrs when we have no data?
if (T){
  l_prior_vals$SD[grepl("foi_exp",names(l_prior_vals$SD))]=0.5/100
  } else { l_prior_vals$SD[grepl("foi_exp",names(l_prior_vals$SD))]=0 }

### ### ### ### ### ### ### ### ### ### ### ### 

l_mcmc_loop <- list()
l_mcmc_loop$fit_col_names <- with(joint_CoB_UK_params,
                                  c(fit_param_names[1:4],
                                    paste0(fit_param_names[5],".",
                                           names(l_ets_plot_multi_cntr)), 
                                    paste0(fit_param_names[6],".",
                                           names(l_ets_plot_multi_cntr)) ))
# RUN THE LOOP
source("inflow_progr_immigr/functions/run_joint_fit_mcmc_loop.R")

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results 

if (T) {
  write_csv(df_mcmc_params, 
            file=paste0(folder_path,"joint_fits/df_mcmc_params_",
                        paste0("priors",
                               paste0(signif(with(l_prior_vals,
                                                  means[!grepl("LLH|foi_exp",names(means))]),
                                             digits=2),collapse="_")), 
                        ifelse(joint_CoB_UK_params$flag_imm_scaling,
                               paste0("inflowscale",
                                      joint_CoB_UK_params$scale_start_yr),
                               "noscaleinflow"),".csv") )
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH") 
# select burn-in threshold
l_mcmc_loop$n_burn_in=round(0.2*sum(df_mcmc_params$ACCEPT,na.rm=T))
abline(v=l_mcmc_loop$n_burn_in,col="red")
# mean of accepted params, folder names...
l_mcmc_loop <- fcn_create_l_mcmc_loop(list_mcmc_loop = l_mcmc_loop,
                       df_mcmc_results = df_mcmc_params,
                       joint_par=joint_CoB_UK_params,
                       k_fit_pars_name = 8)
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# save mcmc evolution
if(F) {
  png(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,"/mcmc_thread_llh.png"),
         width=33,height=23,units="cm",res = 100)
  plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH")
  abline(v=l_mcmc_loop$n_burn_in,col="red")
  dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# histograms of parameters (what logLLH cutoff?)
source("inflow_progr_immigr/functions/plot_mcmc_posterior_histogr.R",print.eval=T)
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",
          l_mcmc_loop$param_subfolder,"/param_histograms.png"),
         width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# caterpillar plot
source("inflow_progr_immigr/functions/plot_mcmc_trace_caterpillar.R",print.eval=T)
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",
          l_mcmc_loop$param_subfolder,"/param_traces.png"),
            width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# correlations? scatter plots

if (F) {
  ifelse( loadedNamespaces() %in% "psych", "",  library(psych) )
  png(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,"/corr_plots.png"),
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

df_sel = (df_mcmc_params[,c(l_mcmc_loop$fit_col_names,"post_LLH","ACCEPT")] %>% 
            mutate(n_it=row_number()) %>% filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),]

l_post_sample_results <- list(); k_ct=0
for (k_par in sample(1:nrow(df_sel),size = min(c(40,round(nrow(df_sel)/2))) ) ) {
  k_ct=k_ct+1
  message(paste0(k_ct,"/",min(c(40,round(nrow(df_sel)/2)))))
  l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
    joint_params=joint_CoB_UK_params,
    fit_param_vals=list(
      p_F=df_sel$p_F[k_par], 
      sigma_F=df_sel$sigma_F[k_par], 
      sigma_S_baseval=df_sel$sigma_S_baseval[k_par], 
      slow_progr_expdep=df_sel$slow_progr_expdep[k_par],
      foi_init=list("India"=df_sel$foi_init.India[k_par],
                    "Pakistan"=df_sel$foi_init.Pakistan[k_par], 
                    "Bangladesh"=df_sel$foi_init.Bangladesh[k_par],
                    "Sub_Saharan_Africa"=df_sel$foi_init.Sub_Saharan_Africa[k_par]),
      foi_exp_last_yrs=list(
        list(
          "India"=df_sel$foi_exp_last_yrs.India[k_par],
          "Pakistan"=df_sel$foi_exp_last_yrs.Pakistan[k_par], 
          "Bangladesh"=df_sel$foi_exp_last_yrs.Bangladesh[k_par],
          "Sub_Saharan_Africa"=df_sel$foi_exp_last_yrs.Sub_Saharan_Africa[k_par]),
        list("India"=1, "Pakistan"=1, 
             "Bangladesh"=1, "Sub_Saharan_Africa"=1))[[
               ifelse(any(is.na(df_sel$foi_exp_last_yrs.India)),2,1) ]]
      ),
    ethn_names=names(l_ets_plot_multi_cntr),
    list_foi_estimates=l_foi_estimates$estims,
    list_cntr_spec_params=l_cntr_spec_params,
    list_ets_all_cntrs=l_ets_plot_multi_cntr)
  
  l_post_sample_results[[k_ct]] = bind_rows(
    lapply(names(l_incid_age_tfrom_imm), function(x) 
      data.frame(l_incid_age_tfrom_imm[[x]]$result,ethn=x,k_it=k_par)))
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by TIME SINCE ENTRY (facets by year, x-axis t since entry)
log_flag=F
l_post_sample_results %>% bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  group_by(ethn,year,n_t_5yr,k_it) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=n_t_5yr,y=value)) + facet_grid(ethn~year,scales="free_y") + # 
  geom_line(aes(group = k_it),alpha=1/3) + # color="darkgrey",
  geom_point(data=lapply(names(l_ets_plot_multi_cntr), function(xx) 
                         data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
               bind_rows() %>% filter(n_t_5yr<55) %>% 
               group_by(ethn,year,n_t_5yr) %>%
               summarise(value=sum(value)) %>%
               mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), 
             color="red",alpha=1/2) +
  xlab("time since entry") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",round(mean(df_sel$post_LLH[
    unique((l_post_sample_results %>% bind_rows())$k_it)])) ) ) +
  labs(caption=gsub("foi_init.India=","\nfoi_init.India=",
                gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
                   l_mcmc_loop$param_caption))) + 
  theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,"/sampling_from_post.png"),
         width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by AGE (facets by years, x-axis age)
log_flag=F
l_post_sample_results %>% bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  group_by(ethn,year,age,k_it) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=age,y=value)) + facet_grid(ethn~year,scales="free_y") + # 
  geom_line(aes(group = k_it),alpha=1/3) + # color="darkgrey",
  geom_point(data=lapply(names(l_ets_plot_multi_cntr), function(xx) 
    data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
      bind_rows() %>% # filter(n_t_5yr<55) %>% 
      group_by(ethn,year,age) %>%
      summarise(value=sum(value)) %>%
      mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), 
    color="red",alpha=1/2) + # geom_text(data=df_llh_plot,aes(label=LLH),size=3) +
  xlab("age") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",round(mean(df_sel$post_LLH[
    unique((l_post_sample_results %>% bind_rows())$k_it)])) ) ) +
  labs(caption = gsub("foi_init.India=","\nfoi_init.India=",
                      gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
                           l_mcmc_loop$param_caption))) + 
  scale_x_discrete(breaks=show_every_nth(n=3)) +
  theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,
                "/sampling_from_post_AGE.png"),width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
log_flag=F
l_post_sample_results %>% bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  mutate(age=factor(ifelse(age_5yr>15,"75+",as.character(age)),
                    levels=c(levels(l_ets_plot_multi_cntr$India$df_ets_plot$age)[1:15],"75+"))) %>%
  group_by(ethn,year,age,k_it) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=year,y=value)) + 
  facet_grid(ethn~age,scales="free_y") + # 
  geom_line(aes(group = k_it),alpha=1/3) + # color="darkgrey",
  geom_point(data=lapply(names(l_ets_plot_multi_cntr), function(xx) 
    data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
      bind_rows() %>% 
      mutate(age=factor(ifelse(as.numeric(age)>15,"75+",as.character(age)),
                    levels=c(levels(l_ets_plot_multi_cntr$India$df_ets_plot$age)[1:15],"75+") )) %>%
      group_by(ethn,year,age) %>%
      summarise(value=sum(value)) %>%
      mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), 
    color="red",alpha=1/2) + # geom_text(data=df_llh_plot,aes(label=LLH),size=3) +
  xlab("") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",round(mean(df_sel$post_LLH[
    unique((l_post_sample_results %>% bind_rows())$k_it)])) ) ) +
  labs(caption = gsub("foi_init.India=","\nfoi_init.India=",
                      gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
                           l_mcmc_loop$param_caption))) +
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,
                "/sampling_from_post_year_AGE.png"),
         width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by year & Age (facets by age, x-axis year)
log_flag=F
l_post_sample_results %>% bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  group_by(ethn,year,n_t_5yr,k_it) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=year,y=value)) + 
  facet_grid(ethn~n_t_5yr,scales="free_y") + # 
  geom_line(aes(group = k_it),alpha=1/3) + # color="darkgrey",
  geom_point(data=lapply(names(l_ets_plot_multi_cntr), function(xx) 
    data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
      bind_rows() %>% filter(n_t_5yr<55) %>% 
      group_by(ethn,year,n_t_5yr) %>%
      summarise(value=sum(value)) %>%
      mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), 
    color="red",alpha=1/2) + # geom_text(data=df_llh_plot,aes(label=LLH),size=3) +
  xlab("") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",round(mean(df_sel$post_LLH[
    unique((l_post_sample_results %>% bind_rows())$k_it)])) ) ) +
  labs(caption = gsub("foi_init.India=","\nfoi_init.India=",
                      gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
                           l_mcmc_loop$param_caption))) +
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=8),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  ggsave(paste0(folder_path,"joint_fits/",l_mcmc_loop$param_subfolder,
         "/sampling_from_post_YEAR_tsince.png"),
         width=33,height=16,units="cm")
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
  ggsave(paste0(folder_path,"joint_fits/immigr_flows.png"),
         width=33,height=16,units="cm")
}
