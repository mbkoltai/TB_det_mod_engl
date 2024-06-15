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
l_fit_params = list(p_F=0.22, sigma_F=0.2, 
                    sigma_S_baseval=6.5/1e4, slow_progr_expdep=0.05,
                    foi_init=list("India"=0.31,"Pakistan"=0.33,
                                  "Bangladesh"=0.094,"Sub_Saharan_Africa"=0.28),
                    foi_exp_last_yrs=list("India"=1,"Pakistan"=1,
                                          "Bangladesh"=1,"Sub_Saharan_Africa"=1))

# exponential fits (last 6 values are repetitions of end-7th value)
# PLOT
if (F) {
  bind_rows(l_foi_estimates$exp_fits$arrays) %>% 
    mutate(year=1950:2020,type="exp_fit") %>%
    pivot_longer(!c(year,type)) %>%
    ggplot(aes(x=year,y=value,)) + facet_wrap(~name,scales = "free_y") +
    geom_line() + 
    geom_point(data=bind_rows(l_foi_estimates$estims) %>% 
                 mutate(year=1950:2020,type="estim") %>%
                 pivot_longer(!c(year,type)),
               aes(x=year,y=value),alpha=1/2) + 
    geom_line(data=bind_rows(l_foi_estimates$estims) %>% 
                mutate(year=1950:2020,type="estim") %>%
                pivot_longer(!c(year,type)),
              aes(x=year,y=value),alpha=1/2) +
    xlab("") + ylab("FOI") +
    theme_bw() + standard_theme
  if (F) {
    ggsave(filename="output/inflow_progr_immigr/mcmc/FOI_exp_fits.png",
           width=44,height=22,units="cm")
  }
}

# this function regenerates the progression matrices from the progression parameters
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_param_vals=l_fit_params,
  ethn_names=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa"),
  list_foi_estimates=l_foi_estimates$exp_fits$arrays, # l_foi_estimates
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_ets_plot_multi_cntr)
toc()

########################## ########################## ##########################
########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), function(xx) l_incid_age_tfrom_imm[[xx]]$LLH)) %>% sum()

# plot
caption_str=paste0( paste0(joint_CoB_UK_params$fit_param_names[1:4],"=",
                           signif(unlist(
                             l_fit_params[joint_CoB_UK_params$fit_param_names[1:4]]),digits=2),
                           collapse=","),
                    ",",ifelse(joint_CoB_UK_params$flag_imm_scaling,
                               "scalefrom","noinflowscale"),
                    ifelse(joint_CoB_UK_params$flag_imm_scaling,
                           joint_CoB_UK_params$scale_start_yr,""), collapse=",")
df_llh_plot = data.frame(year=2006,n_t_5yr=30,
                         ethn=gsub("-Afr","\nAfr",
                                   gsub("_","-",names(l_cntr_spec_params))),
                         LLH=paste0("LLH=",
                                    round(unlist(lapply(names(l_cntr_spec_params),
           function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))),"\n",
                                    "foi=",unlist(l_fit_params$foi_init)),
                         value=0.8*unlist(lapply(names(l_ets_plot_multi_cntr), 
                                                 function(x) 
           max((l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
           group_by(year,n_t_5yr) %>% 
            summarise(value=sum(value)))$value) )))
# unlist(lapply(names(l_incid_age_tfrom_imm), 
#                    function(x) max((l_incid_age_tfrom_imm[[x]]$result %>% 
#                          group_by(year,n_t_5yr) %>% summarise(value=sum(value)))$value) ))
# PLOT for ALL ETHNIC GROUPS
log_flag=F
lapply(names(l_incid_age_tfrom_imm),
       function(xx) data.frame(l_incid_age_tfrom_imm[[xx]]$result,ethn=xx)) %>% 
  bind_rows() %>%
  filter(year %in% 2006:2018) %>%
  group_by(ethn,year,n_t_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
  ggplot(aes(x=n_t_5yr,y=value)) + facet_grid(ethn~year,scales="free_y") + # 
  geom_line() + 
  geom_point(data=lapply(names(l_ets_plot_multi_cntr), function(xx) 
    data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
      bind_rows() %>% filter(n_t_5yr<55) %>% 
      group_by(ethn,year,n_t_5yr) %>%
      summarise(value=sum(value)) %>%
      mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), 
    color="red",alpha=1/2) +
  geom_text(data=df_llh_plot,aes(label=LLH),size=3) +
  xlab("time since entry") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",
                       round(sum(unlist(lapply(names(l_cntr_spec_params),
                                               function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))))) ) +
  labs(caption = caption_str) + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  paste0(folder_path,"joint_fits/", gsub("=","",caption_str),
         ifelse(log_flag,"_LOG",""),".png") %>% ggsave(width=44,height=22,units="cm")
}

# PLOT for ONE GROUP
x_sel=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[3]
fcn_plot_incid_model_ETS_tsince_age(
  df_incid=l_incid_age_tfrom_imm[[x_sel]]$result,
  df_ets=l_ets_plot_multi_cntr[[x_sel]]$df_ets_plot,
  log_flag_val=F, var_plot=c("t_since","age")[1],
  joint_params = c(l_fit_params[joint_CoB_UK_params$fit_param_names[1:4]],
                   l_fit_params$foi_init[[x_sel]],l_fit_params$foi_exp_last_yrs[[x_sel]],
                   sel_eth_group=x_sel),
  fit_param_names=joint_CoB_UK_params$fit_param_names,
  LLH_flag=l_incid_age_tfrom_imm[[x_sel]]$LLH,
  stand_theme=standard_theme)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# joint_CoB_UK_params[joint_CoB_UK_params$fit_params] <- list(p_F=0.4,
#                                         sigma_F=1/3,
#                                         sigma_S_baseval=5/1e4,
#                                         slow_progr_expdep=0.12,
#                                         foi_init=0.1, foi_exp_last_yrs=1)
#
# plot(1950:2020,l_foi_estimates$estims[[1]],xlab="",ylab="FOI",
#      col=c("black","red","blue","darkgreen")[1],ylim=c(0,0.033))
# lapply(2:length(l_foi_estimates$estims), function(x) 
#   lines(1950:2020,l_foi_estimates$estims[[x]],
#         col=c("black","red","blue","darkgreen")[x],type="b") )
# lapply(1:length(l_foi_estimates$exp_fits$arrays), function(x) 
#   lines(1950:2020,l_foi_estimates$exp_fits$arrays[[x]],
#         col=c("black","red","blue","darkgreen")[x]) )