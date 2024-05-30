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
# reassign the fitting params

# assign
joint_CoB_UK_params[joint_CoB_UK_params$fit_params] <- list(p_F=0.4,
                                        sigma_F=1/3,
                                        sigma_S_baseval=5/1e4,
                                        slow_progr_expdep=0.12,
                                        foi_init=0.1, foi_exp_last_yrs=1)

# reassign progr matrices
joint_CoB_UK_params$sigma_S <- with(joint_CoB_UK_params, sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-1))))
diag(joint_CoB_UK_params$K_progr_slow) = with(joint_CoB_UK_params,-rep(sigma_S,max_t/d_age))
diag(joint_CoB_UK_params$K_progr_fast) = with(joint_CoB_UK_params,-rep(sigma_F,n_dim))

# RUN
l_incid_age_tfrom_imm <- list(); l_ets_plot_multi_cntr <- list()

for (x in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {
  joint_CoB_UK_params$sel_eth_group=x
  message(x)
  # foi can be country specific
  # joint_CoB_UK_params$foi_init = 
  # joint_CoB_UK_params$foi_exp_last_yrs = 
  # reassign force of infection scaling
  joint_CoB_UK_params$vect_foi = l_foi_estimates[[joint_CoB_UK_params$sel_eth_group]]/
    l_foi_estimates[[joint_CoB_UK_params$sel_eth_group]][1]
  joint_CoB_UK_params$vect_foi[with(joint_CoB_UK_params,(length(vect_foi)-5):length(vect_foi))]=
    with(joint_CoB_UK_params, tail(vect_foi,6)*(foi_exp_last_yrs^(1:6)))
    
tic()
list_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
  # universal params
  t_step=1,
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=joint_CoB_UK_params$d_age,
  n_age=joint_CoB_UK_params$n_age,
  k_recov=joint_CoB_UK_params$k_recov,
  k_TB_death=joint_CoB_UK_params$k_TB_death,
  sim_start_yr=joint_CoB_UK_params$sim_start_yr,
  sim_end_yr=joint_CoB_UK_params$sim_end_yr,
  data_start_year=joint_CoB_UK_params$data_start_year,
  n_switch_yr=joint_CoB_UK_params$n_switch_yr,
  n_init_infect=1e3,
  K_age=joint_CoB_UK_params$K_age,
  # country-INDEPENDENT fitting params
  p_F=joint_CoB_UK_params$p_F,
  sigma_S=joint_CoB_UK_params$sigma_S,
  sigma_F=joint_CoB_UK_params$sigma_F,
  # country-SPECIFIC fitting (FOI) params
  foi_init=joint_CoB_UK_params$foi_init,
  vect_foi=joint_CoB_UK_params$vect_foi,
  # country-specific demogr/FOI params
  contact_matr=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$cont_matr, 
  death_rate_1950=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$death_rate_1950,
  K_death=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$K_death,
  m_CoB_deaths_by_age=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$m_CoB_deaths_by_age,
  birth_rate_pre1950=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$birth_rate_pre1950,
  ann_births=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$ann_births,
  m_inflow_total_volumes=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$m_inflow_total_volumes,
  CoB_init_cond=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$CoB_init_cond,
  K_emigr=l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$K_emigr,
  # functions of fitting params
  K_progr_slow=joint_CoB_UK_params$K_progr_slow, 
  K_progr_fast=joint_CoB_UK_params$K_progr_fast)
)
toc()

##########################
# create dataframe of incident cases
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=list_joint_sol$df_dom,
                                               joint_params=joint_CoB_UK_params)
l_incid_age_tfrom_imm[[joint_CoB_UK_params$sel_eth_group]][["result"]]=incid_age_tfrom_imm
# load data
l_ets_plot_multi_cntr[[joint_CoB_UK_params$sel_eth_group]] = fcn_df_ETS_plot(
  ETS_tsince_aggr = joint_CoB_UK_params$ETS_time_since_entry_aggr,
  sel_eth = joint_CoB_UK_params$sel_eth_group,
  age_levels = levels(incid_age_tfrom_imm$age),
  joint_params = joint_CoB_UK_params)

########################## 

l_incid_age_tfrom_imm[[joint_CoB_UK_params$sel_eth_group]][["LLH"]] = fcn_calc_log_llh(
                 list_sol = list_joint_sol,
                 list_ets = l_ets_plot_multi_cntr[[joint_CoB_UK_params$sel_eth_group]],
                 joint_params = joint_CoB_UK_params)

}
# END of LOOP

########################## ########################## ##########################
########################## ########################## ##########################
########################## ########################## ##########################
# PLOT for ONE GROUP

x_sel=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[3]
fcn_plot_incid_model_ETS_tsince_age(
  df_incid=l_incid_age_tfrom_imm[[x_sel]]$result,
  df_ets=l_ets_plot_multi_cntr[[x_sel]]$df_ets_plot,
  log_flag_val=F, var_plot=c("t_since","age")[1],
  joint_params = c(joint_CoB_UK_params[joint_CoB_UK_params$fit_params],sel_eth_group=x_sel),
  fit_param_names=joint_CoB_UK_params$fit_params,
  LLH_flag=l_incid_age_tfrom_imm[[x_sel]]$LLH,
  stand_theme=standard_theme)

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), function(xx) l_incid_age_tfrom_imm[[xx]]$LLH)) # %>% sum()

# plot
caption_str=paste0( paste0(joint_CoB_UK_params$fit_params,"=",
         signif(unlist(joint_CoB_UK_params[joint_CoB_UK_params$fit_params]),digits=2),collapse=","),
      ",",ifelse(joint_CoB_UK_params$flag_imm_scaling, "scalefrom","noinflowscale"),
         ifelse(joint_CoB_UK_params$flag_imm_scaling, joint_CoB_UK_params$scale_start_yr,""), 
         collapse=",")
# create plot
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
  geom_point(data=lapply(names(l_ets_plot_multi_cntr),
                 function(xx) data.frame(l_ets_plot_multi_cntr[[xx]]$df_ets_plot,ethn=xx)) %>%
               bind_rows() %>% filter(n_t_5yr<55) %>% 
               group_by(ethn,year,n_t_5yr) %>%
               summarise(value=sum(value)) %>%
               mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))), color="red",alpha=1/2) +
  geom_text(data=data.frame(year=2006,n_t_5yr=35,
                            ethn=gsub("-Afr","\nAfr",gsub("_","-",names(l_cntr_spec_params))),
              LLH=round(unlist(lapply(names(l_cntr_spec_params),
                function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))),value=200),aes(label=LLH)) +
  xlab("time since entry") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",
    round(sum(unlist(lapply(names(l_cntr_spec_params), function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))))) ) +
  labs(caption = caption_str) + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
                                      strip.text=element_text(size=13))
# SAVE
if (F) {
paste0(folder_path,"joint_fits/", gsub("=","",caption_str),
       ifelse(log_flag,"_LOG",""),".png") %>% ggsave(width=44,height=22,units="cm")
}
