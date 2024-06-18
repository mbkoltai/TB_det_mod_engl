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


# RUN SIMUL
# (regenerates internally the progression matrices from progression parameters )
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_param_vals=l_fit_params,
  ethn_names=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa"),
  list_foi_estimates=list(l_foi_estimates$exp_fits$arrays,
                          l_foi_estimates$estims)[[2]],
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_ets_plot_multi_cntr)
toc()

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), 
              function(xx) l_incid_age_tfrom_imm[[xx]]$LLH)) %>% sum()

# plot
l_joint_fit_captions <- fcn_joint_fit_caption_df_llh(
                list_fit_params = l_fit_params,
                list_cntr_spec_params = l_cntr_spec_params,
                joint_params = joint_CoB_UK_params,
                l_ets_plot = l_ets_plot_multi_cntr,
                k_sel_fit_pars = 4)

# PLOT for ALL ETHNIC GROUPS
log_flag=F
lapply(names(l_incid_age_tfrom_imm),
       function(xx) data.frame(l_incid_age_tfrom_imm[[xx]]$result,ethn=xx)) %>% 
  bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  group_by(ethn,year,n_t_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=n_t_5yr,y=value)) + facet_grid(ethn~year,scales="free_y") + # 
  geom_line() + 
  geom_point(data=fcn_ets_reshape_plot(sel_plot_var="n_t_5yr",
        list_ets_plot = l_ets_plot_multi_cntr), color="red",alpha=1/2) +
  geom_text(data=l_joint_fit_captions$df_llh_plot,aes(label=LLH),size=3) +
  xlab("time since entry") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",
        round(sum(unlist(lapply(names(l_cntr_spec_params),
                function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))))) ) +
  labs(caption = l_joint_fit_captions$caption_str) + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
# SAVE
if (F) {
  paste0(folder_path,"joint_fits/", 
         gsub("=","",l_joint_fit_captions$caption_str),
         ifelse(log_flag,"_LOG",""),".png") %>% 
    ggsave(width=44,height=22,units="cm")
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# simulate one group -------------------

# reassign progr matrices
l_fit_params$sigma_S_vals <- with(l_fit_params,
                     sigma_S_baseval*exp(slow_progr_expdep*(0:(joint_CoB_UK_params$n_age-1))))
l_fit_params$K_progr_slow <- matrix(0,nrow=joint_CoB_UK_params$n_dim,
                                    ncol=joint_CoB_UK_params$n_dim)
l_fit_params$K_progr_fast <- l_fit_params$K_progr_slow
diag(l_fit_params$K_progr_slow) = with(l_fit_params,-rep(sigma_S_vals,
                                          joint_CoB_UK_params$max_t/joint_CoB_UK_params$d_age))
diag(l_fit_params$K_progr_fast) = with(l_fit_params,-rep(sigma_F,joint_CoB_UK_params$n_dim))

x_sel="Bangladesh"
tic()
l_sol <- run_joint_ode_dde_model(l_pop_params=list(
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
  p_F=l_fit_params$p_F,
  sigma_S=l_fit_params$sigma_S_baseval,
  sigma_F=l_fit_params$sigma_F,
  # country-SPECIFIC fitting (FOI) params
  foi_init=l_fit_params$foi_init[[x_sel]],
  vect_foi=l_foi_estimates$estims[[x_sel]],
  # country-specific demogr/FOI params
  contact_matr=l_cntr_spec_params[[x_sel]]$cont_matr, 
  death_rate_1950=l_cntr_spec_params[[x_sel]]$death_rate_1950,
  K_death=l_cntr_spec_params[[x_sel]]$K_death,
  m_CoB_deaths_by_age=l_cntr_spec_params[[x_sel]]$m_CoB_deaths_by_age,
  birth_rate_pre1950=l_cntr_spec_params[[x_sel]]$birth_rate_pre1950,
  ann_births=l_cntr_spec_params[[x_sel]]$ann_births,
  m_inflow_total_volumes=l_cntr_spec_params[[x_sel]]$m_inflow_total_volumes,
  CoB_init_cond=l_cntr_spec_params[[x_sel]]$CoB_init_cond,
  K_emigr=l_cntr_spec_params[[x_sel]]$K_emigr,
  # functions of fitting params
  K_progr_slow=l_fit_params$K_progr_slow,
  K_progr_fast=l_fit_params$K_progr_fast)  )
toc()


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT exponential fits for FOI estimates 
# (last 6 values are repetitions of end-7th value)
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
    ggsave(filename="output/inflow_progr_immigr/mcmc/joint_fits/FOI_exp_fits.png",
           width=44,height=22,units="cm")
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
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