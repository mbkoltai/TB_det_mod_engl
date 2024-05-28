# RUN single SIMULATION
# reassign fitting params
tic()
for (k_par_name in fit_params) {
  # assign
  joint_CoB_UK_params[[k_par_name]] <- list(
    p_F=0.33, sigma_F=1/5, sigma_S_baseval=5/1e4, slow_progr_expdep=0.08,
    foi_init=0.09, foi_exp_last_yrs=1)[[k_par_name]]
}

# reassign progr matrices
joint_CoB_UK_params$sigma_S <- with(joint_CoB_UK_params,
                                    sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-1))))
diag(joint_CoB_UK_params$K_progr_slow) = (-rep(joint_CoB_UK_params$sigma_S,
                                               joint_CoB_UK_params$max_t/joint_CoB_UK_params$d_age))
diag(joint_CoB_UK_params$K_progr_fast) = (-rep(joint_CoB_UK_params$sigma_F,joint_CoB_UK_params$n_dim))
# reassign force of infection scaling
joint_CoB_UK_params$vect_foi = l_foi_estimates[[sel_eth_group]]/l_foi_estimates[[sel_eth_group]][1]
joint_CoB_UK_params$vect_foi[with(joint_CoB_UK_params,(length(vect_foi)-5):length(vect_foi))]=
  with(joint_CoB_UK_params, tail(vect_foi,6)*(foi_exp_last_yrs^(1:6)))
toc()

# RUN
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
  # country-specific demogr/FOI params
  vect_foi=joint_CoB_UK_params$vect_foi,
  contact_matr=cont_matr, 
  death_rate_1950=joint_CoB_UK_params$death_rate_1950,
  K_death=joint_CoB_UK_params$K_death,
  m_CoB_deaths_by_age=joint_CoB_UK_params$m_CoB_deaths_by_age,
  birth_rate_pre1950=joint_CoB_UK_params$birth_rate_pre1950,
  ann_births=joint_CoB_UK_params$ann_births,
  m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
  CoB_init_cond=with(joint_CoB_UK_params,CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-sim_start_yr),]),
  K_emigr=joint_CoB_UK_params$K_emigr,
  # functions of fitting params
  K_progr_slow=joint_CoB_UK_params$K_progr_slow, 
  K_progr_fast=joint_CoB_UK_params$K_progr_fast) 
  )
toc()

########################## ########################## ##########################
# create dataframe of incident cases
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=list_joint_sol[["df_dom"]],
                                              joint_params=joint_CoB_UK_params)

########################## ########################## ##########################
# PLOT
log_flag=F
fcn_plot_incid_model_ETS_tsince_age(df_incid=incid_age_tfrom_imm,
                                    df_ets=l_ets_plot$df_ets_plot,
                                    log_flag_val=log_flag, var_plot=c("t_since","age")[1],
                                    joint_params = joint_CoB_UK_params,
                                    fit_param_names=fit_params,
                                    LLH_flag=fcn_calc_log_llh(list_sol = list_joint_sol,
                                                              list_ets = l_ets_plot,
                                                              joint_params = joint_CoB_UK_params),
                                    flag_imm_scale=flag_imm_scaling,scale_year=scale_start_yr,
                                    stand_theme=standard_theme)

if (F) {
  paste0(folder_path,sel_eth_group,"/single_run_",
         paste0(c(fit_params,ifelse(flag_imm_scaling,"scalefrom","noinflowscale")), 
                c(signif(unlist(joint_CoB_UK_params[fit_params]),digits=2),
                  ifelse(flag_imm_scaling,scale_start_yr,"")), collapse=","),
         ifelse(log_flag,"_LOG",""),".png") %>%
  ggsave(width=44,height=22,units="cm")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data
# l_ets_plot = fcn_df_ETS_plot(ETS_tsince_aggr = ETS_time_since_entry_aggr,
#                              sel_eth = sel_eth_group,
#                              age_levels = levels(incid_age_tfrom_imm$age),
#                              # cob_params = joint_CoB_UK_params,
#                              joint_params = joint_CoB_UK_params)
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# flag_imm_scaling=F; scale_start_yr=2004
# joint_CoB_UK_params <- list()
# joint_CoB_UK_params$max_agelim <- 90
# joint_CoB_UK_params$age_resol <- 2.5
# # immigration data (`immigr_agedistrib_aggr`) has coarser age brackets
# # than model -> need to repeat these input values
# joint_CoB_UK_params$age_rep_struct <- c(6,rep(4,6),6)
# # years after immigration during which there is fast emigration
# joint_CoB_UK_params$val_fast_emigr_dur <- 5
# 
# joint_CoB_UK_params$LT_emigr <- 1 # if set to 2 -> no LT emigration
# # params in country of origin
# source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
# # further parameters to assign
# assign_pars <- c("n_age","d_age","p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
#                  "vect_foi","foi_init","foi_exp_last_yrs","k_recov","k_TB_death")


# build the list
# source("inflow_progr_immigr/functions/construc_param_list.R")
# load contact matrix for country of orig
# source("inflow_progr_immigr/functions/contact_matrix.R")
# INCLUDE forcing functions in `params` list
# scale up to account for immigr from other countries?
# flag_imm_scaling=F; scale_start_yr=ifelse(flag_imm_scaling,2000,NA)
# source("inflow_progr_immigr/functions/params_forcing_functions.R")

#
# COUNTRY of ORIGIN POPUL model (DON'T NEED TO RERUN THIS)
# source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")
# joint_CoB_UK_params$time_step=1
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# JOINT MODEL: cntr of origin + immigration + progression in UK
