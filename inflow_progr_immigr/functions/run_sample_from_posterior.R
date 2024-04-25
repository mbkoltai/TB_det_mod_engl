list_incid_age_tfrom_imm=list()
# n_row_post=

n_samples <- list(
  "all"=1:nrow( (df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] ),
  "n_random"=sample(x=1:nrow((df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] ),
                            size=n_size))
k_cntr=0
for (k_sel_row in n_samples[[sample_type]]) {
  k_cntr=k_cntr+1
  all_params_mcmc[fit_params] <- unlist( (
    (df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),])[k_sel_row,fit_params])
  # regenerate slow progr rates
  all_params_mcmc$sigma_S = fcn_sigmaS_vals(baseval=all_params_mcmc$sigma_S_baseval,
                                            slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
                                            n_age=all_params_mcmc$n_age,
                                            slow_progr_age=all_params_mcmc$slow_progr_age)
  # scaling down last years
  all_params_mcmc$vect_foi[with(all_params_mcmc,(length(vect_foi)-5):length(vect_foi))]=
    tail(all_params_mcmc$vect_foi,6)*all_params_mcmc$foi_exp_last_yrs^(1:6)
  
  ### ### ### ### ### ### ### 
  # scale down if sigma_S too big
  if (max(all_params_mcmc$sigma_S)>1/2) {
    message("RESCALE!")
    all_params_mcmc$sigma_S_baseval = all_params_mcmc$sigma_S_baseval*(0.5/max(all_params_mcmc$sigma_S))
    all_params_mcmc$sigma_S = fcn_sigmaS_vals(baseval=all_params_mcmc$sigma_S_baseval,
                                              slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
                                              n_age=all_params_mcmc$n_age,
                                              slow_progr_age=all_params_mcmc$slow_progr_age) }
  diag(joint_CoB_UK_params$K_progr_slow)=(-rep(all_params_mcmc$sigma_S,
                                               joint_CoB_UK_params$max_t/all_params_mcmc$d_age))
  diag(joint_CoB_UK_params$K_progr_fast)=(-rep(all_params_mcmc$sigma_F,
                                               joint_CoB_UK_params$n_dim))
  ### ### ### ### ### ### ### 
  tic()
  m_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
    t_step=1, # joint_CoB_UK_params$time_step
    n_dim=joint_CoB_UK_params$n_dim,
    d_age=all_params_mcmc$d_age,
    n_age=all_params_mcmc$n_age,
    p_F=all_params_mcmc$p_F,
    sigma_S=all_params_mcmc$sigma_S,
    sigma_F=all_params_mcmc$sigma_F,
    k_recov=all_params_mcmc$k_recov,
    k_TB_death=all_params_mcmc$k_TB_death,
    sim_start_yr=all_params_mcmc$sim_start_yr,
    sim_end_yr=all_params_mcmc$sim_end_yr,
    m_CoB_deaths_by_age=all_params_mcmc$m_CoB_deaths_by_age,
    data_start_year=joint_CoB_UK_params$data_start_year,
    n_switch_yr=all_params_mcmc$n_switch_yr,
    foi_init=all_params_mcmc$foi_init,
    vect_foi=all_params_mcmc$vect_foi,
    death_rate_1950=all_params_mcmc$death_rate_1950,
    birth_rate_pre1950=all_params_mcmc$birth_rate_pre1950,
    ann_births=all_params_mcmc$ann_births,
    K_progr_slow=joint_CoB_UK_params$K_progr_slow,
    K_progr_fast=joint_CoB_UK_params$K_progr_fast,
    K_age=joint_CoB_UK_params$K_age,
    K_emigr=joint_CoB_UK_params$K_emigr,
    K_death=joint_CoB_UK_params$K_death,
    m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
    CoB_init_cond=CoB_pop_dyn[nrow(CoB_pop_dyn)-
                                with(all_params_mcmc,sim_end_yr-sim_start_yr),], 
    contact_matr = cont_matr, n_init_infect=1e3) )[["df_dom"]]
  toc()
  # check that there are no NaNs
  all(!is.nan(m_joint_sol))
  # create dataframe of incident cases from `joint_dde_sol`
  incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output = m_joint_sol,
                          joint_params = joint_CoB_UK_params,
                          CoB_params=all_params_mcmc,
                          age_res = age_resol,age_upp_lim = max_agelim )
  message(paste0("#### ",k_cntr,"/",length(n_samples[[sample_type]]),"th iter ####"))
  list_incid_age_tfrom_imm[[k_cntr]] = incid_age_tfrom_imm
}


# joint_dde_sol <- run_joint_model(t_min=1+(1/joint_CoB_UK_params$time_step),
#                                         t_max_val=t_max,
#                                         joint_params=joint_CoB_UK_params,
#                                         orig_cntr_params=all_params_mcmc,
#                                         df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
#                                         contact_matr=cont_matr)