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
  tic(); joint_dde_sol <- run_joint_model(t_min=1+(1/joint_CoB_UK_params$time_step),
                                          t_max_val=t_max,
                                          joint_params=joint_CoB_UK_params,
                                          orig_cntr_params=all_params_mcmc,
                                          df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
                                          contact_matr=cont_matr); toc()
  # check that there are no NaNs
  all(!is.nan(joint_dde_sol))
  # create dataframe of incident cases from `joint_dde_sol`
  incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output = joint_dde_sol,
                          joint_params = joint_CoB_UK_params,CoB_params=all_params_mcmc  )
  message(paste0("#### ",k_cntr,"/",length(n_samples[[sample_type]]),"th iter ####"))
  list_incid_age_tfrom_imm[[k_cntr]] = incid_age_tfrom_imm
}
