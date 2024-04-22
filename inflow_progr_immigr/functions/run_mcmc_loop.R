# MCMC chain

for (k_val in 1:niter){
  
  # propose new params
  if (k_val==1) {
    k_acc=0; k_nan=0
    currentx = unlist(c(df_mcmc_params[k_val,fit_params]))
    proposedx=currentx 
            } else {
      currentx = last_accepted_pars; names(currentx)=fit_params
      proposedx = exp( rnorm(n=length(currentx),
                             mean=log(last_accepted_pars),
                             sd=prop_dist_SD_vector )) }
  
  # CAP some params to avoid nonsensical values
  # p_F (cannot be <0 or >1)
  if (proposedx[names(currentx) %in% "p_F"]>1) {
    proposedx[names(currentx) %in% "p_F"]=param_upper_lims["p_F"] } 
  # slow_progr_expdep
  if (proposedx[names(currentx) %in% "slow_progr_expdep"] >
      param_upper_lims["slow_progr_expdep"] ) {
    proposedx[names(currentx) %in% "slow_progr_expdep"]=param_upper_lims["slow_progr_expdep"]
    } # if (proposedx[4]==0) {proposedx[4]=0.01}
  # foi_init
  if (proposedx[names(currentx) %in% "foi_init"] > param_upper_lims["foi_init"]) {
    proposedx[names(currentx) %in% "foi_init"]=param_upper_lims["foi_init"]
    } # if (proposedx[5]==0) {proposedx[5]=0.01}
  
  # assign parameters
  all_params_mcmc[fit_params]=proposedx
  # recreate sigma_S vector
  all_params_mcmc$sigma_S = fcn_sigmaS_vals(
                baseval=all_params_mcmc$sigma_S_baseval,
                slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
                n_age=all_params_mcmc$n_age,
                slow_progr_age=all_params_mcmc$slow_progr_age)
  # rescale foi in last 6 years
  all_params_mcmc$vect_foi=cntr_orig_params$vect_foi
  all_params_mcmc$vect_foi[with(all_params_mcmc,(length(vect_foi)-5):length(vect_foi))]=
    tail(all_params_mcmc$vect_foi,6)*all_params_mcmc$foi_exp_last_yrs^(1:6)
  # max of slow progression should not be larger than ...
  if (max(all_params_mcmc$sigma_S)>1/2) {
    message(paste0("scale down baseline sigma_S (",k_val,")"))
    # r_scale=max(all_params_mcmc$sigma_S)/all_params_mcmc$sigma_F
    all_params_mcmc$sigma_S_baseval = all_params_mcmc$sigma_S_baseval*(
                              0.5/max(all_params_mcmc$sigma_S))
    all_params_mcmc$sigma_S = fcn_sigmaS_vals(
      baseval=all_params_mcmc$sigma_S_baseval,
      slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
      n_age=all_params_mcmc$n_age,
      slow_progr_age=all_params_mcmc$slow_progr_age)
    proposedx[fit_params %in% "sigma_S_baseval"]=all_params_mcmc$sigma_S_baseval
  }
  # re-build progression matrices
  diag(joint_CoB_UK_params$K_progr_slow) = (-rep(all_params_mcmc$sigma_S,
                                               joint_CoB_UK_params$max_t/all_params_mcmc$d_age))
  diag(joint_CoB_UK_params$K_progr_fast) = (-rep(all_params_mcmc$sigma_F,joint_CoB_UK_params$n_dim))
  # run model
  # joint_CoB_UK_params$time_step=1/2; n_init_inf=1e3
  joint_dde_sol <- run_joint_model(
    t_min=1+(1/joint_CoB_UK_params$time_step),
    t_max_val=with(cntr_orig_params,
                   length(sim_end_yr:sim_start_yr))/joint_CoB_UK_params$time_step,
                                   joint_params=joint_CoB_UK_params,
                                   orig_cntr_params=all_params_mcmc,
                                   cntr_orig_pop_dyn=CoB_pop_dyn,
                                   contact_matr=cont_matr,
                                   n_init_infect=1e3)
  
  if (any(joint_dde_sol<0)) { "Negative values in output" }
  if (any(is.nan(joint_dde_sol))) {
    k_nan=k_nan+1
    df_mcmc_params[k_val,fit_params]=proposedx
    message( paste0("*** NaN in output! *** ",
                   " (",k_nan,"/",k_val,")",
                   paste0(" (params: ", paste0(signif(df_mcmc_params[k_val,fit_params],digits=3),
                             collapse=","),")") ) )
  } else {
    # reshape output
    matr_model <- fnc_reshape_modeloutput_matrix(
      model_output=joint_dde_sol, param_list=list(
        n_dim=joint_CoB_UK_params$n_dim,
        n_age=joint_CoB_UK_params$n_age,
        sigma_S=all_params_mcmc$sigma_S,
        sigma_F=all_params_mcmc$sigma_F),
      row_inds=l_ets_plot$ets_row_inds)
    
    # LIKELIHOOD CALCULATION
    log_llh = dpois(x=c( as.matrix(
      (l_ets_plot$matr_ets %>% filter(n_t_since_imm<=joint_CoB_UK_params$max_t/5))[,-(1:2)]) ),
          lambda=c(matr_model),log=T) # sum(,na.rm = T)
    df_mcmc_params[k_val,"LLH"] = sum(log_llh[!is.infinite(log_llh)],na.rm=T)
    # posterior probability
    prior_LLH = sum(log(prior_prob(proposedx,
                                   prior_means=prior_vals$means, 
                                   prior_SD=prior_vals$SD,
                                   param_up_lims=param_upper_lims)))
    df_mcmc_params[k_val,"post_LLH"] = df_mcmc_params[k_val,"LLH"] + prior_LLH
    if (is.infinite(prior_LLH) | is.na(prior_LLH) | is.nan(prior_LLH)) {
      message("parameter likelihood wrt prior non-numeric!")
    }
    # score
    if (k_val==1) { A=1 } else {
      A = exp( df_mcmc_params[k_val,"post_LLH"] - last_accepted_post_LLH) }
    # fill in current params
    df_mcmc_params[k_val,fit_params]=proposedx
    if (runif(1)<A & !is.na(A)) {
      k_acc=k_acc+1
      last_accepted_pars <- proposedx
      last_accepted_post_LLH = df_mcmc_params[k_val,"post_LLH"]
      df_mcmc_params$ACCEPT[k_val] = T
      message(paste0("accept (",k_acc,"/",k_val,"). LLH: ",
              round(df_mcmc_params[k_val,"post_LLH"],1), " (params: ",
              paste0(signif(df_mcmc_params[k_val,fit_params],digits=3),collapse=","),")") )
    } else {
      df_mcmc_params$ACCEPT[k_val]=F
      message(paste0("reject (",k_val-(k_acc+k_nan),"/",k_val,")"))
    }
  } # if output has NaNs
}