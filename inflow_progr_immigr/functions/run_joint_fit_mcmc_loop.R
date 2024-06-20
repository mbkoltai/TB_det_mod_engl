# LOOP
for (k_val in 1:niter){
  
  # propose new params
  if (k_val==1) {
    k_acc=0; k_nan=0
    currentx = unlist(c(df_mcmc_params[k_val, l_mcmc_loop$fit_col_names]))
    proposedx=currentx 
  } else {
    currentx = last_accepted_pars; names(currentx)=l_mcmc_loop$fit_col_names
    proposedx = rnorm(n=length(currentx),
                           mean=last_accepted_pars,
                           sd=l_prior_vals$SD )
    # exp( rnorm(n=length(currentx),mean=log(last_accepted_pars), sd=l_prior_vals$SD ) )
    names(proposedx)=l_mcmc_loop$fit_col_names
    
  }
  
  # CAP some params to avoid nonsensical values
  
  # p_F (cannot be <0 or >1)
  if (proposedx[names(currentx) %in% "p_F"]>1) {
    message("p_F exceeds 1, scale down")
    proposedx[names(currentx) %in% "p_F"]=l_prior_vals$param_upper_lims["p_F"] 
  }
  
  # slow_progr_expdep
  if (proposedx[names(currentx) %in% "slow_progr_expdep"] >
      l_prior_vals$param_upper_lims["slow_progr_expdep"] ) {
    proposedx[names(currentx) %in% "slow_progr_expdep"] = 
      l_prior_vals$param_upper_lims["slow_progr_expdep"]
  }
  
  # foi_init
  if (any(proposedx[grepl("foi_init",names(currentx))] > 
          l_prior_vals$param_upper_lims["foi_init"])) {
    proposedx[grepl("foi_init",names(currentx))][
      proposedx[grepl("foi_init",names(currentx))] > 
                  l_prior_vals$param_upper_lims["foi_init"]] = 
      l_prior_vals$param_upper_lims["foi_init"]
  }
  
  # foi_exp_last_yrs
  if (any(proposedx[grepl("foi_exp_last_yrs",names(currentx))] > 
          l_prior_vals$param_upper_lims["foi_exp_last_yrs"] )) {
    proposedx[grepl("foi_exp_last_yrs",names(currentx))][
      proposedx[grepl("foi_exp_last_yrs",names(currentx))] > 
        l_prior_vals$param_upper_lims["foi_exp_last_yrs"]] = 
      l_prior_vals$param_upper_lims["foi_exp_last_yrs"]
  }
  
  # max of slow progression should not be larger than ...
  if (max(proposedx["sigma_S_baseval"]*exp(
    with(joint_CoB_UK_params,(1:n_age)-1)*proposedx["slow_progr_expdep"])) > 0.5) {
    message(paste0("scale down baseline sigma_S (",k_val,")"))
    # r_scale=max(all_params_mcmc$sigma_S)/all_params_mcmc$sigma_F
    proposedx["sigma_S_baseval"] = proposedx["sigma_S_baseval"]*(
      0.5/max(proposedx["sigma_S_baseval"]*exp(
        with(joint_CoB_UK_params,(1:n_age)-1)*proposedx["slow_progr_expdep"]) ) )
  }
  
  # calculate for one set of parameters
  ll = list(foi_init=as.list(proposedx[grepl("foi_init",names(proposedx))]) )
  names(ll$foi_init) = gsub("foi_init.","",names(ll$foi_init))
  l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
    joint_params=joint_CoB_UK_params,
    fit_params=c(as.list(proposedx[names(l_fit_params)[1:4]]), ll),
    ethn_names=names(l_ets_plot_multi_cntr),
    list_foi_estimates=c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1),
    list_cntr_spec_params=l_cntr_spec_params,
    list_ets_all_cntrs=l_ets_plot_multi_cntr)
  
  # list(
  #   p_F=proposedx["p_F"], 
  #   sigma_F=proposedx["sigma_F"], 
  #   sigma_S_baseval=proposedx["sigma_S_baseval"], 
  #   slow_progr_expdep=proposedx["slow_progr_expdep"],
  #   foi_init=list("India"=proposedx["foi_init.India"],
  #                 "Pakistan"=proposedx["foi_init.Pakistan"], 
  #                 "Bangladesh"=proposedx["foi_init.Bangladesh"],
  #                 "Sub_Saharan_Africa"=proposedx["foi_init.Sub_Saharan_Africa"]),
  #   foi_exp_last_yrs=list(
  #     "India"=proposedx["foi_exp_last_yrs.India"], 
  #     "Pakistan"=proposedx["foi_exp_last_yrs.Pakistan"], 
  #     "Bangladesh"=proposedx["foi_exp_last_yrs.Bangladesh"], 
  #     "Sub_Saharan_Africa"=proposedx["foi_exp_last_yrs.Sub_Saharan_Africa"]) )

  # Negative values in output
  if ( any( unlist(lapply(names(l_ets_plot_multi_cntr), 
                          function(x) any(l_incid_age_tfrom_imm[[x]]$result$value<0))) )  ) {
    message("Negative values in output") }
  # nans in output
  if ( any(unlist(lapply(names(l_ets_plot_multi_cntr), 
                         function(x) any(is.nan(l_incid_age_tfrom_imm[[x]]$result$value)) ))) ) {
    k_nan=k_nan+1
    df_mcmc_params[k_val,l_mcmc_loop$fit_col_names]=proposedx
    message( paste0("*** NaN in output! *** ",
                    " (",k_nan,"/",k_val,")", 
                    paste0(" (params: ",
                           paste0(signif(df_mcmc_params[k_val,l_mcmc_loop$fit_col_names],digits=3),
                                  collapse=","),")") ) )
  } else {
    
    # assign likelihoods by ethnicity
    df_mcmc_params[k_val,paste0("LLH.",names(l_ets_plot_multi_cntr))] = unlist(
      lapply(names(l_ets_plot_multi_cntr), 
             function(x) l_incid_age_tfrom_imm[[x]]$LLH))
    # probability wrt priors
    df_mcmc_params$prior_LLH[k_val] = sum(
      log( calc_prior_prob(proposedx, prior_means=l_prior_vals$means, 
                           prior_SD=l_prior_vals$SD,
                           param_up_lims=l_prior_vals$param_upper_lims) ))
    # sum of likelihoods
    df_mcmc_params$LLH_sum[k_val] = sum(unlist(lapply(names(l_ets_plot_multi_cntr), 
                             function(x) l_incid_age_tfrom_imm[[x]]$LLH)))
    df_mcmc_params[k_val,"post_LLH"] = df_mcmc_params$LLH_sum[k_val] + df_mcmc_params$prior_LLH[k_val]
    if ( is.infinite(df_mcmc_params$prior_LLH[k_val]) | 
         is.na(df_mcmc_params$prior_LLH[k_val]) | is.nan(df_mcmc_params$prior_LLH[k_val]) ) {
      message("parameter likelihood wrt prior non-numeric!") }
    # score
    if (k_val==1) { A=1 } else {
      A = exp( df_mcmc_params[k_val,"post_LLH"] - last_accepted_post_LLH) }
    # fill in current params
    df_mcmc_params[k_val,l_mcmc_loop$fit_col_names]=proposedx
    if (runif(1)<A & !is.na(A)) {
      k_acc=k_acc+1
      last_accepted_pars <- proposedx
      last_accepted_post_LLH = df_mcmc_params[k_val,"post_LLH"]
      df_mcmc_params$ACCEPT[k_val] = T
      # print accepter param values
      message(paste0("accept (",k_acc,"/",k_val,"). LLH: ",
                     round(df_mcmc_params[k_val,"post_LLH"],1), " (params: ",
                     paste0(signif(df_mcmc_params[k_val,l_mcmc_loop$fit_col_names],digits=3),
                            collapse=","),")") )
    } else {
      df_mcmc_params$ACCEPT[k_val]=F
      message(paste0("REJECT (",k_val-(k_acc+k_nan),"/",k_val,"). LLH: ",
                     round(df_mcmc_params[k_val,"post_LLH"],1), " (params: ",
                     paste0(signif(df_mcmc_params[k_val,l_mcmc_loop$fit_col_names],digits=3),
                            collapse=","),")") )
      # message(paste0("reject (",k_val-(k_acc+k_nan),"/",k_val,")"))
    }
  } # if output has NaNs
}
