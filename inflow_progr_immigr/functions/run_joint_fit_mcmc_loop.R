# temp list
l_int_mcmc <- list()

# LOOP
for (k_val in 1:l_mcmc_loop$niter){
  l_int_mcmc$k_val=k_val
  
  # propose new params
  # FIRST ITERATION
  if (l_int_mcmc$k_val==1) {
    l_int_mcmc$k_acc=0; l_int_mcmc$k_nan=0
    l_int_mcmc$currentx = unlist(c(df_mcmc_params[l_int_mcmc$k_val, 
                                      l_mcmc_loop$fit_col_names]))
    l_int_mcmc$proposedx=l_int_mcmc$currentx
  } else {
  # >1 ITERATIONS
    l_int_mcmc$currentx = l_int_mcmc$last_accepted_pars
    names(l_int_mcmc$currentx)=l_mcmc_loop$fit_col_names
    l_int_mcmc$proposedx = rnorm(n=length(l_int_mcmc$currentx),
                           mean=l_int_mcmc$last_accepted_pars,
                           sd=unlist(l_mcmc_loop$priors$SD) )
    # exp( rnorm(n=length(l_int_mcmc$currentx),
    #     mean=log(l_int_mcmc$last_accepted_pars), sd=l_mcmc_loop$priors$SD ) )
    names(l_int_mcmc$proposedx)=l_mcmc_loop$fit_col_names
  }
  
  # CAP some params to avoid nonsensical values
  # p_F (cannot be <0 or >1)
  if (l_int_mcmc$proposedx[names(l_int_mcmc$currentx) %in% "p_F"]>1) {
    message("p_F exceeds 1, scale down")
    l_int_mcmc$proposedx[names(l_int_mcmc$currentx) %in% "p_F"]=
      l_mcmc_loop$priors$param_upper_lims["p_F"] 
  }
  
  # slow_progr_expdep
  if (l_int_mcmc$proposedx[names(l_int_mcmc$currentx) %in% "slow_progr_expdep"] >
      l_mcmc_loop$priors$param_upper_lims["slow_progr_expdep"] ) {
    l_int_mcmc$proposedx[names(l_int_mcmc$currentx) %in% "slow_progr_expdep"] = 
      l_mcmc_loop$priors$param_upper_lims["slow_progr_expdep"]
  }
  
  # foi_init
  if ( any( l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$currentx))] > 
          l_mcmc_loop$priors$param_upper_lims["foi_init"] ) ) {
    l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$currentx))][
      l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$currentx))] > 
                  l_mcmc_loop$priors$param_upper_lims["foi_init"] ] = 
      l_mcmc_loop$priors$param_upper_lims["foi_init"]
  }
  
  # foi_exp_last_yrs
  if (any(l_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(l_int_mcmc$currentx))] > 
          l_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"] )) {
    l_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(l_int_mcmc$currentx))][
      l_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(l_int_mcmc$currentx))] > 
        l_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"]] = 
      l_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"]
  }
  
  # max of slow progression should not be larger than ...
  if ( max(l_int_mcmc$proposedx["sigma_S_baseval"]*exp(
    with(joint_CoB_UK_params,(1:n_age)-1)*l_int_mcmc$proposedx["slow_progr_expdep"]) ) > 0.5) {
    message(paste0("scale down baseline sigma_S (",l_int_mcmc$k_val,")"))
    # r_scale=max(all_params_mcmc$sigma_S)/all_params_mcmc$sigma_F
    l_int_mcmc$proposedx["sigma_S_baseval"] = l_int_mcmc$proposedx["sigma_S_baseval"]*(
      0.5/max(l_int_mcmc$proposedx["sigma_S_baseval"]*exp(
        with(joint_CoB_UK_params,(1:n_age)-1)*l_int_mcmc$proposedx["slow_progr_expdep"]) ) )
  }
  
  # calculate for one set of parameters
  l_int_mcmc$ll_foi = list(
    foi_init=as.list(
      l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$proposedx))]) )
  names(l_int_mcmc$ll_foi$foi_init) = gsub("foi_init.","",names(l_int_mcmc$ll_foi$foi_init))
  
  # SOLVE
  l_int_mcmc$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
    joint_params=joint_CoB_UK_params,
    fit_params=c( as.list(l_int_mcmc$proposedx[names(l_mcmc_loop$priors$means)[1:4]]), 
                              l_int_mcmc$ll_foi),
    model_type=joint_CoB_UK_params$CoB_model_type,
    list_cntr_spec_params=l_cntr_spec_params,
    list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
    flag_reshape=F)
    
    # fcn_calc_joint_params_all_groups(
    #   joint_params=joint_CoB_UK_params,
    #   fit_params=c(as.list(l_int_mcmc$proposedx[names(l_mcmc_loop$priors$means)[1:4]]), 
    #              l_int_mcmc$ll_foi),
    #   ethn_names=names(l_data$l_ets_plot_multi_cntr),
    #   list_foi_estimates=c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1),
    #   list_cntr_spec_params=l_cntr_spec_params,
    #   list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
    #   flag_reshape = F)
  # toc()
  
  # Negative values in output
  if ( any( unlist(lapply(names(l_data$l_ets_plot_multi_cntr), function(x) 
          any(l_int_mcmc$l_incid_age_tfrom_imm[[x]]$result<0))) )  ) {
    message("Negative values in output!") 
    }
  
  # nans in output
  if ( any(unlist(lapply(names(l_data$l_ets_plot_multi_cntr), 
                         function(x) any(
                           is.nan(l_int_mcmc$l_incid_age_tfrom_imm[[x]]$result)) ))) ) {
    l_int_mcmc$k_nan=l_int_mcmc$k_nan+1
    df_mcmc_params[l_int_mcmc$k_val,l_mcmc_loop$fit_col_names]=l_int_mcmc$proposedx
    message( paste0("*** NaN in output! *** ",
                    " (",l_int_mcmc$k_nan,"/",l_int_mcmc$k_val,")", 
                    paste0(" (params: ",
                           paste0(signif(df_mcmc_params[l_int_mcmc$k_val,
                                                        l_mcmc_loop$fit_col_names],digits=3),
                                  collapse=","),")") ) )
  } else {
    
    # assign likelihoods by ethnicity
    df_mcmc_params[l_int_mcmc$k_val,paste0("LLH.",names(l_data$l_ets_plot_multi_cntr))] = unlist(
      lapply(names(l_data$l_ets_plot_multi_cntr), 
             function(x) l_int_mcmc$l_incid_age_tfrom_imm[[x]]$LLH))
    
    # probability wrt priors
    df_mcmc_params$prior_LLH[l_int_mcmc$k_val] = sum(
      log( calc_prior_prob(l_int_mcmc$proposedx, prior_means=unlist(l_mcmc_loop$priors$means), 
                           prior_SD=l_mcmc_loop$priors$SD,
                           param_up_lims=l_mcmc_loop$priors$param_upper_lims) ) )
    # sum of likelihoods
    df_mcmc_params$LLH_sum[l_int_mcmc$k_val] = sum(unlist(lapply(names(l_data$l_ets_plot_multi_cntr), 
                             function(x) l_int_mcmc$l_incid_age_tfrom_imm[[x]]$LLH)))
    df_mcmc_params[l_int_mcmc$k_val,"post_LLH"] = df_mcmc_params$LLH_sum[l_int_mcmc$k_val] + 
                                                df_mcmc_params$prior_LLH[l_int_mcmc$k_val]
    if ( is.infinite(df_mcmc_params$prior_LLH[l_int_mcmc$k_val]) | 
         is.na(df_mcmc_params$prior_LLH[l_int_mcmc$k_val]) | 
         is.nan(df_mcmc_params$prior_LLH[l_int_mcmc$k_val]) ) {
      message("parameter likelihood wrt prior non-numeric!") }
    # score
    if (l_int_mcmc$k_val==1) { l_int_mcmc$A=1 } else {
      l_int_mcmc$A = exp( df_mcmc_params[l_int_mcmc$k_val,"post_LLH"] - 
                             l_int_mcmc$last_accepted_post_LLH) 
      }
    # fill in current params
    df_mcmc_params[l_int_mcmc$k_val,l_mcmc_loop$fit_col_names]=l_int_mcmc$proposedx
    if (runif(1)<l_int_mcmc$A & !is.na(l_int_mcmc$A)) {
      l_int_mcmc$k_acc=l_int_mcmc$k_acc+1
      l_int_mcmc$last_accepted_pars <- l_int_mcmc$proposedx
      l_int_mcmc$last_accepted_post_LLH = df_mcmc_params[l_int_mcmc$k_val,"post_LLH"]
      df_mcmc_params$ACCEPT[l_int_mcmc$k_val] = T
      # print accepter param values
      message(paste0("accept (",l_int_mcmc$k_acc,"/",l_int_mcmc$k_val,"). LLH: ",
                     round(df_mcmc_params[l_int_mcmc$k_val,"post_LLH"],1), " (params: ",
                     paste0(signif(df_mcmc_params[l_int_mcmc$k_val,
                                                  l_mcmc_loop$fit_col_names],digits=3),
                            collapse=","),")") )
    } else {
      df_mcmc_params$ACCEPT[l_int_mcmc$k_val]=F
      if (l_int_mcmc$k_val %% 5 == 0) {
      message( paste0("REJECT (",l_int_mcmc$k_val-(l_int_mcmc$k_acc+l_int_mcmc$k_nan),"/",
                     l_int_mcmc$k_val,"). LLH: ",
                     round(df_mcmc_params[l_int_mcmc$k_val,"post_LLH"],1), " (params: ",
                     paste0(signif(df_mcmc_params[l_int_mcmc$k_val,
                                   l_mcmc_loop$fit_col_names],digits=3), collapse=","),")") )
        }
    }
  } # if output has NaNs
}

rm(list = c("l_int_mcmc","k_val"))

# list(
#   p_F=l_int_mcmc$proposedx["p_F"], 
#   sigma_F=l_int_mcmc$proposedx["sigma_F"], 
#   sigma_S_baseval=l_int_mcmc$proposedx["sigma_S_baseval"], 
#   slow_progr_expdep=l_int_mcmc$proposedx["slow_progr_expdep"],
#   foi_init=list("India"=l_int_mcmc$proposedx["foi_init.India"],
#                 "Pakistan"=l_int_mcmc$proposedx["foi_init.Pakistan"], 
#                 "Bangladesh"=l_int_mcmc$proposedx["foi_init.Bangladesh"],
#                 "Sub_Saharan_Africa"=l_int_mcmc$proposedx["foi_init.Sub_Saharan_Africa"]),
#   foi_exp_last_yrs=list(
#     "India"=l_int_mcmc$proposedx["foi_exp_last_yrs.India"], 
#     "Pakistan"=l_int_mcmc$proposedx["foi_exp_last_yrs.Pakistan"], 
#     "Bangladesh"=l_int_mcmc$proposedx["foi_exp_last_yrs.Bangladesh"], 
#     "Sub_Saharan_Africa"=l_int_mcmc$proposedx["foi_exp_last_yrs.Sub_Saharan_Africa"]) )

