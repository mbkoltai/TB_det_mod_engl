fcn_run_mcmc <- function(list_mcmc_params,
                         joint_params,
                         list_ets_data,
                         list_cntr_spec,
                         niter,
                         print_freq_every_nth) {
  
  list_mcmc_params$niter=niter
  # print every nth rejected proposal
  list_mcmc_params$print_freq=list_mcmc_params$niter/print_freq_every_nth
  
  l_int_mcmc <- list()
  
  mcmc_dataframe <- fcn_create_df_mcmc(list_mcmc_loop = list_mcmc_params,
                                       cntr_names = names(list_cntr_spec) )
  
  # LOOP
  for (k_iter in 1:list_mcmc_params$niter){
    l_int_mcmc$k_iter=k_iter
    
    # propose new params
    # FIRST ITERATION
    if (l_int_mcmc$k_iter==1) {
      l_int_mcmc$k_acc=0; l_int_mcmc$k_nan=0; l_int_mcmc$k_NA=0
      l_int_mcmc$currentx = unlist(c(mcmc_dataframe[l_int_mcmc$k_iter, 
                                                    list_mcmc_params$fit_col_names]))
      l_int_mcmc$proposedx=l_int_mcmc$currentx
    } else {
      # >1 ITERATIONS
      l_int_mcmc$currentx = mcmc_dataframe[l_int_mcmc$k_iter-1,list_mcmc_params$fit_col_names] 
      # without covariance
      if (list_mcmc_params$covar_use_flag) {
        if (l_int_mcmc$k_acc > with(list_mcmc_params,covar_start+covar_range)) {
          # message("use covar matr")
          l_int_mcmc$covar_rows <- c(max(list_mcmc_params$covar_start,
                                         l_int_mcmc$k_iter-list_mcmc_params$covar_range):l_int_mcmc$k_iter)
          l_int_mcmc$covar_matr_mcmc <- cov( mcmc_dataframe[l_int_mcmc$covar_rows,] %>% 
                                               filter(ACCEPT) %>% select(list_mcmc_params$fit_col_names) )
          # if (l_int_mcmc$k_acc %% 20==0) {
          # message(paste0(signif(diag(l_int_mcmc$covar_matr_mcmc),2),collapse = ",")) }
        } else {
          l_int_mcmc$covar_matr_mcmc <- list_mcmc_params$covar_matr_def; diag(l_int_mcmc$covar_matr_mcmc) <- 0
        }
        
        l_int_mcmc$proposedx <- fcn_prop_distrib_covar(list_mcmc_loop=list_mcmc_params,
                                                       list_int_mcmc=l_int_mcmc)
      } else {
        l_int_mcmc$proposedx = rnorm(n=length(l_int_mcmc$currentx),
                                     mean=l_int_mcmc$currentx,
                                     sd=unlist(list_mcmc_params$priors$SD) )
        names(l_int_mcmc$proposedx)=list_mcmc_params$fit_col_names
      }
      
    }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    # CAP some params to avoid nonsensical values
    if (!list_mcmc_params$TRUNC) {
      l_int_mcmc <- fcn_cap_fit_pars(joint_params = joint_params,
                                     list_mcmc_loop = list_mcmc_params,
                                     list_int_mcmc = l_int_mcmc,
                                     slowprogr_max = 1/2)
    }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    
    # restruct as hierarch list
    l_int_mcmc$l_prop_distr = c(
      l_int_mcmc$proposedx[setdiff(joint_params$fit_param_names,"foi_init") ],
      list(foi_init=as.list(l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$proposedx))])) )
    names(l_int_mcmc$l_prop_distr$foi_init) = gsub("foi_init.","",names(l_int_mcmc$l_prop_distr$foi_init))
    
    # SOLVE
    l_int_mcmc$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
      joint_params=joint_params,
      fit_params=l_int_mcmc$l_prop_distr,
      model_type=joint_params$CoB_model_type,
      list_cntr_spec_params=list_cntr_spec,
      list_ets_all_cntrs=list_ets_data,
      flag_reshape=F)
    
    l_int_mcmc$par_string_round <- paste0(" (params: ",
                                          paste0(signif(l_int_mcmc$proposedx,digits=3),collapse=","),
                                          ")",collapse = "")
    
    # Negative values in output
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(x$result<0 & is.numeric(x$result) ))) )  ) {
      message("Negative values in output!") 
    }
    
    # NaNs in output
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(is.nan(x$result)) )) ) ) {
      l_int_mcmc$k_nan=l_int_mcmc$k_nan+1
      message( paste0("*** NaN in output! *** ", " (",l_int_mcmc$k_nan,"/",l_int_mcmc$k_iter,")", 
                      l_int_mcmc$par_string_round ) )
    }
    
    # NA? (this usually if R0<1 so all inf classes 0 in 1975)
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(is.na(x$result)) )) ) ) {
      l_int_mcmc$k_NA=l_int_mcmc$k_NA+1
      message( paste0("*** NA in output! *** ", " (",l_int_mcmc$k_NA,"/",l_int_mcmc$k_iter,")") )
      # l_int_mcmc$par_string_round
    }
    
    # assign likelihoods by ethnicity
    mcmc_dataframe[l_int_mcmc$k_iter,paste0("LLH.",names(list_ets_data))] = unlist(
      lapply(l_int_mcmc$l_incid_age_tfrom_imm, function(x) x$LLH))
    
    # probability wrt priors
    mcmc_dataframe$prior_LLH[l_int_mcmc$k_iter] = sum(
      log( calc_prior_prob(prop_par=l_int_mcmc$proposedx, 
                           prior_means=unlist(list_mcmc_params$priors$means), 
                           prior_SD=list_mcmc_params$priors$SD,
                           param_up_lims=list_mcmc_params$priors$param_upper_lims) ) )
    # sum of likelihoods
    mcmc_dataframe$LLH_sum[l_int_mcmc$k_iter] = sum( unlist(lapply(names(list_cntr_spec), 
            function(x) l_int_mcmc$l_incid_age_tfrom_imm[[x]]$LLH)) )
    mcmc_dataframe[l_int_mcmc$k_iter,"post_LLH"] = mcmc_dataframe$LLH_sum[l_int_mcmc$k_iter] + 
      mcmc_dataframe$prior_LLH[l_int_mcmc$k_iter]
    # infinite LLH values
    if ( is.infinite(mcmc_dataframe$prior_LLH[l_int_mcmc$k_iter]) | 
         is.na(mcmc_dataframe$prior_LLH[l_int_mcmc$k_iter]) | 
         is.nan(mcmc_dataframe$prior_LLH[l_int_mcmc$k_iter]) ) {
      message("parameter likelihood wrt prior non-numeric!") 
    }
    
    # score
    if (l_int_mcmc$k_iter==1) { l_int_mcmc$A=1 } else {
      l_int_mcmc$A = exp(mcmc_dataframe[l_int_mcmc$k_iter,"post_LLH"] - 
                           mcmc_dataframe[l_int_mcmc$k_iter-1,"post_LLH"] ) 
    }
    
    # fill in current params
    # ACCEPT proposal?
    if ( runif(1) < l_int_mcmc$A & !is.na(l_int_mcmc$A) ) {
      l_int_mcmc$k_acc=l_int_mcmc$k_acc+1
      mcmc_dataframe[l_int_mcmc$k_iter,list_mcmc_params$fit_col_names]=l_int_mcmc$proposedx
      # record as accepted param
      # l_int_mcmc$last_accepted_pars <- l_int_mcmc$proposedx
      # l_int_mcmc$last_accepted_post_LLH = mcmc_dataframe[l_int_mcmc$k_iter,"post_LLH"]
      mcmc_dataframe$ACCEPT[l_int_mcmc$k_iter] = T
      # print accepter param values
      message(paste0("accept (",l_int_mcmc$k_acc,"/",l_int_mcmc$k_iter,"). LLH: ",
                     round(mcmc_dataframe[l_int_mcmc$k_iter,"post_LLH"],1),
                     l_int_mcmc$par_string_round ) )
    } else {
      # REJECTED
      mcmc_dataframe[l_int_mcmc$k_iter,] = mcmc_dataframe[l_int_mcmc$k_iter-1,]
      mcmc_dataframe$ACCEPT[l_int_mcmc$k_iter]=F
      if (l_int_mcmc$k_iter %% list_mcmc_params$print_freq == 0) {
        message( paste0("REJECT (",
                        l_int_mcmc$k_iter-(l_int_mcmc$k_acc+l_int_mcmc$k_nan),"/",
                        l_int_mcmc$k_iter,"). LLH: ",
                        round(mcmc_dataframe[l_int_mcmc$k_iter,"post_LLH"],1), l_int_mcmc$par_string_round ) )
      } # print reject (every nth)
    } # proposal rejected
    
  } # END of whole loop
  
  return(mcmc_dataframe)
  
}


# # temp list
# l_int_mcmc <- list()
# 
# # LOOP
# for (k_iter in 1:l_mcmc_loop$niter){
#   l_int_mcmc$k_iter=k_iter
#   
#   # propose new params
#   # FIRST ITERATION
#   if (l_int_mcmc$k_iter==1) {
#     l_int_mcmc$k_acc=0; l_int_mcmc$k_nan=0; l_int_mcmc$k_NA=0
#     l_int_mcmc$currentx = unlist(c(df_mcmc_params[l_int_mcmc$k_iter, 
#                                       l_mcmc_loop$fit_col_names]))
#     l_int_mcmc$proposedx=l_int_mcmc$currentx
#   } else {
#   # >1 ITERATIONS
#     l_int_mcmc$currentx = df_mcmc_params[l_int_mcmc$k_iter-1,l_mcmc_loop$fit_col_names] 
#     # without covariance
#     if (l_mcmc_loop$covar_use_flag) {
#       if (l_int_mcmc$k_acc > with(l_mcmc_loop,covar_start+covar_range)) {
#         # message("use covar matr")
#         l_int_mcmc$covar_rows <- c(max(l_mcmc_loop$covar_start,
#                                        l_int_mcmc$k_iter-l_mcmc_loop$covar_range):l_int_mcmc$k_iter)
#         l_int_mcmc$covar_matr_mcmc <- cov( df_mcmc_params[l_int_mcmc$covar_rows,] %>% 
#                             filter(ACCEPT) %>% select(l_mcmc_loop$fit_col_names) )
#         # if (l_int_mcmc$k_acc %% 20==0) {
#         # message(paste0(signif(diag(l_int_mcmc$covar_matr_mcmc),2),collapse = ",")) }
#       } else {
#         l_int_mcmc$covar_matr_mcmc <- l_mcmc_loop$covar_matr_def; diag(l_int_mcmc$covar_matr_mcmc) <- 0
#       }
#       
#       l_int_mcmc$proposedx <- fcn_prop_distrib_covar(list_mcmc_loop=l_mcmc_loop,
#                                                      list_int_mcmc=l_int_mcmc)
#     } else {
#     l_int_mcmc$proposedx = rnorm(n=length(l_int_mcmc$currentx),
#                            mean=l_int_mcmc$currentx,
#                            sd=unlist(l_mcmc_loop$priors$SD) )
#     names(l_int_mcmc$proposedx)=l_mcmc_loop$fit_col_names
#     }
#     
#   }
# 
#   ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
#   # CAP some params to avoid nonsensical values
#   if (!l_mcmc_loop$TRUNC) {
#   l_int_mcmc <- fcn_cap_fit_pars(joint_params = joint_CoB_UK_params,
#                    list_mcmc_loop = l_mcmc_loop,
#                    list_int_mcmc = l_int_mcmc,
#                    slowprogr_max = 1/2)
#   }
#   
#   ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
#   
#   # restruct as hierarch list
#   l_int_mcmc$l_prop_distr = c(
#     l_int_mcmc$proposedx[setdiff(joint_CoB_UK_params$fit_param_names,"foi_init") ],
#     list(foi_init=as.list(l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$proposedx))])) )
#   names(l_int_mcmc$l_prop_distr$foi_init) = gsub("foi_init.","",names(l_int_mcmc$l_prop_distr$foi_init))
#   
#   # SOLVE
#   l_int_mcmc$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
#     joint_params=joint_CoB_UK_params,
#     fit_params=l_int_mcmc$l_prop_distr,
#     model_type=joint_CoB_UK_params$CoB_model_type,
#     list_cntr_spec_params=l_cntr_spec_params,
#     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
#     flag_reshape=F)
# 
#   l_int_mcmc$par_string_round <- paste0(" (params: ",
#                                     paste0(signif(l_int_mcmc$proposedx,digits=3),collapse=","),
#                                           ")",collapse = "")
#   
#   # Negative values in output
#   if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
#                            function(x) any(x$result<0 & is.numeric(x$result) ))) )  ) {
#     message("Negative values in output!") 
#     }
#   
#   # NaNs in output
#   if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
#                 function(x) any(is.nan(x$result)) )) ) ) {
#     l_int_mcmc$k_nan=l_int_mcmc$k_nan+1
#     message( paste0("*** NaN in output! *** ", " (",l_int_mcmc$k_nan,"/",l_int_mcmc$k_iter,")", 
#                     l_int_mcmc$par_string_round ) )
#   }
#   
#   # NA? (this usually if R0<1 so all inf classes 0 in 1975)
#   if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
#                            function(x) any(is.na(x$result)) )) ) ) {
#     l_int_mcmc$k_NA=l_int_mcmc$k_NA+1
#     message( paste0("*** NA in output! *** ", " (",l_int_mcmc$k_NA,"/",l_int_mcmc$k_iter,")") )
#     # l_int_mcmc$par_string_round
#   }
#     
#     # assign likelihoods by ethnicity
#     df_mcmc_params[l_int_mcmc$k_iter,paste0("LLH.",names(l_data$l_ets_plot_multi_cntr))] = unlist(
#       lapply(l_int_mcmc$l_incid_age_tfrom_imm, function(x) x$LLH))
#     
#     # probability wrt priors
#     df_mcmc_params$prior_LLH[l_int_mcmc$k_iter] = sum(
#       log( calc_prior_prob(prop_par=l_int_mcmc$proposedx, 
#                            prior_means=unlist(l_mcmc_loop$priors$means), 
#                            prior_SD=l_mcmc_loop$priors$SD,
#                            param_up_lims=l_mcmc_loop$priors$param_upper_lims) ) )
#     # sum of likelihoods
#     df_mcmc_params$LLH_sum[l_int_mcmc$k_iter] = sum( unlist(lapply(names(l_cntr_spec_params), 
#                              function(x) l_int_mcmc$l_incid_age_tfrom_imm[[x]]$LLH)) )
#     df_mcmc_params[l_int_mcmc$k_iter,"post_LLH"] = df_mcmc_params$LLH_sum[l_int_mcmc$k_iter] + 
#                                                 df_mcmc_params$prior_LLH[l_int_mcmc$k_iter]
#     # infinite LLH values
#     if ( is.infinite(df_mcmc_params$prior_LLH[l_int_mcmc$k_iter]) | 
#          is.na(df_mcmc_params$prior_LLH[l_int_mcmc$k_iter]) | 
#          is.nan(df_mcmc_params$prior_LLH[l_int_mcmc$k_iter]) ) {
#       message("parameter likelihood wrt prior non-numeric!") 
#     }
#     
#     # score
#     if (l_int_mcmc$k_iter==1) { l_int_mcmc$A=1 } else {
#       l_int_mcmc$A = exp(df_mcmc_params[l_int_mcmc$k_iter,"post_LLH"] - 
#                            df_mcmc_params[l_int_mcmc$k_iter-1,"post_LLH"] ) 
#     }
#     
#     # fill in current params
#     # ACCEPT proposal?
#     if ( runif(1) < l_int_mcmc$A & !is.na(l_int_mcmc$A) ) {
#       l_int_mcmc$k_acc=l_int_mcmc$k_acc+1
#       df_mcmc_params[l_int_mcmc$k_iter,l_mcmc_loop$fit_col_names]=l_int_mcmc$proposedx
#       # record as accepted param
#       # l_int_mcmc$last_accepted_pars <- l_int_mcmc$proposedx
#       # l_int_mcmc$last_accepted_post_LLH = df_mcmc_params[l_int_mcmc$k_iter,"post_LLH"]
#       df_mcmc_params$ACCEPT[l_int_mcmc$k_iter] = T
#       # print accepter param values
#       message(paste0("accept (",l_int_mcmc$k_acc,"/",l_int_mcmc$k_iter,"). LLH: ",
#                      round(df_mcmc_params[l_int_mcmc$k_iter,"post_LLH"],1),
#                      l_int_mcmc$par_string_round ) )
#     } else {
#       # REJECTED
#       df_mcmc_params[l_int_mcmc$k_iter,] = df_mcmc_params[l_int_mcmc$k_iter-1,]
#       df_mcmc_params$ACCEPT[l_int_mcmc$k_iter]=F
#       if (l_int_mcmc$k_iter %% l_mcmc_loop$print_freq == 0) {
#       message( paste0("REJECT (",
#                      l_int_mcmc$k_iter-(l_int_mcmc$k_acc+l_int_mcmc$k_nan),"/",
#                      l_int_mcmc$k_iter,"). LLH: ",
#                      round(df_mcmc_params[l_int_mcmc$k_iter,"post_LLH"],1), l_int_mcmc$par_string_round ) )
#         } # print reject (every nth)
#     } # proposal rejected
#     
# } # END of whole loop
# 
# 
# rm(list = c("l_int_mcmc","k_iter"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# list(
#   p_F=l_int_mcmc$proposedx["p_F"], 
#   sigma_F=l_int_mcmc$proposedx["sigma_F"], 
#   slowprogr_baseval=l_int_mcmc$proposedx["slowprogr_baseval"], 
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


# fcn_calc_joint_params_all_groups(
#   joint_params=joint_CoB_UK_params,
#   fit_params=c(as.list(l_int_mcmc$proposedx[names(l_mcmc_loop$priors$means)[1:4]]), 
#              l_int_mcmc$l_prop_distr),
#   ethn_names=names(l_data$l_ets_plot_multi_cntr),
#   list_foi_estimates=c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1),
#   list_cntr_spec_params=l_cntr_spec_params,
#   list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
#   flag_reshape = F)
# toc()
#
#   list(
#   foi_init=as.list(
#     l_int_mcmc$proposedx[grepl("foi_init",names(l_int_mcmc$proposedx))]) )
#
#
# exp( rnorm(n=length(l_int_mcmc$currentx),
#     mean=log(l_int_mcmc$last_accepted_pars), sd=l_mcmc_loop$priors$SD ) )