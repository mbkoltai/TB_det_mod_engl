# testing the nonlinear version of the model
# individual simulations and MCMC

# LOAD all params from saved files
load(file="inflow_progr_immigr/l_params_nonlin.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# turn off trend for FoI
l_params_nonlin$joint[grepl("foi_.*",names(l_params_nonlin$joint))] <- F

# set nonlinearity
l_params_nonlin$joint$nonlin_flag <- lapply(l_params_nonlin$joint$nonlin_flag, function(x) T)

# assign parameter values manually
l_singlerun_params <- fcn_add_caption_l_fit_param(
  list_pars = l_params_nonlin,
  # create the vector of params
  list_fit_param = create_named_param_list(
    single_val_pars = with(l_params_nonlin$joint$fixed_param_vals,
                           c("p_F"               = 0.5,
                             "sigma_F"           = 0.14,
                             "slowprogr_baseval" = slowprogr_baseval,
                             "slow_progr_expdep" = 0.13,
                             "k_recov"           = k_recov,
                             "k_TB_death"        = k_TB_death) ),
    foi_cob =c("India"=0.105,"Pakistan" = 0.105,
                    "Bangladesh"=0.092,"Sub_Saharan_Africa" = 0.105),
      # l_params_nonlin$joint$fixed_param_vals$foi_cob,
    foi_uk=c("India"=0.0064,"Pakistan"=0.0096,
             "Bangladesh"=0.0144,"Sub_Saharan_Africa"=0.00128), # 
      # c("India" = 0.00056,"Pakistan"=0.00019,
      #           "Bangladesh" = 0.00018, "Sub_Saharan_Africa"=7.5-05),
    cntr_names=names(l_params_nonlin$cntr_spec)
  )
)

# OR USING MCMC output
if (F) {
l_singlerun_params <- fcn_assign_single_paramvect_from_mcmc(
  datafr_mcmc = l_mcmc$df_mcmc_params, 
  list_par=l_params_nonlin,
  sel_opt=list("type"=c("last_n","range")[1],
               "n_sel"=5))
}

### ### ### ### ### ### ### ### ### ### ### ### 
# !!!!!!!!!! RUN SIMUL !!!!!!!!!!!!!!!

tic()
l_singlerun_params$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
  joint_params=l_params_nonlin$joint,
  fit_params=l_singlerun_params,
  list_cntr_spec_params=l_params_nonlin$cntr_spec,
  list_data=l_params_nonlin$data, # l_ets_truncated,
  flag_reshape=T,
  LLH_age_struct=list(calc=F,LLH=F))
toc()

# all likelihoods
unlist(lapply(l_singlerun_params$l_incid_age_tfrom_imm, `[[`, "LLH")) %>% sum()

########################## ########################## ##########################
########################## ########################## ##########################
# TREND of ALL cases (sim vs ETS)

fcn_plot_time_trend_allcases(
  list_par=l_params_nonlin,
  list_singlerun=l_singlerun_params,
  save_flag=F)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### 
# SET MCMC params (LAST accepted iter from mcmc)
# l_mcmc <- list()

l_mcmc <- fcn_set_l_mcmc_all_param(
  niter=2e3,
  type=c("manual","last_mcmc")[1],
  df_mcmc = if (exists("l_mcmc")) {
    tail(l_mcmc$df_mcmc_params,100)} else {NA},
  joint_params = l_params_nonlin$joint,
  folder_path = "output/inflow_progr_immigr/mcmc/", # transmission_model/joint_fits/
  # FITTING PARAMS
  # fit_param_names = names(l_params_nonlin$joint$fit_pars_name_dim),
  prior_means=c( 
                as.numeric(l_singlerun_params[c("p_F","sigma_F","slow_progr_expdep")]),
                as.numeric(l_singlerun_params$foi_cob), # FOI_CoB
                as.numeric(l_singlerun_params$foi_uk) # /1e4, # FOI_UK
                # c(0.4,0.87,0.72,0.8), # cob_trend (decline)
                # 0.9 # uk_trend
  ),
  # lower_lim_pars = c("uk_trend_coeff"=0,"cob_trend_coeff"=0),
  upper_lim_pars = c(
    "p_F"=1, "sigma_F"=2,
    "slow_progr_expdep"=0.23,
    "foi_cob"=0.1,
    "foi_uk"=0.1 # ,
    # "cob_trend_coeff"=1,
    # "uk_trend_coeff"=1 
  ), 
  lower_lim_pars = NA, # c("cob_trend_coeff"=-1),
  # step size, standard dev wrt prior, params that are unif distrib # sd_scale=1
  l_step_size=list(sd_as_prop_of_mean=1/2, # this is the SD to calc LLHs wrt prior 
                   init_cond_sd_scale=0.01, # for init cond what SD to use from mean
                   rel_step_size_scalar=1e-3,
                   unif_distr_pars="foi"), # |expdep|p_F|sigma_F|trend
  # COVAR matrix
  l_covar=list(covar_use_flag=T,
               block_covar=F,
               covar_start=15, 
               covar_def_weight=0.25, # covar_range=2, 
               min_eig_val=1e-8, use_trunc_distrib=T),
  # ADAPTIVE step size
  l_adapt=list("adapt_T_F"=T,
               "epsilon"=3e-3,
               "exp_acc_rate"=0.234,
               "start"=2,
               "max_scaling"=10)
)

# colMeans(tail(l_mcmc$df_mcmc_params[,l_mcmc$fit_col_names],20))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN THE LOOP
# Check of lin/nonlin CoB/UK model? l_params_nonlin$joint$uk_nonlin_flag
tic()
l_mcmc$df_mcmc_params <- fcn_run_mcmc(
  list_mcmc_params=l_mcmc, # contains run length too
  joint_params=l_params_nonlin$joint,
  list_cntr_spec=l_params_nonlin$cntr_spec,
  # !!!! FULL DATASET OR TRUNCATED?
  list_data=l_params_nonlin$data,
  print_freq_every_nth = c(1,1), # show every nth acc / rejected parsets
  print_flags_acc_rej=c(T,T),
  rtmv_alg_type=c("rejection","gibbs")[1])
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# caterpillar  plot
plot(l_mcmc$df_mcmc_params$post_LLH[],type="l",ylab="logLLH",cex=1/3)
# burn-in
l_mcmc$n_burn_in=150
# append features
l_mcmc <- fcn_appendto_l_mcmc_loop(
  list_mcmc_loop=l_mcmc, # df_mcmc_results=,
  list_pars=l_params_nonlin)

# LLH trace
with(l_mcmc, plot( (n_burn_in+1):nrow(l_mcmc$df_mcmc_params),
                   l_mcmc$df_mcmc_params[-(1:n_burn_in),]$post_LLH,
                   xlab="n_acc_iter",type="l",ylab="logLLH",cex=1/5))

# caterpillar for params
fcn_caterpillar_plot(datafr_mcmc = l_mcmc$df_mcmc_params,
                     list_mcmc = l_mcmc,
                     joint_params = l_params_nonlin$joint,
                     cntr_names = names(l_params_nonlin$cntr_spec),
                     alpha_val = 2/3,
                     plot_opts=list(show_LLH=F,
                                    geom_point=F,
                                    mean_norm=F,
                                    log=F))