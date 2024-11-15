### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
source("inflow_progr_immigr/functions/main_fcns.R")

# nohup Rscript --vanilla mcmc_transm_model_terminal.R \
# p_F=0.23 \
# sigma_F=0.17 \
# # ... rest of command ... \
# print_freq_every_nth=100 > output.log 2>&1 &

# CMD LINE ARGS
#
# COMMAND:
# nohup Rscript --vanilla trans_mod_mcmc_terminal.R \
# p_F=0.5 \
# sigma_F=1 \
# slowprogr_baseval=0.0053 \
# slow_progr_expdep=0.023 \
# k_recov=0.47 \
# foi_init_India=0.35 \
# foi_init_Pak=0.1 \
# foi_init_Bangl=0.08 \
# foi_init_SSAfr=0.14 \
# foi_sel_opt=1 \
# p_F_uplim=1 \
# sigmaF_uplim=1 \
# slowprogrexpdep_uplim=0.33 \
# pF_lowlim=0.1 \
# sigmaF_lowlim=0.16 \
# krecov_lowlim=0.1 \
# foi_uplim_vals=0.6 \
# foi_lowlim_vals=0.06 \
# rel_step_size=0.00001 \
# covar_use_flag=1 \
# covar_start=201 \
# covar_range=200 \
# covar_def_weight=0.05 \
# scaling_fact=1 \
# use_trunc_distrib=1 \
# niter=5000 \
# print_freq_every_nth_acc=10 \
# print_freq_every_nth_all_iter=100 \
# flag_init_cond=1 \
# flag_init_cond_corr=1 \
# print_flags_acc=1 \
# print_flags_rej=1 \
# truncate_ETS_data=0 \
# truncate_by_age_ntsince=1 \
# truncate_index=10 \
# adapt_start=3 \
# adapt_epsilon=1e-4 \
# exp_acc_rate=0.23 \
# adapt_max_scaling=10 >
# output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/output_nocovarFOI.log 2>&1 &
#
# print arguments
# print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# # what are the cmd line args?
# command_arg_vals <- as.numeric(parse_args(commandArgs(trailingOnly = TRUE)))
# print("# cmd line arguments:"); print(paste0(command_arg_vals,collapse = " | "))
command_arg_vals <- parse_args(commandArgs(trailingOnly = TRUE)) # as.numeric
print("# values:"); print(paste0(command_arg_vals,collapse=" | "))

if (T) {
  
  # should we use an initial condition for 1975?
  flag_init_cond <- (command_arg_vals[["flag_init_cond"]]==1)
  # should census data of 1981 be adjusted by subtracting 1975-1980 immigration
  flag_init_cond_corr <- (command_arg_vals[["flag_init_cond_corr"]]==1)
# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

  # message("global params loaded")
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign the fitting params
l_mcmc_loop <- list()
l_mcmc_loop$init_guess = list(
                    p_F=command_arg_vals[[["p_F"]]], # 0.23
                    sigma_F=command_arg_vals[[["sigma_F"]]], # 0.26
                    slowprogr_baseval=command_arg_vals[[["slowprogr_baseval"]]], # 1/1e4
                    slow_progr_expdep=command_arg_vals[[["slow_progr_expdep"]]], # 0.1
                    k_recov=command_arg_vals[[["k_recov"]]],
                    foi_init=list("India"=command_arg_vals[[["foi_init_India"]]], # 0.3
                                  "Pakistan"=command_arg_vals[[["foi_init_Pak"]]], # 0.33
                                  "Bangladesh"=command_arg_vals[[["foi_init_Bangl"]]], # 0.08
                                  "Sub_Saharan_Africa"=command_arg_vals[[["Sub_Saharan_Africa"]]]) # 0.25
                    )

# message("l_mcmc_loop$init_guess created")

# paste0(paste0(names(l_mcmc_loop$priors$means),"=",
#               unlist(l_mcmc_loop$priors$means)),collapse=", ")


# set up all MCMC params
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
  l_prior_means=l_mcmc_loop$init_guess,
  fit_param_names = joint_CoB_UK_params$fit_param_names,
  folder_path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/",
  foi_sel_opt=c("const","exp")[command_arg_vals[["foi_sel_opt"]]],
  CoB_model_type = joint_CoB_UK_params$CoB_model_type,
  cntr_names = names(l_cntr_spec_params),
  upper_lim_pars = c(# "p_F"=command_arg_vals[[11], # 1
                     # "sigma_F"=command_arg_vals[[12], # 1
                     "slow_progr_expdep"=command_arg_vals[["slowprogrexpdep_uplim"]]), # 1/3
  lower_lim_pars = c( # "p_F"=command_arg_vals[[14], # 1/10
                      # "sigma_F"=command_arg_vals[[15], # 1/6
                     "k_recov"=command_arg_vals[["krecov_lowlim"]]), # 1/10
  foi_upperlim_vals=command_arg_vals[["foi_uplim_vals"]], # 0.65
  foi_lowerlim_vals = command_arg_vals[["foi_lowlim_vals"]], # 0.06
  rel_step_size=command_arg_vals[["rel_step_size"]], #  1e-05 # 1/3.5e6 # 1/6e8
  covar_use_flag=c(T,F)[command_arg_vals[["covar_use_flag"]]],
  covar_start=command_arg_vals[["covar_start"]], # 100,200
  covar_range=command_arg_vals[["covar_range"]], # 50,100
  covar_def_weight=command_arg_vals[["covar_def_weight"]], # 0.05
  # scaling_fact=command_arg_vals[[24], # 0.65
  use_trunc_distrib=c(T,F)[command_arg_vals[["use_trunc_distrib"]]])

# message("l_mcmc_loop created")

# message("### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###")
# message(paste0(names(l_mcmc_loop),", "))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TRUNCATE the data? 
if (command_arg_vals[["truncate_ETS_data"]]>0){
  l_ets_data <- fcn_trunc_ets_by_tsince_age(
        type = c("age","n_t_since")[command_arg_vals[["truncate_by_age_ntsince"]]], 
        n_age = c(command_arg_vals[["truncate_index"]],NA)[command_arg_vals[["truncate_by_age_ntsince"]]], 
        n_t_since=c(NA,command_arg_vals[["truncate_index"]])[command_arg_vals[["truncate_by_age_ntsince"]]],
                            list_ets=l_data$l_ets_plot_multi_cntr)
} else {
  l_ets_data <- l_data$l_ets_plot_multi_cntr
}

### ### ### ### ### ### ### ### ### ### ### ### 
# variable infectiousness by age
joint_CoB_UK_params$vect_infness <- with(list(
  xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4), 
  ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# RUN
df_mcmc_params <- fcn_run_mcmc(
  list_mcmc_params = l_mcmc_loop,
  joint_params = joint_CoB_UK_params,
  # full dataset or truncated?
  list_ets_data=l_ets_data, 
  list_cntr_spec = l_cntr_spec_params, 
  niter=command_arg_vals[["niter"]],
  l_adapt=list("adapt_T_F"=T,
                "epsilon"=command_arg_vals[["adapt_epsilon"]],
                "exp_acc_rate"=command_arg_vals[[],
                "start"=command_arg_vals[["adapt_start"]],
                "max_scaling"=command_arg_vals[["adapt_max_scaling"]]),
  print_freq_every_nth = c(command_arg_vals[["print_freq_every_nth_acc"]],
                           command_arg_vals[["print_freq_every_nth_all_iter"]]),
  print_flags_acc_rej=c(ifelse(command_arg_vals[["print_flags_acc"]]==1,T,F),
                        ifelse(command_arg_vals[["print_flags_rej"]]==1,T,F)) 
  )

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  mcmc_filename = fcn_df_mcmc_filename(
                       foldername=l_mcmc_loop$folder_path,
                       list_mcmc_loop=l_mcmc_loop,
                       joint_pars=joint_CoB_UK_params)
  message(mcmc_filename)
    write_csv(file = mcmc_filename, df_mcmc_params )
}

}