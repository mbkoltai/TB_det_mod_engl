### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
source("inflow_progr_immigr/functions/main_fcns.R")

# nohup Rscript --vanilla mcmc_transm_model_terminal.R \
# p_F=0.23 \
# sigma_F=0.17 \
# # ... rest of command ... \
# print_freq_every_nth=100 > output.log 2>&1 &

# CMD LINE ARGS
# 1) p_F=command_arg_vals[1], # 0.13
# 2) sigma_F=command_arg_vals[2], # 0.26
# 3) slowprogr_baseval=command_arg_vals[3], # 5/1e4
# 4) slow_progr_expdep=command_arg_vals[4], # 0.05
# 5) k_recov=command_arg_vals[5]
# foi_init=list(
# 6) "India"=command_arg_vals[6], # 0.3
# 7) "Pakistan"=command_arg_vals[7], # 0.33
# 8) "Bangladesh"=command_arg_vals[8]
# 9) "Sub_Saharan_Africa"=command_arg_vals[9]
#
# 10)	foi_sel_opt=1
# 11)	p_F_uplim=1
# 12)	sigmaF_uplim=1
# 13)	slowprogrexpdep_uplim=0.33
# 14)	pF_lowlim=0.1
# 15)	sigmaF_lowlim=0.16
# 16)	krecov_lowlim=0.1
# 17)	foi_uplim_vals=0.6
# 18)	foi_lowlim_vals=0.06
# 19)	rel_step_size=0.00001
# 20)	covar_use_flag=1
# 21)	covar_start=201
# 22)	covar_range=200
# 23)	covar_def_weight=101
# 24)	scaling_fact=1
# 25)	use_trunc_distrib=1
# 26)	niter=5000
# 27)	print_freq_every_nth=100
# 
# shld there be a non-zero initial condition for 1975 population in UK
# 28) flag_init_cond=1 # TRUE
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
# 29) flag_init_cond_corr=1 # TRUE
# 30) print_flags_acc_rej=c(ifelse(command_arg_vals[30]==1,T,F),
# 31)                      ifelse(command_arg_vals[31]==1,T,F))
# 32) command_arg_vals[32] # if >0 truncate ETS data
# 33) command_arg_vals[33] # by age (=1) or n_t_since (=2)
# 34) command_arg_vals[34] # value of age (5 yr brackets) or n_t_since index after which to truncate

#
# COMMAND:
# nohup Rscript --vanilla mcmc_transm_model_terminal.R \
# p_F=0.23 \
# sigma_F=0.17 \
# slowprogr_baseval=0.00027 \
# slow_progr_expdep=0.1 \
# k_recov=0.25 \
# foi_init_India=0.16 \
# foi_init_Pak=0.19 \
# foi_init_Bangl=0.18 \
# foi_init_SSAfr=0.25 \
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
# print_freq_every_nth=100 \
# flag_init_cond=1 \
# flag_init_cond_corr=1 \
# print_flags_acc=1 \
# print_flags_rej=1 \
# truncate_ETS_data=0 \ # truncate ETS if >0
# truncate_by_age_ntsince=1 \ 
# truncate_index=10 > 
# output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/foi_const/logs/
# output_sigmaF_lowlim0.15_krecov_lowlim0.3.log 2>&1 &
#
# print arguments
print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# what are the cmd line args?
command_arg_vals <- as.numeric(parse_args(commandArgs(trailingOnly = TRUE)))
print("# cmd line arguments:"); print(paste0(command_arg_vals,collapse = " | "))

if (T) {
  
  # should we use an initial condition for 1975?
  flag_init_cond <- (command_arg_vals[28]==1)
  # should census data of 1981 be adjusted by subtracting 1975-1980 immigration
  flag_init_cond_corr <- (command_arg_vals[29]==1)
# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

  # message("global params loaded")
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign the fitting params
l_mcmc_loop <- list()
l_mcmc_loop$init_guess = list(
                    p_F=command_arg_vals[1], # 0.23
                    sigma_F=command_arg_vals[2], # 0.26
                    slowprogr_baseval=command_arg_vals[3], # 1/1e4
                    slow_progr_expdep=command_arg_vals[4], # 0.1
                    k_recov=command_arg_vals[5],
                    foi_init=list("India"=command_arg_vals[6], # 0.3
                                  "Pakistan"=command_arg_vals[7], # 0.33
                                  "Bangladesh"=command_arg_vals[8], # 0.08
                                  "Sub_Saharan_Africa"=command_arg_vals[9]) # 0.25
                    )

# message("l_mcmc_loop$init_guess created")

# paste0(paste0(names(l_mcmc_loop$priors$means),"=",
#               unlist(l_mcmc_loop$priors$means)),collapse=", ")


# set up all MCMC params
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
  l_prior_means=l_mcmc_loop$init_guess,
  fit_param_names = joint_CoB_UK_params$fit_param_names,
  folder_path = "output/inflow_progr_immigr/mcmc/transmission_model/joint_fits/",
  foi_sel_opt=c("const")[command_arg_vals[10]],
  CoB_model_type = joint_CoB_UK_params$CoB_model_type,
  cntr_names = names(l_cntr_spec_params),
  upper_lim_pars = c("p_F"=command_arg_vals[11], # 1
                     "sigma_F"=command_arg_vals[12], # 1
                     "slow_progr_expdep"=command_arg_vals[13]), # 1/3
  lower_lim_pars = c("p_F"=command_arg_vals[14], # 1/10
                     "sigma_F"=command_arg_vals[15], # 1/6
                     "k_recov"=command_arg_vals[16]), # 1/10
  foi_upperlim_vals=command_arg_vals[17], # 0.65
  foi_lowerlim_vals = command_arg_vals[18], # 0.06
  rel_step_size=command_arg_vals[19], #  1e-05 # 1/3.5e6 # 1/6e8
  covar_use_flag=c(T,F)[command_arg_vals[20]],
  covar_start=command_arg_vals[21], # 100,200
  covar_range=command_arg_vals[22], # 50,100
  covar_def_weight=command_arg_vals[23], # 0.05
  # scaling_fact=command_arg_vals[24], # 0.65
  use_trunc_distrib=c(T,F)[command_arg_vals[25]])

# message("l_mcmc_loop created")

# message("### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###")
# message(paste0(names(l_mcmc_loop),", "))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TRUNCATE the data? 
if (command_arg_vals[32]>0){
  l_ets_data <- fcn_trunc_ets_by_tsince_age(
                  type = c("age","n_t_since")[command_arg_vals[33]], 
                  n_age = c(command_arg_vals[34],NA)[command_arg_vals[33]], 
                  n_t_since=c(NA,command_arg_vals[34])[command_arg_vals[33]],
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
  niter=command_arg_vals[26],
  l_adapt=list("adapt_T_F"=T,"epsilon"=1/1e4,
                "exp_acc_rate"=1/4,"start"=20,"max_scaling"=3),
  print_freq_every_nth = c(command_arg_vals[27],100),
  print_flags_acc_rej=c(ifelse(command_arg_vals[30]==1,T,F),
                        ifelse(command_arg_vals[31]==1,T,F)) 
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