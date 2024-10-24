### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
source("inflow_progr_immigr/functions/main_fcns.R")

# COMMAND
# nohup Rscript --vanilla mcmc_regr_model_terminal.R \
# sigma_F=0.23 \
# slowprogr_baseval=0.001 \
# slow_progr_expdep=0.05 \
# p_LT=0.9 \
# Ls_max=0.5 \
# Lf_max=0.25 \
# switch_year=2004 \
# epsilon=1e-04 \
# exp_acc_rate=0.25 \
# adapt_start=10 \
# max_scaling=3 \
# cov_weight=0.95 \
# cov_matr_start=5 \
# cov_shift=10 \
# n_length=100 \
# step_size_vect_scale=0.05 \
# print_all=100 \
# LT_rate_int=0 \
# flag_init_cond=0 \
# flag_init_cond_corr=0 > \
# output/inflow_progr_immigr/mcmc/regr_model/output_regr_mcmc.log 2>&1 &

# nohup Rscript --vanilla mcmc_regr_model_terminal.R sigma_F=0.23 slowprogr_baseval=0.001 \
# slow_progr_expdep=0.05 p_LT=0.9 Ls_max=0.5 Lf_max=0.25 switch_year=2004 epsilon=1e-04 \
# exp_acc_rate=0.25 adapt_start=10 max_scaling=3 cov_weight=0.95 cov_matr_start=5 cov_shift=10 \
# n_length=10000 step_size_vect_scale=0.05 print_all=100 LT_rate_int=0 \
# flag_init_cond=0 flag_init_cond_corr=0  \
# min_datapts=4 min_n_case=3 sigmaF_lower_bound=0.2 \
# > output/inflow_progr_immigr/mcmc/regr_model/output_regr_mcmc.log 2>&1 &

# CMD LINE ARGS
# sigma_F=command_arg_vals[1], 
# slowprogr_baseval=command_arg_vals[2], 
# slow_progr_expdep=command_arg_vals[3], 
# p_LT=command_arg_vals[4], 
# Ls_max=command_arg_vals[5], 
# Lf_max=command_arg_vals[6],
# switch_year=command_arg_vals[7],
# epsilon = command_arg_vals[8]
# exp_acc_rate = command_arg_vals[9]
# adapt_start = command_arg_vals[10]
# max_scaling = command_arg_vals[11]
# cov_weight = command_arg_vals[12]
# cov_matr_start = command_arg_vals[13]
# cov_shift = command_arg_vals[14]
# n_length = command_arg_vals[15]
# step_size_vect_scale = command_arg_vals[16]
# print_all = command_arg_vals[17]
# LT_rate_int=command_arg_vals[18]
# flag_init_cond=command_arg_vals[19]
# flag_init_cond_corr=command_arg_vals[20]
# min_datapts=command_arg_vals[21], 
# min_n_case=command_arg_vals[22],
# sigmaF_lower_bound=command_arg_vals[23]

#
# print arguments
print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# what are the cmd line args?
command_arg_vals <- as.numeric(parse_args(commandArgs(trailingOnly = TRUE)))
print("# cmd line arguments:"); print(paste0(command_arg_vals,collapse = " | "))

if (T) {
  
  # should we use an initial condition for 1975?
  flag_init_cond <- (command_arg_vals[19]==1)
  # should census data of 1981 be adjusted by subtracting 1975-1980 immigration
  flag_init_cond_corr <- (command_arg_vals[20]==1)
  
  # print(paste0("flag_init_cond_corr: ",flag_init_cond_corr))
  # print(paste0("flag_init_cond_corr: ",flag_init_cond_corr))
  

  # if (T) {
    
# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
    
# add longterm emigr to ETS dataframe
ETS_time_since_entry_imm <- ETS_time_since_entry_imm %>%
  mutate(suff_data_prev=n_datapts_prev>1) %>%
  # weighted average of long-term emigr rate
  rowwise() %>%
  mutate(LT_rate_int=mean(
    l_cntr_spec_params[[eth]]$LT_em_rate[(age_entry+1):(age+1)],na.rm=T)) %>%
  ungroup()

# fitting params
l_fitting <- list(
  fitting_array=list("sigma_F"=command_arg_vals[1],               # 1/4
                     "slowprogr_baseval"=command_arg_vals[2],     # 1/1e3
                     "slow_progr_expdep"=command_arg_vals[3],     # 0.05
                     "p_LT"=command_arg_vals[4]),                 # 0.6
  Ls_Lf_max=c("Ls"=command_arg_vals[5], 
              "Lf"=command_arg_vals[6]),# Ls_max, Lf_max
  min_datapts=command_arg_vals[21], 
  min_n_case=command_arg_vals[22],
  lower_bounds=c("sigma_F"=command_arg_vals[23],
                 "slowprogr_baseval"=0,
                 "slow_progr_expdep"=0,
                 "p_LT"=0.6),
  upper_bounds=rep(1, 4)
)


# RUN MCMC
l_regr_mod_simple_mcmc <- fcn_regr_mod_simple_mcmc(
  list_all_inputs=list(
    "fitting_array"=l_fitting$fitting_array,
    "switch_year"=command_arg_vals[7],                            # switch_year
    "Ls_Lf_max"=l_fitting$Ls_Lf_max,
    "ets_data"=ETS_time_since_entry_imm %>% 
      filter(n_datapts_prev>=l_fitting$min_datapts | all(n>=l_fitting$min_n_case) ) %>%
      mutate(LT_rate_int=command_arg_vals[18]),
    "df_cntr_spec_params"=lapply(names(l_cntr_spec_params), function(x) 
      l_cntr_spec_params[[x]]$df_fit_par) %>% bind_rows(),
    "l_adapt"=list("adapt_T_F"=T,
                   "epsilon"=command_arg_vals[8],                # epsilon
                   "exp_acc_rate"=command_arg_vals[9],           # exp_acc_rate
                   "start"=command_arg_vals[10],                 # adapt_start
                   "max_scaling"=command_arg_vals[11])           # max_scaling
  ),
  l_cov=list(cov_weight=command_arg_vals[12],                      # cov_weight
             cov_matr_start=command_arg_vals[13],                  # cov_matr_start
             cov_shift=command_arg_vals[14]),                      # cov_shift
  lower_bounds=l_fitting$lower_bounds,
  upper_bounds=l_fitting$upper_bounds,
  n_length=command_arg_vals[15],                                   # n_length
  step_size_vect=as.numeric(l_fitting$fitting_array)*command_arg_vals[16], # step_size_vect_scale
  print_every_nth=list(all_T_F=T,all=command_arg_vals[17],
                       accept_T_F=T,accept_n=5,acc_val=F)
)

write_csv(file = paste0("output/inflow_progr_immigr/mcmc/regr_model/",
            paste0( gsub("_","",names(l_fitting$fitting_array)), 
                  signif(as.numeric(colMeans(l_regr_mod_simple_mcmc %>% 
                   select(names(l_fitting$fitting_array)))),2),collapse="_"),
                        ".csv"), l_regr_mod_simple_mcmc)

  }