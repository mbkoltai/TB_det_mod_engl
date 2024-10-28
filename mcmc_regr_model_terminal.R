### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
source("inflow_progr_immigr/functions/main_fcns.R")

# COMMAND
# nohup Rscript --vanilla mcmc_regr_model_terminal.R \
# n_length=10000 step_size_vect_scale=0.03 \
# min_datapts=4 min_n_case=3 \
# max_Ls=0.5 max_Lf=0.1 min_sigmaF=0.25 \
# LT_rate_overwrite=0 switch_year=2004 \
# sigma_F=0.5 slowprogr_baseval=0.0025 slow_progr_expdep=0.05 p_LT=1 \
# epsilon=1e-04 exp_acc_rate=0.25 adapt_start=10 max_scaling=3 \
# cov_weight=0.95 cov_matr_start=5 cov_shift=10 \
# print_all=100 print_accept_n=10 \
# flag_init_cond=0 flag_init_cond_corr=0 \
# > output/inflow_progr_immigr/mcmc/regr_model/logs/output_maxLs0.5Lf0.1_minsigmaF0.25_nlength10e3.log 2>&1 &

# print arguments
print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# what are the cmd line args?
command_arg_vals <- parse_args(commandArgs(trailingOnly = TRUE)) # as.numeric
print("# values:"); print(paste0(command_arg_vals,collapse=" | "))
# print(command_arg_vals["cov_matr_start"]*100)

# should we use an initial condition for 1975?
flag_init_cond <- (command_arg_vals["flag_init_cond"]==1)
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
flag_init_cond_corr <- (command_arg_vals["flag_init_cond_corr"]==1)

# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

# add longterm emigr to ETS dataframe
ETS_time_since_entry_imm <- ETS_time_since_entry_imm %>%
  rowwise() %>%
  mutate(LT_rate_int=mean(
    l_cntr_spec_params[[eth]]$LT_em_rate[(age_entry+1):(age+1)],na.rm=T)) %>%
  ungroup()

# fitting params
l_fitting <- list(
  fitting_array=list("sigma_F"=as.numeric(command_arg_vals["sigma_F"]),               # 1/4
                     "slowprogr_baseval"=as.numeric(command_arg_vals["slowprogr_baseval"]),     # 1/1e3
                     "slow_progr_expdep"=as.numeric(command_arg_vals["slow_progr_expdep"]),     # 0.05
                     "p_LT"=as.numeric(command_arg_vals["p_LT"]) ),                 # 0.6
  Ls_Lf_max=c("Ls"=as.numeric(command_arg_vals["max_Ls"]),
              "Lf"=as.numeric(command_arg_vals["max_Lf"])),# Ls_max, Lf_max
  min_datapts=as.numeric(command_arg_vals["min_datapts"]), 
  min_n_case=as.numeric(command_arg_vals["min_n_case"]),
  lower_bounds=c("sigma_F"=as.numeric(command_arg_vals["min_sigmaF"]),
                 "slowprogr_baseval"=0,
                 "slow_progr_expdep"=0,
                 "p_LT"=1/2),
  upper_bounds=rep(1, 4)
)

# print("data input")
# head(ETS_time_since_entry_imm %>% 
#        filter(n_datapts_prev>=l_fitting$min_datapts | all(n>=l_fitting$min_n_case) ) %>%
#        mutate(LT_rate_int=as.numeric(command_arg_vals["LT_rate_int"])), 3)

print("launching MCMC")

if (T) {
  # RUN MCMC
  l_regr_mod_simple_mcmc <- fcn_regr_mod_simple_mcmc(
    list_all_inputs=list(
      "fitting_array"=l_fitting$fitting_array,
      "switch_year"=as.numeric(command_arg_vals["switch_year"]),
      "Ls_Lf_max"=l_fitting$Ls_Lf_max,
      "ets_data"=ETS_time_since_entry_imm %>% 
        filter(n_datapts_prev>=l_fitting$min_datapts | all(n>=l_fitting$min_n_case) ) %>%
        mutate(LT_rate_int=as.numeric(command_arg_vals["LT_rate_overwrite"])),
      "df_cntr_spec_params"=lapply(names(l_cntr_spec_params), function(x) 
        l_cntr_spec_params[[x]]$df_fit_par) %>% bind_rows(),
      "l_adapt"=list("adapt_T_F"=T,
                     "epsilon"=as.numeric(command_arg_vals["epsilon"]),           # epsilon
                     "exp_acc_rate"=as.numeric(command_arg_vals["exp_acc_rate"]), # exp_acc_rate
                     "start"=as.numeric(command_arg_vals["adapt_start"]), # adapt_start
                     "max_scaling"=as.numeric(command_arg_vals["max_scaling"]) ) # max_scaling
    ),
    l_cov=list(cov_weight=as.numeric(command_arg_vals["cov_weight"]),            # cov_weight
               cov_matr_start=as.numeric(command_arg_vals["cov_matr_start"]),    # cov_matr_start
               cov_shift=as.numeric(command_arg_vals["cov_shift"])),              # cov_shift
    lower_bounds=l_fitting$lower_bounds,
    upper_bounds=l_fitting$upper_bounds,
    n_length=as.numeric(command_arg_vals["n_length"]),                           # n_length
    step_size_vect=as.numeric(l_fitting$fitting_array)*command_arg_vals["step_size_vect_scale"],
    print_every_nth=list(all_T_F=T,
                         all=as.numeric(command_arg_vals["print_all"]),
                         accept_T_F=T,
                         accept_n=as.numeric(command_arg_vals["print_accept_n"]),
                         acc_val=F)
  )
  
  print("MCMC done! Dimensions:")
  print(dim(l_regr_mod_simple_mcmc))
  
  write_csv(file=paste0("output/inflow_progr_immigr/mcmc/regr_model/",
                        paste0( gsub("_","",names(l_fitting$fitting_array)), 
                                signif(as.numeric(colMeans(l_regr_mod_simple_mcmc %>% 
                                  select(names(l_fitting$fitting_array)))),2),collapse="_"),"_",
                        paste0(names(l_fitting$Ls_Lf_max),"max",l_fitting$Ls_Lf_max,collapse = "_"),
                        ".csv"), l_regr_mod_simple_mcmc)
  
}