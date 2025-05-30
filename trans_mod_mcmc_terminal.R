### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
load(file="inflow_progr_immigr/l_params.Rdata")
# source("inflow_progr_immigr/functions/main_fcns.R")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
options(dplyr.summarise.inform=FALSE)

# # CMD LINE ARGS
# nohup Rscript --vanilla trans_mod_mcmc_terminal.R \
# niter=100 \
# mcmc_type=1 cov_matr_preload=0 \
# p_F_FIT_ON=1 sigma_F_FIT_ON=1 slow_progr_expdep_FIT_ON=1 \
# foi_uk_FIT_ON=1 foi_cob_FIT_ON=1 \
# uk_trend_FIT_ON=1  cob_trend_FIT_ON=1 \
# p_F=0.2 sigma_F=0.3 slow_progr_expdep=0.1 \
# foi_IND=0.001 foi_PAK=0.001 foi_BGD=0.001 foi_SSA=0.001 \
# foi_uk_IND=0.0001 foi_uk_PAK=0.0001 foi_uk_BGD=0.0001 foi_uk_SSA=0.0001 \
# slowprogr_baseval=1e-4 k_recov=0.5 k_TB_death=0 \
# nonlin_flag_CoB=0 nonlin_flag_UK=0 \
# backgr_emig_truthval=0 \
# imm_scaling_truthval=0 imm_scaling_start_yr=2000 \
# slowprogrexpdep_uplim=0.5 p_F_uplim=1 sigma_F_uplim=1 \
# foi_cob_uplim=7e-3 foi_uk_uplim=5e-3 \
# rel_step_size=1e-3 \
# exp_acc_rate=0.234 \
# covar_use_flag=1 covar_start=100 covar_def_weight=0.01 \
# use_trunc_distrib=1 \
# adapt_start=3 adapt_epsilon=1e-4 adapt_max_scaling=10 \
# print_freq_every_nth_acc=1 print_freq_every_nth_all=10 \
# flag_init_cond=0 flag_init_cond_corr=0 \
# print_flags_acc=1 print_flags_rej=1 > \
# output/inflow_progr_immigr/mcmc/logs/nonlin_test.log 2>&1 &
#
####
# backgr_emig_start_age_gr=1 \
# backgr_emig_max_n_tse=1 \
# backgr_emig_start_IND=2009 backgr_emig_start_PAK=2011 backgr_emig_start_BGD=2011 backgr_emig_start_SSA=2004 \
# backgr_emig_stop_IND=2018 backgr_emig_stop_IND=2014 backgr_emig_stop_IND=2014 backgr_emig_stop_IND=2014 \  
# backgr_emig_rate_IND=0.05 backgr_emig_rate_PAK=0 backgr_emig_rate_BGD=0 backgr_emig_rate_SSA=0 \
###

# print arguments
command_arg_vals <- parse_args(commandArgs(trailingOnly=TRUE))
print(command_arg_vals)
print("# values:"); print(paste0(command_arg_vals,collapse=" | "))

  
# should we use an initial condition for 1975?
  flag_init_cond <- command_arg_vals[["flag_init_cond"]]==1
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
  flag_init_cond_corr <- command_arg_vals[["flag_init_cond_corr"]]==1

# parameters
all_adj_params <- c("p_F",               # 1
                    "sigma_F",           # 2
                    "slowprogr_baseval", # 3
                    "slow_progr_expdep", # 4
                    "k_recov",           # 5
                    "k_TB_death",        # 6
                    "foi_uk",            # 7
                    "foi_cob",            # 8 (8-11)
                    "uk_trend",
                    "cob_trend")

  print("all_adj_params: "); print(all_adj_params)
  # fit params
  fit_param_names <- gsub("_FIT_ON","",grep("_FIT_ON",names(command_arg_vals),value = T))
  
  print("fit_param_names: "); print(fit_param_names)
  
  # create params from scratch (slow) or load them
  # create_params_from_scratch <- command_arg_vals[["create_params_flag"]]==1
  
  # # load all params
  # source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
  # load("inflow_progr_immigr/inputs.Rdata")
  print("global params loaded")
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign the fitting params
# l_mcmc_loop <- list()
init_guess = c(    "p_F"=command_arg_vals[["p_F"]], # 0.23
                    "sigma_F"=command_arg_vals[["sigma_F"]], # 0.26
                    "slowprogr_baseval"=command_arg_vals[["slowprogr_baseval"]], # 1/1e4
                    "slow_progr_expdep"=command_arg_vals[["slow_progr_expdep"]], # 0.1
                    "k_recov"=command_arg_vals[["k_recov"]],
                    "k_TB_death"=command_arg_vals[["k_TB_death"]],
                    # foi params
                    "foi_uk_India"=command_arg_vals[["foi_uk_IND"]],
                    "foi_uk_Pakistan"=command_arg_vals[["foi_uk_PAK"]],
                    "foi_uk_Bangladesh"=command_arg_vals[["foi_uk_BGD"]],
                    "foi_uk_Sub_Saharan_Africa"=command_arg_vals[["foi_uk_SSA"]],
                    #####
                    "foi_cob_India"=command_arg_vals[["foi_IND"]], # 0.3
                    "foi_cob_Pakistan"=command_arg_vals[["foi_PAK"]], # 0.33
                    "foi_cob_Bangladesh"=command_arg_vals[["foi_BGD"]], # 0.08
                    "foi_cob_Sub_Saharan_Africa"=command_arg_vals[["foi_SSA"]], # 0.25
                    #####
                    # uk_trend
                    "uk_trend_yr"=ifelse(any(grepl("uk_trend_yr",names(command_arg_vals))),
                                        command_arg_vals[["uk_trend_yr"]], NA), 
                    "uk_trend_coef"=ifelse(any(grepl("uk_trend_coef",names(command_arg_vals))),
                                        command_arg_vals[["uk_trend_coef"]],NA),
                    # cob_trend
                    "cob_trend_yr"=ifelse(any(grepl("cob_trend_yr",names(command_arg_vals))),
                                        command_arg_vals[["cob_trend_yr"]],NA),
                    "cob_trend_coef"=ifelse(any(grepl("cob_trend_coef",names(command_arg_vals))),
                                        command_arg_vals[["cob_trend_coef"]],NA) 
                    )

init_guess <- init_guess[!is.na(init_guess)]

print("init_guess:")
print(init_guess)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ASSIGN FIXED PARAMS
# FOIs
if (any( grepl("foi", names(l_params$joint$fixed_param_vals) ) )) {
    l_params$joint$fixed_param_vals$foi_cob <- as.list(
                                  as.numeric(init_guess[grepl("foi",names(init_guess))]))
    names(l_params$joint$fixed_param_vals$foi_cob) <- names(l_params$cntr_spec)
}


# others
non_foi_pars <- grep("foi",names(l_params$joint$fixed_param_vals),value=T,invert = T)
l_params$joint$fixed_param_vals[non_foi_pars] <- as.list(init_guess[non_foi_pars])
rm(non_foi_pars)

print("fixed param:")
print(unlist(l_params$joint$fixed_param_vals))

# shld the model be linear or nonlin in CoB and in UK?
l_params$joint$nonlin_flag$CoB <- (command_arg_vals[["nonlin_flag_CoB"]]==1)
l_params$joint$nonlin_flag$UK <- (command_arg_vals[["nonlin_flag_UK"]]==1)

# start year of immigr
if ( any(grepl("imm_flow_sim_start_yr",names(command_arg_vals))) ) {
  
  l_params$joint$imm_flow_sim_start_yr <- command_arg_vals[["imm_flow_sim_start_yr"]]
  
}

# background emigration rate
# background emigr rates: if, when, from what age
if ( any(grepl("backgr_emig_truthval",names(command_arg_vals))) ) {
backgr_emig_truthval <- (command_arg_vals[["backgr_emig_truthval"]]==1)

# backgr emigr rates
if (backgr_emig_truthval){
  
  l_params$cntr_spec <- fcn_assign_backgr_em_rates(
  list_pars = l_params,
  start_yr=list("India"=command_arg_vals[["backgr_emig_start_IND"]],
                "Pakistan"=command_arg_vals[["backgr_emig_start_PAK"]],
                 "Bangladesh"=command_arg_vals[["backgr_emig_start_BGD"]],
                  "Sub_Saharan_Africa"=command_arg_vals[["backgr_emig_start_SSA"]]),
  stop_yr=list("India"=command_arg_vals[["backgr_emig_stop_IND"]],
               "Pakistan"=command_arg_vals[["backgr_emig_stop_PAK"]],
               "Bangladesh"=command_arg_vals[["backgr_emig_stop_BGD"]],
                "Sub_Saharan_Africa"=command_arg_vals[["backgr_emig_stop_SSA"]] ),
    max_n_tse=command_arg_vals[["backgr_emig_max_n_tse"]],
    start_age_gr=command_arg_vals[["backgr_emig_start_age_gr"]],
  em_rate_vals=c("India"=command_arg_vals[["backgr_emig_rate_IND"]],
                 "Pakistan"=command_arg_vals[["backgr_emig_rate_PAK"]],
                 "Bangladesh"=command_arg_vals[["backgr_emig_rate_BGD"]],
                 "Sub_Saharan_Africa"=command_arg_vals[["backgr_emig_rate_SSA"]] )   )
} else {
# set to zero if set to false
l_params$cntr_spec <- fcn_assign_backgr_em_rates(list_pars = l_params)
}
# set to zero if no option spec'd
l_params$cntr_spec <- fcn_assign_backgr_em_rates(list_pars = l_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# immigration scale-up
if ( any(grepl("imm_scaling_truthval",names(command_arg_vals))) ) {
  l_params$joint$flag_imm_scaling <- list()
  l_params$joint$flag_imm_scaling$truthval <- (command_arg_vals[["imm_scaling_truthval"]]==1)
if (l_params$joint$flag_imm_scaling$truthval) {
  l_params$joint$flag_imm_scaling$start_yr <- command_arg_vals[["imm_scaling_start_yr"]]
  l_params$cntr_spec <- fcn_assign_immigr_scaling(
                        list_cntr_spec = l_params$cntr_spec,
                        joint_pars = l_params$joint)
}
}

# scaling of recovery of infect symptom cases in UK (compared to CoB)
if ( any(grepl("k_recov_uk_scale",names(command_arg_vals))) ) {
l_params$joint$fixed_param_vals$k_recov_uk_scale <- command_arg_vals[["k_recov_uk_scale"]]
}

# total inflows before 1975: *same* as in 1975, *zero*, or *gradually increasing*
# from starting point of (England simul) 

if ( any(grepl("assumed_imm_flow",names(command_arg_vals))) ) {
  infl_type <- c("grad","zero","same")
  l_params$joint$assumed_imm_flow <- infl_type[command_arg_vals[["assumed_imm_flow"]] ]

} # else { l_params$joint$assumed_imm_flow <- "gradual" }

if ( any(grepl("LLH_age_struct",names(command_arg_vals))) ) {
l_params$joint$LLH_age_struct <- list("calc"=command_arg_vals[["LLH_age_struct_calc"]],
                                      "LLH"=command_arg_vals[["LLH_age_struct_incl_LLH"]])
}



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data and emigr matrices (dimensions) shld be in line w/ model settings

l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### PRINT
print("fixed_param_vals: "); print(l_params$joint$fixed_param_vals)

print("fit_param_names: "); print(l_params$joint$fit_param_names)

print("fit param init values:")
print(init_guess[grep(paste0(c(l_params$joint$fit_param_names),collapse="|"),
                      names(init_guess),value=T)])

print("immigration flow start yr in model:")
print(l_params$joint$imm_flow_sim_start_yr)
print("max t_since_imm")
print(with(l_params$joint, (sim_end_yr-imm_flow_sim_start_yr)/d_age))
print("dim emigr matrix")
print(with(l_params, dim(cntr_spec$India$K_emigr$all) ))
print("max n_tse in ETS data")
print(max(l_params$data$l_ets_plot_multi_cntr$India$matr_ets$n_tse))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TRUNCATE the data? 
if (hasName(name="truncate_ETS_data",command_arg_vals)){
  if (command_arg_vals[["truncate_ETS_data"]]>0) {
  l_ets_data <- fcn_trunc_ets_by_tsince_age(
        type = c("age","n_t_since")[
                      command_arg_vals[["truncate_by_age_ntsince"]]], 
        n_age = c(command_arg_vals[["truncate_index"]],NA)[
                      command_arg_vals[["truncate_by_age_ntsince"]]], 
        n_t_since=c(NA,command_arg_vals[["truncate_index"]])[
                      command_arg_vals[["truncate_by_age_ntsince"]]],
                list_ets=l_params$data$l_ets_plot_multi_cntr)
  }
} else {
  l_ets_data <- l_params$data$l_ets_plot_multi_cntr
}


### ### ### ### ### ### ### ### ### ### ### ### 
# variable infectiousness by age
if ("vect_inf_agedep" %in% names(command_arg_vals)) {
if (command_arg_vals[["vect_inf_agedep"]]==1) {
l_params$joint$vect_infness <- with(list(
  xval=0:(l_params$joint$n_age-1), 
  ymin=command_arg_vals[["vect_inf_ymin"]], # 1/20
  x_half=command_arg_vals[["vect_inf_x_half"]], # 8,
  k=command_arg_vals[["vect_inf_k"]]), # , #4
  ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
} else {
    l_params$joint$vect_infness <- rep(1,l_params$joint$n_age) 
      }
  } else {
    l_params$joint$vect_infness <- rep(1,l_params$joint$n_age) 
}

# START MCMC
if (T) {
  init_guess_means <- init_guess[grep(paste0(c(l_params$joint$fit_param_names),collapse="|"),
                      names(init_guess),value=T)]
  print("prior means:")
  print(init_guess_means)
  
  # lower lim par vals
  if (any(grepl("trend_yr|trend_coef",names(command_arg_vals)))) {
  lower_lim_vals <- c("uk_trend.yr"=1950,
                     "uk_trend.coeff"=-2,
                     "cob_trend.yr"=1950,
                      "cob_trend.coeff"=-2) } else {
  lower_lim_vals <- NA }
  
  # upper lim par vals
  upper_lim_vals <- c(
      "p_F"=command_arg_vals[["p_F_uplim"]],
      "sigma_F"=command_arg_vals[["sigma_F_uplim"]],
      "slow_progr_expdep"=min(with(l_params$joint,log(3/fixed_param_vals$slowprogr_baseval)/n_age),1/2),
      "foi_cob"=command_arg_vals[["foi_cob_uplim"]], # 70/1e4
		  "foi_uk"=command_arg_vals[["foi_uk_uplim"]], # 30/1e4
      "uk_trend.yr"=2018L, 
		  "uk_trend.coeff"=2, 
      "cob_trend.yr"=2018L, 
		  "cob_trend.coeff"=2)
  if (!any(grepl("trend",names(command_arg_vals)))) {
  upper_lim_vals <- upper_lim_vals[!grepl("trend",names(upper_lim_vals))]
    }
  
  print("lower_lim_vals:"); print(lower_lim_vals)
  print("upper_lim_vals:"); print(upper_lim_vals)
  
  print("fit_param_names:"); print(fit_param_names)
  
# set up all MCMC params
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    niter=command_arg_vals[["niter"]],
    type=c("manual","last_mcmc")[command_arg_vals[["mcmc_type"]] ],
    df_mcmc = NA,
    fit_param_names = fit_param_names,
    prior_means=init_guess_means,
    joint_params = l_params$joint,
    folder_path = "output/inflow_progr_immigr/mcmc/",
    cntr_names = names(l_params$cntr_spec),
    lower_lim_pars=lower_lim_vals,
    upper_lim_pars=upper_lim_vals,
    l_step_size=list(sd_scale=1,
                     rel_step_size_scalar=command_arg_vals[["rel_step_size"]]),
    # COVAR matrix settings
    l_covar=list( covar_use_flag=command_arg_vals[["covar_use_flag"]]==1,
                  block_covar=F, # if T then NO covariance btwn FOIs
                  covar_start=command_arg_vals[["covar_start"]], # 100,200
  	              # covar_range=command_arg_vals[["covar_range"]], # 50,100
  	              covar_def_weight=command_arg_vals[["covar_def_weight"]], # 0.05
                  min_eig_val=1e-8,
                  use_trunc_distrib=c(T,F)[command_arg_vals[["use_trunc_distrib"]] ]),
    l_adapt=list(
						"adapt_T_F"=T,
    	      "epsilon"=command_arg_vals[["adapt_epsilon"]],
    	      "exp_acc_rate"=command_arg_vals[["exp_acc_rate"]],
		        "start"=command_arg_vals[["adapt_start"]],
    		    "max_scaling"=command_arg_vals[["adapt_max_scaling"]]))


# preload covariance matrix
if ( any(grepl("cov_matr_preload",names(command_arg_vals))) ) {
  if (command_arg_vals[["cov_matr_preload"]]==1) {
    print("load prev cov matr estimate")
    load("inflow_progr_immigr/cov_matr_log_preload.Rdata")
    l_mcmc_loop$l_covar$covar_matr_def <- cov_matr_log
    print(signif(l_mcmc_loop$l_covar$covar_matr_def,3))
  }
}

# # emigration rates consistent with global settings
# if ( any(grepl("fast_emigr_dur",names(command_arg_vals))) ) {
# l_params$joint$fast_emigr_dur <- command_arg_vals[["fast_emigr_dur"]]
# }
# 
# l_params$cntr_spec <- fcn_check_set_fast_emigr_matr(
#   joint_pars = l_params$joint,
#   l_cntr_spec = l_params$cntr_spec)


# print("l_params$joint$fast_emigr_dur:")
# print(l_params$joint$fast_emigr_dur)
# message("l_mcmc_loop created")
print("l_mcmc_loop$l_covar$block_covar:")
print(l_mcmc_loop$l_covar$block_covar)
##
print("l_mcmc_loop$l_covar$covar_use_flag:")
print(l_mcmc_loop$l_covar$covar_use_flag)
##
print("param_upper_lims:")
print(l_mcmc_loop$priors$param_upper_lims)
##
print("param_lower_lims:")
print(l_mcmc_loop$priors$param_lower_lims)
##
print("l_mcmc_loop$priors$means:")
print(unlist(l_mcmc_loop$priors$means))
##
print("l_mcmc_loop$priors$SD:")
print(unlist(l_mcmc_loop$priors$SD))



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# RUN
l_mcmc_loop$df_mcmc_params <- fcn_run_mcmc(
  list_mcmc_params = l_mcmc_loop,
  joint_params = l_params$joint,
  # !!!! FULL DATASET OR TRUNCATED?
  list_data=l_params$data,
  list_cntr_spec=l_params$cntr_spec,
  print_freq_every_nth = c(command_arg_vals[["print_freq_every_nth_acc"]],
    command_arg_vals[["print_freq_every_nth_all"]]),
  print_flags_acc_rej=c(ifelse(command_arg_vals[["print_flags_acc"]]==1,T,F),
    ifelse(command_arg_vals[["print_flags_rej"]]==1,T,F)),
  rtmv_alg_type = "rejection" )

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  mcmc_filename <- gsub(",","_",
    paste0(l_mcmc_loop$folder_path,
           fcn_appendto_l_mcmc_loop(
             list_mcmc_loop=l_mcmc_loop, 
             list_pars=l_params)$param_subfolder,".Rdata") )

  # Check if the file exists and modify the filename if necessary
  if (file.exists(mcmc_filename)) {
    base <- tools::file_path_sans_ext(mcmc_filename) # Remove extension
    ext <- tools::file_ext(mcmc_filename)           # Get extension
    timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
    mcmc_filename <- paste0(base, "_", timestamp, ".", ext)
  }
  
  # print settings into log file
  print( Filter(function(x) { (is.numeric(x) | is.character(x) | is.logical(x)) && 
      (is.null(dim(x)) || length(dim(x)) == 1) }, l_params$joint) )
  message(mcmc_filename)
  # save all objects
  save(list = c("l_params",
    "l_mcmc_loop"),
    file = mcmc_filename )
}

} # IF gate

# fcn_mcmc_filename( # foldername=l_mcmc_loop$folder_path,
# list_mcmc_loop=l_mcmc_loop,
# list_pars=l_params,
# filetype="Rdata")