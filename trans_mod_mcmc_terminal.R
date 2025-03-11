### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
load(file="inflow_progr_immigr/inputs.Rdata")
# source("inflow_progr_immigr/functions/main_fcns.R")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
options(dplyr.summarise.inform=FALSE)

# # CMD LINE ARGS
# nohup Rscript --vanilla trans_mod_mcmc_terminal.R \
# niter=100 \
# mcmc_type=1 cov_matr_preload=0 cob_model_nonlin=1 \
# inflow_IND=3 inflow_PAK=3 inflow_BGD=3 inflow_SSA=3 \
# p_F_FIT_ON=1 sigma_F_FIT_ON=1 slow_progr_expdep_FIT_ON=1 \
# foi_uk_FIT_ON=1 foi_cob_FIT_ON=1 \
# p_F=0.2 sigma_F=0.3 slow_progr_expdep=0.3 \
# foi_IND=1e-3 foi_PAK=1e-3 foi_BGD=1e-3 foi_SSA=1e-3 \
# foi_uk_IND=1e-3 foi_uk_PAK=1e-3 foi_uk_BGD=1e-3 foi_uk_SSA=1e-3 \
# slowprogr_baseval=1e-6 k_recov=0.5 k_TB_death=0 \
# fast_emigr_dur=10 \
# k_recov_uk_scale=4
# foi_sel_opt=1 \
# slowprogrexpdep_uplim=0.5 p_F_uplim=1 \
# rel_step_size=1e-3 \
# exp_acc_rate=0.234 \
# covar_use_flag=1 covar_start=100 covar_def_weight=0.01 \
# use_trunc_distrib=1 \
# adapt_start=3 adapt_epsilon=1e-4 adapt_max_scaling=10 \
# print_freq_every_nth_acc=1 print_freq_every_nth_all_iter=10 \
# flag_init_cond=0 flag_init_cond_corr=0 \
# print_flags_acc=1 print_flags_rej=1 > \
# output/inflow_progr_immigr/mcmc/logs/nonlin_test.log 2>&1 &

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
                    "foi_cob"            # 8 (8-11)         
                    )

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
                    "foi_uk_India"=command_arg_vals[["foi_uk_IND"]],
                    "foi_uk_Pakistan"=command_arg_vals[["foi_uk_PAK"]],
                    "foi_uk_Bangladesh"=command_arg_vals[["foi_uk_BGD"]],
                    "foi_uk_Sub_Saharan_Africa"=command_arg_vals[["foi_uk_SSA"]],
                    "foi_cob_India"=command_arg_vals[["foi_IND"]], # 0.3
                    "foi_cob_Pakistan"=command_arg_vals[["foi_PAK"]], # 0.33
                    "foi_cob_Bangladesh"=command_arg_vals[["foi_BGD"]], # 0.08
                    "foi_cob_Sub_Saharan_Africa"=command_arg_vals[["foi_SSA"]] # 0.25
                    )

print("init_guess:")
print(init_guess)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ASSIGN FIXED PARAMS
# FOIs
if (any( grepl("foi", names(joint_CoB_UK_params$fixed_param_vals) ) )) {
    joint_CoB_UK_params$fixed_param_vals$foi_cob <- as.list(
                                  as.numeric(init_guess[grepl("foi",names(init_guess))]))
    names(joint_CoB_UK_params$fixed_param_vals$foi_cob) <- names(l_cntr_spec_params)
}


# others
non_foi_pars <- grep("foi",names(joint_CoB_UK_params$fixed_param_vals),value=T,invert = T)
joint_CoB_UK_params$fixed_param_vals[non_foi_pars] = as.list(init_guess[non_foi_pars])
rm(non_foi_pars)

print("fixed param:")
print(unlist(joint_CoB_UK_params$fixed_param_vals))

# emigration rates before 2004 same?
if ("fast_emigr_pre2004_manual" %in% names(command_arg_vals)) {
  joint_CoB_UK_params$fast_emigr_pre2004_manual <- (
            command_arg_vals[["fast_emigr_pre2004_manual"]]==1)
if ("fast_emigr_pre2004_scalefact" %in% names(command_arg_vals)) {
  joint_CoB_UK_params$fast_emigr_pre2004_scalefact <- 
    command_arg_vals[["fast_emigr_pre2004_scalefact"]]
  }
} else {
  joint_CoB_UK_params$fast_emigr_pre2004_manual=F
  
}

# emigr scaling
joint_CoB_UK_params$fast_emigr_switch$truthval <- (command_arg_vals[["fast_em_sw_T_F"]]==1 )
joint_CoB_UK_params$fast_emigr_switch$year <- command_arg_vals[["fast_em_sw_start"]]:
                                              command_arg_vals[["fast_em_sw_end"]]
joint_CoB_UK_params$fast_emigr_switch$scale_value <- command_arg_vals[["fast_em_sw_scale"]]

print((joint_CoB_UK_params$fast_emigr_switch))

# scaling of recovery of infect symptom cases in UK (compared to CoB)
joint_CoB_UK_params$fixed_param_vals$k_recov_uk_scale <- command_arg_vals[["k_recov_uk_scale"]]

# total inflows before 1975: *same* as in 1975, *zero*, or *gradually increasing*
# from starting point of (England simul) 
inflow_types <- c("same","zero","grad")

for (k_inflow in paste0("inflow_", c("IND","PAK", "BGD", "SSA") ) ) {
  if (k_inflow %in% names(command_arg_vals)) {
    print(paste0(k_inflow,": ", inflow_types[command_arg_vals[[k_inflow]]]))
    
    cntr_name <- c("IND"="India","PAK"="Pakistan",
                   "BGD"="Bangladesh","SSA"="Sub_Saharan_Africa")[[gsub("inflow_","",k_inflow)]]
    l_cntr_spec_params[[cntr_name]]$m_inflow_total_volumes <- fcn_linear_interp_matrix(
      mat=l_cntr_spec_params[[cntr_name]]$m_inflow_total_volumes,
      n=with(joint_CoB_UK_params,min(all_immigr_sources$year)-imm_flow_sim_start_yr)+1,
      type=inflow_types[command_arg_vals[[k_inflow]]])
   # name
    l_cntr_spec_params[[cntr_name]]$assumed_imm_flow <- inflow_types[command_arg_vals[[k_inflow]]]
    
    print(round(rowSums(l_cntr_spec_params[[cntr_name]]$m_inflow_total_volumes)))
  }
  
}

joint_CoB_UK_params$assumed_imm_flow <- lapply(l_cntr_spec_params, `[[`, "assumed_imm_flow")


### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### PRINT
print("fixed_param_vals: "); print(joint_CoB_UK_params$fixed_param_vals)

print("fit_param_names: "); print(joint_CoB_UK_params$fit_param_names)

print("fit param init values:")
print(init_guess[grep(paste0(c(joint_CoB_UK_params$fit_param_names),collapse="|"),
                      names(init_guess),value=T)])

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
                list_ets=l_data$l_ets_plot_multi_cntr)
  }
} else {
  l_ets_data <- l_data$l_ets_plot_multi_cntr
}


### ### ### ### ### ### ### ### ### ### ### ### 
# variable infectiousness by age
if ("vect_inf_agedep" %in% names(command_arg_vals)) {
if (command_arg_vals[["vect_inf_agedep"]]==1) {
joint_CoB_UK_params$vect_infness <- with(list(
  xval=0:(joint_CoB_UK_params$n_age-1), 
  ymin=command_arg_vals[["vect_inf_ymin"]], # 1/20
  x_half=command_arg_vals[["vect_inf_x_half"]], # 8,
  k=command_arg_vals[["vect_inf_k"]]), # , #4
  ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
} else {
    joint_CoB_UK_params$vect_infness <- rep(1,joint_CoB_UK_params$n_age) 
      }
  } else {
    joint_CoB_UK_params$vect_infness <- rep(1,joint_CoB_UK_params$n_age) 
}

# START MCMC
if (T) {
  init_guess_means <- init_guess[grep(paste0(c(joint_CoB_UK_params$fit_param_names),collapse="|"),
                      names(init_guess),value=T)]
  print("prior means:")
  print(init_guess_means)
  
# set up all MCMC params
l_mcmc_loop <- fcn_set_l_mcmc_all_param(
    niter=command_arg_vals[["niter"]],
    type=c("manual","last_mcmc")[command_arg_vals[["mcmc_type"]] ],
    df_mcmc = NA,
    prior_means=init_guess_means,
    joint_params = joint_CoB_UK_params,
    folder_path = "output/inflow_progr_immigr/mcmc/",
    cntr_names = names(l_cntr_spec_params),
    lower_lim_pars=NA,
    upper_lim_pars=c("p_F"=command_arg_vals[["p_F_uplim"]],
                      "slow_progr_expdep"=command_arg_vals[["slowprogrexpdep_uplim"]] ), 
    unif_distr_max=c("foi_cob"=1,"foi_uk"=1,"p_F"=1,"slow_progr_expdep"=1,"sigma_F"=1),
    l_step_size=list(sd_scale=1,rel_step_size_scalar=command_arg_vals[["rel_step_size"]]),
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

# infections in CoB: modelled linearly or nonlin?
if ( any(grepl("cob_model_nonlin",names(command_arg_vals))) ) {
  if (command_arg_vals[["cob_model_nonlin"]]==1) {
  joint_CoB_UK_params$uk_nonlin_flag=T} else {
    joint_CoB_UK_params$uk_nonlin_flag=F
  }
}


# preload covariance matrix
if ( any(grepl("cov_matr_preload",names(command_arg_vals))) ) {
if (command_arg_vals[["cov_matr_preload"]]==1) {
  print("load prev cov matr estimate")
  load("inflow_progr_immigr/cov_matr_log_preload.Rdata")
  l_mcmc_loop$l_covar$covar_matr_def <- cov_matr_log
  print(signif(l_mcmc_loop$l_covar$covar_matr_def,3))
}
}

# emigration rates consistent with global settings
if ( any(grepl("fast_emigr_dur",names(command_arg_vals))) ) {
joint_CoB_UK_params$fast_emigr_dur <- command_arg_vals[["fast_emigr_dur"]]
}

l_cntr_spec_params <- fcn_check_set_fast_emigr_matr(
  joint_pars = joint_CoB_UK_params,
  l_cntr_spec = l_cntr_spec_params)


print("joint_CoB_UK_params$fast_emigr_dur:")
print(joint_CoB_UK_params$fast_emigr_dur)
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
df_mcmc_params <- fcn_run_mcmc(
        list_mcmc_params = l_mcmc_loop,
        joint_params = joint_CoB_UK_params,
		# !!!! FULL DATASET OR TRUNCATED?
        list_data=l_data,
        list_cntr_spec=l_cntr_spec_params,
		print_freq_every_nth = c(command_arg_vals[["print_freq_every_nth_acc"]],
                           command_arg_vals[["print_freq_every_nth_all_iter"]]),
		print_flags_acc_rej=c(ifelse(command_arg_vals[["print_flags_acc"]]==1,T,F),
                        ifelse(command_arg_vals[["print_flags_rej"]]==1,T,F)),
		rtmv_alg_type = "rejection" )

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  mcmc_filename <- fcn_mcmc_filename(
                       foldername=l_mcmc_loop$folder_path,
                       list_mcmc_loop=l_mcmc_loop,
                       joint_pars=joint_CoB_UK_params,
                       filetype="Rdata")
  
# Check if the file exists and modify the filename if necessary
if (file.exists(mcmc_filename)) {
  base <- tools::file_path_sans_ext(mcmc_filename) # Remove extension
  ext <- tools::file_ext(mcmc_filename)           # Get extension
  timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
  mcmc_filename <- paste0(base, "_", timestamp, ".", ext)
}
  
  # print settings into log file
  print( Filter(function(x) { (is.numeric(x) | is.character(x) | is.logical(x)) && 
      (is.null(dim(x)) || length(dim(x)) == 1) }, joint_CoB_UK_params) )
  message(mcmc_filename)
  # write csv: # write_csv(file = mcmc_filename, df_mcmc_params)
  # save all objects
  save(list = c("l_cntr_spec_params",
                "joint_CoB_UK_params",
                "l_mcmc_loop",
                "df_mcmc_params"),
       file = mcmc_filename )
}

} # IF gate
