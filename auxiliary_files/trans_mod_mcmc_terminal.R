### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN WITH
# bash auxiliary_files/run_mcmc_transm_model.sh
# R script is in
# trans_mod_mcmc_terminal.R
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load main functions
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
options(dplyr.summarise.inform=F)
### ### ### ### ### ### ### ### ### ### ### ### 

# print arguments
# print("raw args: "); print(commandArgs(trailingOnly=T))
command_arg_vals <- parse_args(commandArgs(trailingOnly=T))

# file path for Rdata file
print(paste0("file path: ",command_arg_vals[["out_file_name"]]))

print("command_arg_vals:") # ; print(names(command_arg_vals))
# print("# values:"); print(paste0(command_arg_vals,collapse=" | "))
cat(paste(names(command_arg_vals), command_arg_vals, sep="=", collapse="\n"), "\n")

# list of settings
l_set <- list()
  
# should we use an initial condition for 1975?
if (any(grepl("flag_init",names(command_arg_vals)))) {
  l_set$flag_init_cond <- command_arg_vals[["flag_init_cond"]]==1
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
  l_set$flag_init_cond_corr <- command_arg_vals[["flag_init_cond_corr"]]==1
}

# fitting parameters
l_set$fit_param_names <- gsub("_FIT_ON","",
  grep("_FIT_ON",names(command_arg_vals),value=T))
  
  print("fit_param_names: "); print(l_set$fit_param_names)
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign the fitting params
# l_mcmc <- list()
l_set$init_guess <- command_arg_vals[l_set$fit_param_names]

# print("init_guess:")
# print(l_set$init_guess)

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# shld there be a time trend for FoIs
if (any(grepl("foi_cob_trend_truthval",names(command_arg_vals)))) {
  l_params$joint$foi_cob_trend_truthval <- (command_arg_vals[["foi_cob_trend_truthval"]]==1)
} else {  l_params$joint$foi_cob_trend_truthval <- F }

if (any(grepl("foi_uk_trend_truthval",names(command_arg_vals)))) {
  l_params$joint$foi_uk_trend_truthval <- (command_arg_vals[["foi_uk_trend_truthval"]]==1)
} else {  l_params$joint$foi_uk_trend_truthval <- F }

# if this is set as a fitting param, but global param was set to F,
# it shld be forced to T
if (any(grepl("cob_trend_coeff", l_set$fit_param_names )) & 
    l_params$joint$foi_cob_trend_truthval==F    ) {
  l_params$joint$foi_cob_trend_truthval <- T
  print("cob trend coeff is a fitting param, 
    but foi_cob_trend_truthval was set to F, forcing to T")
}

if ( any(grepl("uk_trend_coeff", l_set$fit_param_names )) & 
    l_params$joint$foi_uk_trend_truthval==F ) {
  l_params$joint$foi_uk_trend_truthval <- T
  print("uk trend coeff is a fitting param, 
    but foi_uk_trend_truthval was set to F, forcing to T")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
rewrite_region <- function(code) {
  mapping <- c(
    IND = "India",
    PAK = "Pakistan",
    BGD = "Bangladesh",
    SSA = "Sub_Saharan_Africa"
  )
  return(unname(mapping[code]))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ASSIGN FIXED PARAMS

full_param_list <- lapply(   l_params$joint$all_adj_params,   \(x) {
  if (grepl("foi_uk|foi_cob|cob_trend_coeff", x)) {
    paste0(x, c("_IND", "_PAK", "_BGD", "_SSA"))
    } else {x}   } ) %>% unlist()

fixed_par_names <- setdiff(
        # l_params$joint$all_adj_params,
        full_param_list,
        l_set$fit_param_names
        # unique(gsub("_IND|_PAK|_BGD|_SSA","",l_set$fit_param_names)) 
        )
print("fixed_par_names:"); print(paste0(fixed_par_names,collapse=" | "))

# is there an exponential decay model for FoI CoB?
if (any(grepl("foi_cob_exp_decay",names(command_arg_vals)))) {
  l_params$joint$foi_cob_exp_decay <- (command_arg_vals[["foi_cob_exp_decay"]]==1)
}

# print("command_arg_vals:"); 
command_arg_vals_filt <- command_arg_vals[
              grep("truthval|uplim",names(command_arg_vals),value=T,invert=T)]
fixed_param_vals <- as.list(command_arg_vals_filt[fixed_par_names])
fixed_param_vals <- fixed_param_vals[!is.na(fixed_param_vals)]
fixed_param_vals <- fixed_param_vals[!is.null(fixed_param_vals)]
# print("fixed_param_vals:"); print(fixed_param_vals)
# print("command_arg_vals_filt:"); print(command_arg_vals_filt)

param_prefixes <- c("cob_trend_yr", "cob_trend_coeff", "foi_cob", "foi_uk")
for (p in param_prefixes) {

  if (any(grepl(p, names(command_arg_vals_filt))) &&
      !any(grepl(p, l_set$fit_param_names))) {

    fixed_param_vals[[p]] <- as.list(
      command_arg_vals_filt[grep(p, names(command_arg_vals_filt))]
    )

    x_name <- rewrite_region(
      gsub(paste0("^", p, "_"), "", names(fixed_param_vals[[p]]))
    )
    # print(paste0(p,": ",x_name[!is.na(x_name)]))

    names(fixed_param_vals[[p]]) <- x_name[!is.na(x_name)]
  }
}

# print("filter NA:")
# print(fixed_param_vals[!grepl("\\.NA",names(fixed_param_vals))])
fixed_param_vals <- fixed_param_vals[!is.null(fixed_param_vals)]
fixed_param_vals <- fixed_param_vals[!is.na(names(fixed_param_vals)) ]
fixed_param_vals <- fixed_param_vals[!grepl("\\.NA",names(fixed_param_vals))]

l_params$joint$fixed_param_vals <- fixed_param_vals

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
l_set$backgr_emig_truthval <- (command_arg_vals[["backgr_emig_truthval"]]==1)

# backgr emigr rates
if (l_set$backgr_emig_truthval){
  
  l_params$cntr_spec <- fcn_assign_backgr_em_rates(
  list_pars = l_params,
  start_yr=setNames(as.list(command_arg_vals[grep("backgr_emig_start",
                    names(command_arg_vals),value=T)]),
                    nm=array(l_params$joint$cntr_names)),
  stop_yr=setNames(as.list(command_arg_vals[grep("backgr_emig_stop",
                    names(command_arg_vals),value=T)]),
                    nm=array(l_params$joint$cntr_names)),
    max_n_tse=command_arg_vals[["backgr_emig_max_n_tse"]],
    start_age_gr=command_arg_vals[["backgr_emig_start_age_gr"]],
  em_rate_vals=setNames(c(command_arg_vals[grep("backgr_emig_rate",
                    names(command_arg_vals),value=T)]),
                    nm=array(l_params$joint$cntr_names))   )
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

# LLH for total popul age struct
if ( any(grepl("LLH_age_struct",names(command_arg_vals))) ) {
l_params$joint$LLH_age_struct <- list(
                  "calc"=command_arg_vals[["LLH_age_struct_calc"]],
                  "LLH"=command_arg_vals[["LLH_age_struct_incl_LLH"]])
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data and emigr matrices (dimensions) shld be in line w/ model settings

l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### PRINT
cat("fixed_param_vals:\n")
cat(paste(names(l_params$joint$fixed_param_vals),"=",
          l_params$joint$fixed_param_vals,collapse=", "),"\n")

cat("init_guess:\n")
cat(paste(names(l_set$init_guess),"=",l_set$init_guess,collapse=", "), "\n")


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
  # print("init_guess: "); print(l_set$init_guess)
  
  # lower lim par vals
  # if (any(grepl("trend_yr|trend_coef",names(command_arg_vals)))) {
  # l_set$lower_lim_vals <- c("uk_trend_coeff"=-2) } else { # "cob_trend_coeff"=-2,
  # l_set$lower_lim_vals <- NA
  # }
  
  l_set$lower_lim_vals <- c("cob_trend_coeff"=-100)
  
  # upper lim par vals
  l_set$upper_lim_vals <- c(
      "p_F"=command_arg_vals[["p_F_uplim"]],
      "sigma_F"=command_arg_vals[["sigma_F_uplim"]],
      "slow_progr_expdep"=min(with(l_params$joint,
        log(3/fixed_param_vals$slowprogr_baseval)/n_age),1/2),
      "foi_cob"=command_arg_vals[["foi_cob_uplim"]], # 70/1e4
		  "foi_uk"=command_arg_vals[["foi_uk_uplim"]], # 30/1e4, 
		  "cob_trend_coeff"=command_arg_vals[["cob_trend_coeff_uplim"]],
      "uk_trend_coeff"=command_arg_vals[["uk_trend_coeff_uplim"]] )
  
  if ( !any(grepl("cob_trend",l_set$fit_param_names)) ) {
      l_set$upper_lim_vals <- l_set$upper_lim_vals[
                    !grepl("cob_trend",names(l_set$upper_lim_vals))]
      l_set$lower_lim_vals <- l_set$lower_lim_vals[
                    !grepl("cob_trend",names(l_set$lower_lim_vals))]
  }
  
  if ( !any(grepl("uk_trend",l_set$fit_param_names)) ) {
      l_set$upper_lim_vals <- l_set$upper_lim_vals[
                  !grepl("uk_trend",names(l_set$upper_lim_vals))]
      l_set$lower_lim_vals <- l_set$lower_lim_vals[
        !grepl("uk_trend",names(l_set$lower_lim_vals))]
    }
  
  # remove NAs
  l_params$joint$fixed_param_vals <- l_params$joint$fixed_param_vals[
    !is.na(l_params$joint$fixed_param_vals)]
  
  print("lower_lim_vals:"); print(l_set$lower_lim_vals)
  print("upper_lim_vals:"); print(l_set$upper_lim_vals)
  
  # print("l_set$init_guess:"); print(l_set$init_guess)
  
# set up all MCMC params
l_mcmc <- fcn_set_l_mcmc_all_param(
    niter=command_arg_vals[["niter"]],
    type=c("manual","last_mcmc")[command_arg_vals[["mcmc_type"]] ],
    df_mcmc = NA,
    joint_params = l_params$joint,
    folder_path = "output/inflow_progr_immigr/mcmc/",
    prior_means=l_set$init_guess,
    lower_lim_pars=l_set$lower_lim_vals,
    upper_lim_pars=l_set$upper_lim_vals,
    l_step_size=list(sd_scale=1,
                     rel_step_size_scalar=command_arg_vals[["rel_step_size"]],
                     sd_as_prop_of_mean=command_arg_vals[["sd_as_prop_of_mean"]],
                     init_cond_sd_scale=command_arg_vals[["init_cond_sd_scale"]],
                     unif_distr_pars=command_arg_vals[["unif_distr_pars"]]    ),
    # COVAR matrix settings
    l_covar=list( covar_use_flag=command_arg_vals[["covar_use_flag"]]==1,
                  block_covar=F, # if T then NO covariance btwn FOIs
                  covar_start=command_arg_vals[["covar_start"]], # 100,200
  	              covar_def_weight=command_arg_vals[["covar_def_weight"]], # 0.05
                  min_eig_val=1e-8,
                  use_trunc_distrib=c(T,F)[command_arg_vals[["use_trunc_distrib"]] ]),
    l_adapt=list(
						"adapt_T_F"=T,
    	      "epsilon"=command_arg_vals[["adapt_epsilon"]],
    	      "exp_acc_rate"=command_arg_vals[["exp_acc_rate"]],
		        "start"=command_arg_vals[["adapt_start"]],
    		    "max_scaling"=command_arg_vals[["adapt_max_scaling"]])
  )


# preload covariance matrix
if ( any(grepl("cov_matr_preload",names(command_arg_vals))) ) {
  if (command_arg_vals[["cov_matr_preload"]]==1) {
    print("load prev cov matr estimate")
    load("inflow_progr_immigr/cov_matr_log_preload.Rdata")
    l_mcmc$l_covar$covar_matr_def <- cov_matr_log
    print(signif(l_mcmc$l_covar$covar_matr_def,3))
  }
}

# message("l_mcmc created")
print("l_mcmc$l_covar$block_covar:")
print(l_mcmc$l_covar$block_covar)
##
print("l_mcmc$l_covar$covar_use_flag:")
print(l_mcmc$l_covar$covar_use_flag)
##
print("param_upper_lims:")
print(l_mcmc$priors$param_upper_lims)
##
print("param_lower_lims:")
print(l_mcmc$priors$param_lower_lims)
##
print("l_mcmc$priors$means:")
print(unlist(l_mcmc$priors$means))
##
print("l_mcmc$priors$SD:")
print(unlist(l_mcmc$priors$SD))

start_time <- Sys.time()
cat("\n\nSTART CALCULATION:", format(start_time, "%Y/%m/%d %H:%M"), "\n\n")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# RUN

l_mcmc$df_mcmc_params <- fcn_run_mcmc(
  list_mcmc_params = l_mcmc,
  joint_params = l_params$joint,
  # !!!! FULL DATASET OR TRUNCATED?
  list_data=l_params$data,
  list_cntr_spec=l_params$cntr_spec,
  print_freq_every_nth = c(command_arg_vals[["print_freq_every_nth_acc"]],
    command_arg_vals[["print_freq_every_nth_all"]]),
  print_flags_acc_rej=c(ifelse(command_arg_vals[["print_flags_acc"]]==1,T,F),
    ifelse(command_arg_vals[["print_flags_rej"]]==1,T,F)),
  rtmv_alg_type = "rejection" )

end_time <- Sys.time()
elapsed_sec <- as.numeric(difftime(end_time, start_time, units = "secs"))
cat(paste0("\n\nMCMC run finished, n iterations=",
    l_mcmc$niter, " | duration:",
    round(elapsed_sec,1),"sec","\n") )
cat("END OF CALCULATION:", format(end_time, "%Y/%m/%d %H:%M"), "\n\n")

########################## ########################## ##########################
########################## ########################## ##########################
# SAVE results

if (T) {
  
  # l_mcmc$folder_path,
  #          fcn_appendto_l_mcmc_loop(
  #            list_mcmc_loop=l_mcmc, 
  #            list_pars=l_params)$param_subfolder
  
  # print("command_arg_vals:")
  # print(command_arg_vals)
  
  l_set$mcmc_filename <- gsub(",","_",
    paste0(
      "output/inflow_progr_immigr/mcmc/",
      command_arg_vals[["out_file_name"]],
      "_end",format(Sys.time(), "%H%M%S"),
      "_nit_", nrow(l_mcmc$df_mcmc),
      ".Rdata")
    )

  print("filename:"); print(l_set$mcmc_filename)

  # print settings into log file
  print( Filter(function(x) { (is.numeric(x) | is.character(x) | is.logical(x)) && 
      (is.null(dim(x)) || length(dim(x)) == 1) }, l_params$joint) )
  message(l_set$mcmc_filename)
  
  # save all objects
  # Extract the directory from the filename
  dir_path <- dirname(l_set$mcmc_filename)
  
  # Create the directory if it doesn't exist
  if (!dir.exists(dir_path)) {
    dir.create(dir_path, recursive = TRUE)
  }
  
  # Now save your objects
  save(list = c("l_params", "l_mcmc"), file = l_set$mcmc_filename)
}

} # IF gate

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Check if the file exists and modify the filename if necessary
# if (file.exists(l_set$mcmc_filename)) {
#   base <- tools::file_path_sans_ext(l_set$mcmc_filename) # Remove extension
#   ext <- tools::file_ext(l_set$mcmc_filename)           # Get extension
#   timestamp <- format(Sys.time(), "%Y%m%d_%H%M%S")
#   l_set$mcmc_filename <- paste0(base, "_", timestamp, ".", ext)
#   rm(timestamp,base,ext)
# }
