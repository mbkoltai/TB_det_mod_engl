### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Country specific parameters that do not change with fitting parameters 
# need to be pre-generated and stored:
# contact_matr=joint_CoB_UK_params$cont_matr,
# death_rate_1950=joint_CoB_UK_params$death_rate_1950,
# K_death=joint_CoB_UK_params$K_death,
# m_CoB_deaths_by_age=joint_CoB_UK_params$m_CoB_deaths_by_age,
# birth_rate_pre1950=joint_CoB_UK_params$birth_rate_pre1950,
# ann_births=joint_CoB_UK_params$ann_births,
# m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
# CoB_init_cond=with(joint_CoB_UK_params,CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-sim_start_yr),]),
# K_emigr=joint_CoB_UK_params$K_emigr

# load main function
source("fcns/main_fcns.R")

# CMD LINE ARGS
# 1) p_F=command_arg_vals[1], # 0.13
# 2) sigma_F=command_arg_vals[2], # 0.26
# 3) sigma_S_baseval=command_arg_vals[3], # 5/1e4
# 4) slow_progr_expdep=command_arg_vals[4], # 0.05
# foi_init=list(
# 5) "India"=command_arg_vals[5], # 0.3
# 6) "Pakistan"=command_arg_vals[6], # 0.33
# 7) "Bangladesh"=command_arg_vals[7]
# 8) "Sub_Saharan_Africa"=command_arg_vals[8]
# 9) l_foi_estimates$sel_opt = c("estims","exp_fits","const")[command_arg_vals[9]]
# 10) l_mcmc_loop$niter=command_arg_vals[10]
# 11) l_mcmc_loop$priors$SD=l_mcmc_loop$priors$means/command_arg_vals[11]
# 12) l_mcmc_loop$adj_foi_last_yrs=c(T,F)[command_arg_vals[12]]
# 13) l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=command_arg_vals[13] # 0.5/100
#
# COMMAND:
# Rscript --vanilla joint_fit_mcmc_terminal.R 
# p_F=0.23 sigma_F=0.17 sigma_S_baseval=0.00027 slow_progr_expdep=0.1 
# foi_init_India=0.39 foi_init_Pak=0.41 foi_init_Bangl=0.27 foi_init_SSAfr=0.38
# foi_sel_opt=3 niter=50000 priors_SD_prop_mean=0.01 adj_foi_last_yrs=2 # foi_exp_SD=0.005
#
# print arguments
print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# what are the cmd line args?
command_arg_vals <- as.numeric(parse_args(commandArgs(trailingOnly = TRUE)))
print("# cmd line arguments:"); print(paste0(command_arg_vals,collapse = " | "))

# load country-specific params into the list `l_cntr_spec_params`
source("inflow_progr_immigr/functions/create_multicntr_param_list.R")
#
# load ETS data
l_ets_plot_multi_cntr <- list()
for (x in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {
  l_ets_plot_multi_cntr[[x]] = fcn_df_ETS_plot(
    ETS_tsince_aggr = joint_CoB_UK_params$ETS_time_since_entry_aggr,
    sel_eth = x, joint_params = joint_CoB_UK_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign the fitting params
l_fit_params = list(p_F=command_arg_vals[1], # 0.23
                    sigma_F=command_arg_vals[2], # 0.26
                    sigma_S_baseval=command_arg_vals[3], # 5/1e4
                    slow_progr_expdep=command_arg_vals[4], # 0.05
                    foi_init=list("India"=command_arg_vals[5], # 0.3
                                  "Pakistan"=command_arg_vals[6], # 0.33
                                  "Bangladesh"=command_arg_vals[7], # 0.08
                                  "Sub_Saharan_Africa"=command_arg_vals[8]) # 0.25
                    )
# select if FoI in CoB is time-dep, exponential or constant
l_foi_estimates$sel_opt = c("estims","exp_fits","const")[command_arg_vals[9]]

paste0(paste0(names(l_fit_params),"=",unlist(l_fit_params)),collapse = ", ")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# l_mcmc_loop <- list()
l_mcmc_loop$niter=command_arg_vals[10]
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=l_mcmc_loop$niter,
                                 ncol=length(c(names(unlist(l_fit_params)),
                                               paste0("LLH.",names(l_ets_plot_multi_cntr)),
                                               "prior_LLH","LLH_sum", "post_LLH","ACCEPT")) ) )
colnames(df_mcmc_params) <- c(names(unlist(l_fit_params)),
                              paste0("LLH.",names(l_ets_plot_multi_cntr)),
                              "prior_LLH","LLH_sum", "post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,names(unlist(l_fit_params))] <- c(unlist(l_fit_params))
df_mcmc_params$ACCEPT[1]=T
class(df_mcmc_params$ACCEPT)="logical"

# upper limits of parameters
# mean values for priors
l_mcmc_loop$priors$means = unlist(c((df_mcmc_params %>% select(contains(names(l_fit_params))))[1,]))
# upper limits for some parameters
l_mcmc_loop$priors$param_upper_lims = c("p_F"=command_arg_vals[14],
                                        "slow_progr_expdep"=command_arg_vals[15],
                                        "foi_init"=command_arg_vals[16]) # ,"foi_exp_last_yrs"=1.1
#
# standard deviations of the proposal distribution (using a lognorm!)
l_mcmc_loop$priors$SD=l_mcmc_loop$priors$means*command_arg_vals[11]
names(l_mcmc_loop$priors$SD)=names(l_mcmc_loop$priors$means)
# allow FOI to change in last 6 yrs when we have no data?

l_mcmc_loop$adj_foi_last_yrs=c(T,F)[command_arg_vals[12]]
if (l_mcmc_loop$adj_foi_last_yrs){
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=command_arg_vals[13] # 0.5/100
} else {
  l_mcmc_loop$priors$SD[grepl("foi_exp",names(l_mcmc_loop$priors$SD))]=0
}

### ### ### ### ### ### ### ### ### ### ### ###

# col names
l_mcmc_loop$fit_col_names <- colnames(df_mcmc_params %>% select(contains(names(l_fit_params))))
message(paste0(l_mcmc_loop$fit_col_names,collapse=", "))
# RUN THE LOOP
source("inflow_progr_immigr/functions/run_joint_fit_mcmc_loop.R")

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
