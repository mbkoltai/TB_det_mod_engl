# command line:
# Rscript --vanilla calc_only_mcmc.R 1 1 2004 0 10 1 0.02 1
# print arguments
print("# cmd line arguments:"); print(length(commandArgs(trailingOnly=TRUE)))
# what are the cmd line args?
command_arg_vals <- as.numeric(commandArgs(trailingOnly=TRUE))

# assign parameters
# #1 select ethnic group
sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[command_arg_vals[1]]
# #2 scale inflow to account for ppl coming from elsewhere
flag_imm_scaling=command_arg_vals[2]; 
# #3 when to start scaling?
scale_start_yr=command_arg_vals[3]
# #4 adjust init values?
flag_initcond_adj=command_arg_vals[4]
# #5 MCMC chain length
niter=command_arg_vals[5]
# #6 save the table?
df_mcmc_save=command_arg_vals[6]
# 7) Stand dev for prop distrib (eg. 1/50)
prop_dist_sd_val=command_arg_vals[7]
# #7 SD for Foi scaling 2015:2020
SD_foi_exp_last_yrs=command_arg_vals[8]

paste0(paste0( c("k select eth group: ", #1
                 "scale inflow to account for ppl from other cntrs: ", #2
                 "start scaling in: ", #3
                 "adjust initial cond: ", #4
                 "chain length: ", #5
                 "save MCMC: ", #6
                 "SD as prop. of mean for proposal distrib: ", #7
                  "FoI scaling after 2015: "), # 8
  c(sel_eth_group,command_arg_vals[2:length(command_arg_vals)])),collapse=", ")

### ### ### ### ### ### ### ### 
# MCMC

# fitting parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/mcmc/")

print(paste("sel eth group:",sel_eth_group))
print(paste0("file will be saved to: ",folder_path,sel_eth_group,"/"))

# load functions
print("create main functions")
source("fcns/main_fcns.R")
print("create model-specific functions")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
print("load ETS data")
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R") 
# ets_input
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality calculation
source("inflow_progr_immigr/functions/mortality_calc.R")
death_rate_per_yr <- fcn_load_mort_rates(sel_eth = sel_eth_group,
               file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
               folder_path_surv_rates="data/mortality/")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
message("load immigration data")
source("inflow_progr_immigr/functions/load_immigr_data.R")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6)
# fast latent -> disease progression rate coeff (per year)
# sigma_F_val <- 1/5
# years after immigration during which there is fast emigration
val_fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
print("create parameter list for country of origin")
source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=2020-1950,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_expdep=3/10, # slow_progr_age=60/2.5,
                         m_CoB_agestruct=matr_CoB_agestruct,
                         m_CoB_deaths_by_age=matr_CoB_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
print("create joint parameter list")
source("inflow_progr_immigr/functions/construc_param_list.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")
# flag_imm_scaling=T; scale_start_yr=2004
source("inflow_progr_immigr/functions/params_forcing_functions.R")

# COUNTRY of ORIGIN POPUL model
source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SOLVE EQUATIONS for population dynamics IN THE UK

# create matrix
m_pop_dyn_dom <- matrix(0,ncol=joint_CoB_UK_params$n_dim,
                        nrow=joint_CoB_UK_params$max_t+1)
# RUN (~0.2s)
tic()
for (n_t in 2:nrow(m_pop_dyn_dom)) {
  m_pop_dyn_dom[n_t,] <- m_pop_dyn_dom[n_t-1,] +
    deriv_pop_linear_age_timefromimmigr(time=n_t,
                                        state_vars=m_pop_dyn_dom[n_t-1,],
                                        parms=joint_CoB_UK_params) }
toc()

if (flag_initcond_adj) {
source("inflow_progr_immigr/functions/corr_init_val.R") 
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step=1; n_init_inf=1e3

message("RUN single SIMULATION")
# RUN single SIMULATION
list_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
  t_step=joint_CoB_UK_params$time_step,
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=cntr_orig_params$d_age,
  n_age=cntr_orig_params$n_age,
  p_F=cntr_orig_params$p_F,
  sigma_S=cntr_orig_params$sigma_S,
  sigma_F=cntr_orig_params$sigma_F,
  k_recov=cntr_orig_params$k_recov,
  k_TB_death=cntr_orig_params$k_TB_death,
  sim_start_yr=cntr_orig_params$sim_start_yr,
  sim_end_yr=cntr_orig_params$sim_end_yr,
  m_CoB_deaths_by_age=cntr_orig_params$m_CoB_deaths_by_age,
  data_start_year=joint_CoB_UK_params$data_start_year,
  n_switch_yr=cntr_orig_params$n_switch_yr,
  foi_init=cntr_orig_params$foi_init,
  vect_foi=cntr_orig_params$vect_foi,
  death_rate_1950=cntr_orig_params$death_rate_1950,
  birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
  ann_births=cntr_orig_params$ann_births,
  K_progr_slow=joint_CoB_UK_params$K_progr_slow,
  K_progr_fast=joint_CoB_UK_params$K_progr_fast,
  K_age=joint_CoB_UK_params$K_age,
  K_emigr=joint_CoB_UK_params$K_emigr,
  K_death=joint_CoB_UK_params$K_death,
  m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
  CoB_init_cond=CoB_pop_dyn[nrow(CoB_pop_dyn)-
                              with(cntr_orig_params,sim_end_yr-sim_start_yr),], 
  contact_matr = cont_matr, n_init_infect=n_init_inf) )
m_joint_sol <- list_joint_sol[["df_dom"]]
# toc()

message("create dataframe of incident cases")
# create dataframe of incident cases
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=m_joint_sol,
                                              joint_params=joint_CoB_UK_params,
                                              CoB_params=cntr_orig_params,
                                              age_res=age_resol, age_upp_lim=max_agelim)
# model_output=m_joint_sol,
# joint_params=joint_CoB_UK_params,
# CoB_params=cntr_orig_params,
# age_res=age_resol, age_upp_lim=max_agelim

# shape ETS data
message("shape ETS data")
l_ets_plot = fcn_df_ETS_plot(ETS_tsince_aggr = ETS_time_since_entry_aggr,
                             sel_eth = sel_eth_group,
                             age_levels = levels(incid_age_tfrom_imm$age),
                             cob_params = cntr_orig_params,
                             joint_params = joint_CoB_UK_params )

# FITTING PARAMETERS
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
                "foi_init","foi_exp_last_yrs")
cntr_orig_params$foi_exp_last_yrs=1

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN MCMC
# dataframe for results
message("create dataframe for MCMC results")
df_mcmc_params=data.frame(matrix(NA,nrow=niter,
                                 ncol=length(c(fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(df_mcmc_params) <- c(fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,] <- c(p_F=0.3, # cntr_orig_params$p_F
                        sigma_F=0.2, # cntr_orig_params$sigma_F
                        sigma_S_baseval=5/1e4, # cntr_orig_params$sigma_S_baseval
                        slow_progr_expdep=0.08, # cntr_orig_params$slow_progr_expdep
                        foi_init=1/10, # cntr_orig_params$foi_init
                        foi_exp_last_yrs=1,
                        LLH=NA,post_LLH=NA,ACCEPT=NA)
class(df_mcmc_params$ACCEPT)="logical"; df_mcmc_params$ACCEPT[1]=T

# create new parameter vector as don't want to change default ones
all_params_mcmc <- cntr_orig_params
# upper limits of parameters
prior_vals=list()
# mean values for priors
prior_vals$means = unlist(c(df_mcmc_params[1,fit_params])) 
# SDs for priors (sampling on log scale)
prior_vals$SD=c("sigma_F"=1/2,"sigma_S_baseval"=1)
# upper limits for some parameters
param_upper_lims = prior_vals$means[c("p_F","slow_progr_expdep","foi_init")]
param_upper_lims["p_F"]=1; param_upper_lims["foi_init"]=1
param_upper_lims["slow_progr_expdep"]=1 
source("inflow_progr_immigr/functions/calc_prior_prob.R")
# standard deviations of the proposal distribution
# prop_dist_sd_val=50
prop_dist_SD_vector = (cntr_orig_params[fit_params] %>% unlist %>% log %>% abs)/prop_dist_sd_val
# SD of exponent to scale FoI in 2015:1019 
prop_dist_SD_vector["foi_exp_last_yrs"]=SD_foi_exp_last_yrs # log(1.5)/20
# !!!!!!!!!!!!!!!!!!!!!
# RUN MCMC
message("launch MCMC")
tic(); source("inflow_progr_immigr/functions/run_mcmc_loop.R"); toc()

if (df_mcmc_save) {
  csv_filename <- paste0("df_mcmc_params_",
                   paste0("nrow",nrow(df_mcmc_params),"_sd",prop_dist_sd_val,"_priors",
                          paste0(signif(prior_vals$means,digits=2),collapse="_")),".csv")
  if (file.exists(paste0(folder_path,sel_eth_group,"/",csv_filename))) {
    csv_filename <- gsub(".csv","_copy1.csv",csv_filename)   }
  write_csv(df_mcmc_params,
            paste0(folder_path,sel_eth_group,"/",csv_filename) )
}
