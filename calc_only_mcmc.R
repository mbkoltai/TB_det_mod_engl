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
# #7 SD for Foi scaling 2015:2020
SD_foi_exp_last_yrs=command_arg_vals[7]

paste0(paste0( c("k select eth group: ", #1
                 "scale inflow to account for ppl from other cntrs: ", #2
                 "start scaling in: ", #3
                 "adjust initial cond: ", #4
                 "chain length: ", #5
                 "save MCMC: ", #6
                  "SD for FoI scaling after 2015: "), # 7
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
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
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
source("inflow_progr_immigr/functions/load_immigr_data.R")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6)
# fast latent -> disease progression rate coeff (per year)
# sigma_F_val <- 1/5
# years after immigration during which there is fast emigration
fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=2020-1950,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=60/2.5,slow_progr_expdep=3/10,
                         m_CoB_agestruct=matr_CoB_agestruct,
                         m_CoB_deaths_by_age=matr_CoB_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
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

# create dataframe of incident cases
# source("inflow_progr_immigr/functions/create_incid_df.R")
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=joint_dde_sol,
                                              joint_params=joint_CoB_UK_params,
                                              CoB_params=cntr_orig_params)
# shape ETS data
l_ets_plot = fcn_df_ETS_plot(ETS_tsince_aggr = ETS_time_since_entry_aggr,
                             sel_eth = sel_eth_group,
                             age_levels = levels(incid_age_tfrom_imm$age),
                             cob_params = cntr_orig_params,
                             joint_params = joint_CoB_UK_params)

# plot single model run vs ETS
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
                "foi_init","foi_exp_last_yrs")
cntr_orig_params$foi_exp_last_yrs=1

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN MCMC
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=niter,
                                 ncol=length(c(fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(df_mcmc_params) <- c(fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,] <- c(p_F=0.3, # cntr_orig_params$p_F
                        sigma_F=1/2, # cntr_orig_params$sigma_F
                        sigma_S_baseval=1/300, # cntr_orig_params$sigma_S_baseval
                        slow_progr_expdep=0.2, # cntr_orig_params$slow_progr_expdep
                        foi_init=1/10, # cntr_orig_params$foi_init
                        foi_exp_last_yrs=cntr_orig_params$foi_exp_last_yrs,
                        LLH=NA,post_LLH=NA,ACCEPT=NA)
class(df_mcmc_params$ACCEPT)="logical"; df_mcmc_params$ACCEPT[1]=T

# create new parameter vector as don't want to change default ones
all_params_mcmc <- cntr_orig_params
# upper limits of parameters
prior_vals=list()
# mean values for priors
prior_vals$means = unlist(c(tail(df_mcmc_params %>% filter(ACCEPT),1)[fit_params])) 
# SDs for priors (sampling on log scale)
prior_vals$SD=c("sigma_F"=1/2,"sigma_S_baseval"=1)
# upper limits for some parameters
param_upper_lims = prior_vals$means[c("p_F","slow_progr_expdep","foi_init")]
param_upper_lims["p_F"]=1; param_upper_lims["foi_init"]=1
param_upper_lims["slow_progr_expdep"]=1 
source("inflow_progr_immigr/functions/calc_prior_prob.R")
# standard deviations of the proposal distribution
prop_dist_sd_val=50
prop_dist_SD_vector = (cntr_orig_params[fit_params] %>% unlist %>% log %>% abs)/prop_dist_sd_val
# SD of exponent to scale FoI in 2015:1019 
prop_dist_SD_vector["foi_exp_last_yrs"]=SD_foi_exp_last_yrs # log(1.5)/20
# !!!!!!!!!!!!!!!!!!!!!
# RUN MCMC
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
