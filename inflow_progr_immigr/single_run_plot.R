# single run, plot fit
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=2020-1950,
                         p_F=0.55, sigma_F=1/5, sigma_S_baseval=5e-4,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=NA, slow_progr_expdep=0.08,
                         m_CoB_agestruct=matr_CoB_agestruct,
                         m_CoB_deaths_by_age=matr_CoB_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],
                         foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
source("inflow_progr_immigr/functions/construc_param_list.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")
# INCLUDE forcing functions in `params` list
# scale up to account for immigr from other countries?
flag_imm_scaling=T; scale_start_yr=2010
source("inflow_progr_immigr/functions/params_forcing_functions.R")
### PLOT total immigr trend
if (F) {
  flag_imm_plot="sim"
  source("inflow_progr_immigr/functions/plot_immigr_sources.R",print.eval=T)
}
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

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=m_pop_dyn_dom,
                                              pop_dom_pars=joint_CoB_UK_params,
                                              age_max=max_agelim)
# source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)

# PLOT (aggregate ONLY by age, not time since immigr)
# age distrib in 2011 and 2021
if (F){
  source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)
}
# plot of popul dynamics in UK (from 1975)
if (F){
  source("inflow_progr_immigr/functions/plot_dom_pop_dyn.R",print.eval=T)
} 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step=1; n_init_inf=1e3

# RUN single SIMULATION
diag(joint_CoB_UK_params$K_progr_slow) = (-rep(cntr_orig_params$sigma_S,
                                               joint_CoB_UK_params$max_t/cntr_orig_params$d_age))
diag(joint_CoB_UK_params$K_progr_fast) = (-rep(cntr_orig_params$sigma_F,joint_CoB_UK_params$n_dim))
tic()
list_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
  t_step=1, # joint_CoB_UK_params$time_step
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
  contact_matr = cont_matr, n_init_infect=1e3) )
m_joint_sol <- list_joint_sol[["df_dom"]]
toc()

# create dataframe of incident cases
# source("inflow_progr_immigr/functions/create_incid_df.R")
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=m_joint_sol,
                                              joint_params=joint_CoB_UK_params,
                                              CoB_params=cntr_orig_params,
                                              age_res=age_resol, age_upp_lim=max_agelim)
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


########################## ########################## ##########################
# PLOT

fcn_plot_incid_model_ETS_tsince_age(df_incid=incid_age_tfrom_imm,
                                    df_ets=l_ets_plot$df_ets_plot,
                                    log_flag_val=F, var_plot=c("t_since","age")[1],
                                    cob_params=cntr_orig_params,
                                    fit_param_names=fit_params,scale_year = scale_start_yr,
                                    stand_theme=standard_theme)

if (F) {
  paste0(folder_path,sel_eth_group,"/single_run_",
         paste0(paste0(fit_params,signif(unlist(cntr_orig_params[fit_params]),digits=2)),
                collapse=","),"_scalefrom",scale_start_yr,".png") %>%
  ggsave(width=33,height=16,units="cm")
  
}
########################## ########################## ##########################
########################## ########################## ##########################

if (F) {
xx_joint=joint_CoB_UK_params
xx_joint$time_step=1/4
# set matrix size and initial cond for joint model
t_max_xx <- with(cntr_orig_params,
                 length(sim_start_yr:sim_end_yr) )*(1/xx_joint$time_step)
joint_dde_sol <- matrix(0,ncol=xx_joint$n_age*4 + 
                          xx_joint$n_dim*2,nrow=t_max_xx)
# init cond (assuming no latents in the UK at t=0 (in 1975) )
for (k in 1:(1/joint_CoB_UK_params$time_step) ) {
  # susceptibles
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  # infections
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age)+3*joint_CoB_UK_params$n_age] <- n_init_inf 
}

joint_dde_sol <- run_joint_model(t_min=1+(1/xx_joint$time_step),
                                 t_max_val=t_max_xx,
                                 joint_params=joint_CoB_UK_params,
                                 orig_cntr_params=all_params_mcmc,
                                 df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
                                 contact_matr=cont_matr)
}