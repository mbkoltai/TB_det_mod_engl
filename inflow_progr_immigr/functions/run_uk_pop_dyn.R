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

# adjust init values
flag_initcond_adj=F
if (flag_initcond_adj) {
  source("inflow_progr_immigr/functions/corr_init_val.R")
  # init conditions: round(m_pop_dyn_dom[1,1:joint_CoB_UK_params$n_age],1)
  png(paste0(folder_path,sel_eth_group,"/init_cond_corr.png"), 
      width=33,height=22,units="cm",res=150)
}

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=m_pop_dyn_dom,
                                              pop_dom_pars=joint_CoB_UK_params,age_max=max_agelim)
# source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)

# PLOT (aggregate ONLY by age, not time since immigr)
# age distrib in 2011 and 2021
if (F){
  source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)
  # save
  paste0(folder_path,sel_eth_group,"/pop_distrib_simul_ONS_2011_2021",
         ifelse(flag_initcond_adj,"_initcondCORR","_NOinitcond"),
         ifelse(flag_imm_scaling,paste0("_inflowscale",scale_start_yr),""),".png") %>% 
    ggsave(width=44,height=22,units="cm")
}
# plot of popul dynamics in UK (from 1975)
if (F){
  source("inflow_progr_immigr/functions/plot_dom_pop_dyn.R",print.eval=T)
} 