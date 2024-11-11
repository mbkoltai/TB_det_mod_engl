# country of origin POPUL model only

# create matrix
CoB_pop_dyn <- matrix(0,nrow=length(joint_CoB_UK_params$CoB_pop_start_year:2020),
                      ncol=joint_CoB_UK_params$n_age) 
# initial conditions
CoB_pop_dyn[1,] <- joint_CoB_UK_params$CoB_tot_pop_hist$pop_n[
  joint_CoB_UK_params$CoB_tot_pop_hist$year %in% joint_CoB_UK_params$CoB_pop_start_year]*(
  joint_CoB_UK_params$m_CoB_agestruct[1,]/sum(joint_CoB_UK_params$m_CoB_agestruct[1,]))
# calculate dynamics
for (t_k in 2:nrow(CoB_pop_dyn)) {
  CoB_pop_dyn[t_k,] <- CoB_pop_dyn[t_k-1,] + deriv_pop_struct(time=t_k,
      state_vars=CoB_pop_dyn[t_k-1,], pop_params=joint_CoB_UK_params)
}

joint_CoB_UK_params$CoB_pop_dyn <- CoB_pop_dyn; rm(CoB_pop_dyn)

# plot
if (!exists("flag_CoB_plot")) {flag_CoB_plot <- F}
if (flag_CoB_plot) { 
  log_flag=F; source("inflow_progr_immigr/functions/plot_CoB_pop_dyn.R",print.eval=T)
  # SAVE
  if (F) { paste0(folder_path,sel_eth_group,"/CoB_pop_dyn.png")  %>%
    ggsave(width=44,height=22,units="cm") }
}
