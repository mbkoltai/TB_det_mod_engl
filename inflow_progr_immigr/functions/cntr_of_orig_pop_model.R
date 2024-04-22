# country of origin POPUL model only

# create matrix
CoB_pop_dyn <- matrix(0,nrow=length(cntr_orig_params$sim_start_yr:2020),
                      ncol=joint_CoB_UK_params$n_age) 
# initial conditions
CoB_pop_dyn[1,] <- CoB_tot_pop_hist$pop_n[
  CoB_tot_pop_hist$year %in% cntr_orig_params$sim_start_yr]*(
  cntr_orig_params$m_CoB_agestruct[1,]/sum(cntr_orig_params$m_CoB_agestruct[1,]))
# calculate dynamics
for (t_k in 2:nrow(CoB_pop_dyn)) {
  CoB_pop_dyn[t_k,] <- CoB_pop_dyn[t_k-1,] + deriv_pop_struct(time=t_k,
      state_vars=CoB_pop_dyn[t_k-1,], pop_params=cntr_orig_params)
}

