tic()
for (t_k in ((1/time_step)+1):t_max ) {
  t_val <- floor(t_k/(1/time_step))
  joint_dde_sol[t_k,] <- joint_dde_sol[t_k-1,] + 
    time_step*deriv_fast_slow_joint_CoB_domestic(
      time=t_val,state_vars=joint_dde_sol[t_k-1,],
      pop_params=c(
        cntr_orig_params,
        list(t_step=time_step,
             n_dim=joint_CoB_UK_params$n_dim,
             data_start_year=joint_CoB_UK_params$data_start_year,
             m_pop_dyn=CoB_pop_dyn,
             K_progr_slow=joint_CoB_UK_params$K_progr_slow,
             K_progr_fast=joint_CoB_UK_params$K_progr_fast,
             K_age=joint_CoB_UK_params$K_age,
             K_emigr=joint_CoB_UK_params$K_emigr,
             K_death=joint_CoB_UK_params$K_death,
             m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes)),
      C_M=cont_matr)
}
toc()