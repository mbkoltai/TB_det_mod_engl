# run
# tic()
for (t_k in ((1/joint_CoB_UK_params$time_step)+1):t_max ) {
  t_val <- floor(t_k/(1/joint_CoB_UK_params$time_step))
  joint_dde_sol[t_k,] <- joint_dde_sol[t_k-1,] + 
    joint_CoB_UK_params$time_step*deriv_fast_slow_joint_CoB_domestic(
      time=t_val,
      state_vars=joint_dde_sol[t_k-1,],
      pop_params=list(t_step=joint_CoB_UK_params$time_step,
             n_dim=joint_CoB_UK_params$n_dim,
             d_age=cntr_orig_params$d_age,
             n_age=cntr_orig_params$n_age,
             p_F=cntr_orig_params$p_F,
             sigma_S=cntr_orig_params$sigma_S,
             sigma_F=cntr_orig_params$sigma_F,
             k_recov=cntr_orig_params$k_recov,
             k_TB_death=cntr_orig_params$k_TB_death,
             sim_start_yr=cntr_orig_params$sim_start_yr,
             m_india_deaths_by_age=cntr_orig_params$m_india_deaths_by_age,
             data_start_year=joint_CoB_UK_params$data_start_year,
             n_switch_yr=cntr_orig_params$n_switch_yr,
             foi_init=cntr_orig_params$foi_init,
             vect_foi=cntr_orig_params$vect_foi,
             ann_births=cntr_orig_params$ann_births,
             death_rate_1950=cntr_orig_params$death_rate_1950,
             birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
             K_progr_slow=joint_CoB_UK_params$K_progr_slow,
             K_progr_fast=joint_CoB_UK_params$K_progr_fast,
             K_age=joint_CoB_UK_params$K_age,
             K_emigr=joint_CoB_UK_params$K_emigr,
             K_death=joint_CoB_UK_params$K_death,
             m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
             m_pop_dyn=CoB_pop_dyn),
      C_M=cont_matr)
}
# toc()

# c(cntr_orig_params,
#   list(t_step=joint_CoB_UK_params$time_step,
#        n_dim=joint_CoB_UK_params$n_dim,
#        data_start_year=joint_CoB_UK_params$data_start_year,
#        m_pop_dyn=CoB_pop_dyn,
#        K_progr_slow=joint_CoB_UK_params$K_progr_slow,
#        K_progr_fast=joint_CoB_UK_params$K_progr_fast,
#        K_age=joint_CoB_UK_params$K_age,
#        K_emigr=joint_CoB_UK_params$K_emigr,
#        K_death=joint_CoB_UK_params$K_death,
#        m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes))
#