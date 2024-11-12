
# RUN single SIMULATION
diag(joint_CoB_UK_params$K_progr_slow) = (-rep(joint_CoB_UK_params$sigma_S,
                                               joint_CoB_UK_params$max_t/joint_CoB_UK_params$d_age))
diag(joint_CoB_UK_params$K_progr_fast) = (-rep(joint_CoB_UK_params$sigma_F,joint_CoB_UK_params$n_dim))
tic()
list_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
  t_step=1, # joint_CoB_UK_params$time_step
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=joint_CoB_UK_params$d_age,
  n_age=joint_CoB_UK_params$n_age,
  p_F=joint_CoB_UK_params$p_F,
  sigma_S=joint_CoB_UK_params$sigma_S,
  sigma_F=joint_CoB_UK_params$sigma_F,
  k_recov=joint_CoB_UK_params$k_recov,
  k_TB_death=joint_CoB_UK_params$k_TB_death,
  sim_start_yr=joint_CoB_UK_params$sim_start_yr,
  sim_end_yr=joint_CoB_UK_params$sim_end_yr,
  m_CoB_deaths_by_age=joint_CoB_UK_params$m_CoB_deaths_by_age,
  data_start_year=joint_CoB_UK_params$data_start_year,
  n_switch_yr=joint_CoB_UK_params$n_switch_yr,
  foi_init=joint_CoB_UK_params$foi_init,
  vect_foi=joint_CoB_UK_params$vect_foi,
  death_rate_1950=joint_CoB_UK_params$death_rate_1950,
  birth_rate_pre1950=joint_CoB_UK_params$birth_rate_pre1950,
  ann_births=joint_CoB_UK_params$ann_births,
  K_progr_slow=joint_CoB_UK_params$K_progr_slow,
  K_progr_fast=joint_CoB_UK_params$K_progr_fast,
  K_age=joint_CoB_UK_params$K_age,
  K_emigr=joint_CoB_UK_params$K_emigr,
  K_death=joint_CoB_UK_params$K_death,
  m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
  CoB_init_cond=with(joint_CoB_UK_params, CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-sim_start_yr),]),
  contact_matr = joint_CoB_UK_params$cont_matr, 
  n_init_infect=1e3) )
m_joint_sol <- list_joint_sol[["df_dom"]]
toc()
