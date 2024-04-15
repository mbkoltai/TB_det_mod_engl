# set matrix size and initial cond for joint model
t_max <- with(cntr_orig_params,
              length(sim_start_yr:sim_end_yr) )*(1/joint_CoB_UK_params$time_step)
joint_dde_sol <- matrix(0,ncol=joint_CoB_UK_params$n_age*4 + 
                          joint_CoB_UK_params$n_dim*2,nrow=t_max)

# init cond (assuming no latents in the UK at t=0 (in 1975) )
for (k in 1:(1/joint_CoB_UK_params$time_step) ) {
  # susceptibles
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  # infections
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age)+3*joint_CoB_UK_params$n_age] <- n_init_inf 
}
