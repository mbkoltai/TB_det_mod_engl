# check country of origin prevalence
# t_sel <- nrow(joint_dde_sol)
ll <- lapply(1:3, function(x) 
  100*joint_dde_sol[nrow(joint_dde_sol),(1:joint_CoB_UK_params$n_age) +
          x*joint_CoB_UK_params$n_age]/CoB_pop_dyn[
            nrow(joint_dde_sol)*joint_CoB_UK_params$time_step,])
y_max <- lapply(ll, max)
par(mfrow=c(1,2))
plot((1:joint_CoB_UK_params$n_age)*cntr_orig_params$d_age, ll[[1]],
     xlab="Age",ylab="% L_s",type="b",
     ylim=c(0,lapply(ll,max)[[1]]*1.05))
plot((1:joint_CoB_UK_params$n_age)*cntr_orig_params$d_age,ll[[2]],
     col="blue",type="b",ylab="% L_f (blue), I",
     ylim=c(0,lapply(ll, max)[[2]]*1.05),xlab="age"); abline(v=val_abline)
