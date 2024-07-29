# with demogr simul
signif(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*1]/
l_cntr_spec_params$India$CoB_pop_dyn[-(1:with(joint_CoB_UK_params,data_start_year-sim_start_yr)),],3)


# add var types by age group
seir_pop_dyn <- apply(array(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol, 
            dim=c(nrow(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol),36,5)), MARGIN=c(1,2), sum)

for (i in 1:ncol(l_cntr_spec_params$India$CoB_pop_dyn)) {
  if (i==1) { 
    plot(1975:2020, seir_pop_dyn[,i],type="l", ylim=range(seir_pop_dyn)) } else {
    lines(1975:2020, seir_pop_dyn[,i],type="b")
    lines(1975:2020, l_cntr_spec_params$India$CoB_pop_dyn[-(1:94),i],type="l",col="blue")
  }
}


# pop sizes
# Ls
plot(1975:2020,rowSums(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*1])/1e6,ylim = c(300,1400))
# tot pop from SEIR model
plot(1975:2020,rowSums(seir_pop_dyn)/1e6,ylim = c(300,1400),col="blue")
# tot pop size
lines(1975:2020,rowSums(
  l_cntr_spec_params$India$CoB_pop_dyn[-(1:with(joint_CoB_UK_params,data_start_year-sim_start_yr)),]/1e6))