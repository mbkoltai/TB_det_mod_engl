# add var types by age group
seir_pop_dyn <- apply(array(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol, 
                            dim=c(nrow(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol),36,5)), MARGIN=c(1,2), sum)
# PLOT
for (i in 1:ncol(l_cntr_spec_params$India$CoB_pop_dyn)) {
  if (i==1) { 
    plot(1975:2020, seir_pop_dyn[,i],type="l", ylim=range(seir_pop_dyn)) } else {
      lines(1975:2020, seir_pop_dyn[,i],type="b")
      lines(1975:2020, l_cntr_spec_params$India$CoB_pop_dyn[-(1:94),i],type="l",col="blue")
    }
}

# with demogr simul
l_mat_preval <- list()
l_mat_preval$CoB$Ls <- l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*1]/ seir_pop_dyn
l_mat_preval$CoB$Lf <- l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*2]/ seir_pop_dyn
# # l_cntr_spec_params$India$CoB_pop_dyn[-(1:with(joint_CoB_UK_params,data_start_year-sim_start_yr)),],

# total inflow * prevalence (Ls)
round(l_mat_preval$CoB$Ls*l_cntr_spec_params$India$m_inflow_total_volumes[1:nrow(l_mat_preval$CoB$Ls),],1)
# plot Ls inflow
plot(rowSums(l_mat_preval$CoB$Ls*l_cntr_spec_params$India$m_inflow_total_volumes[1:nrow(l_mat_preval$CoB$Ls),]),
     ylab = "Ls inflow",type = "b")

# inflow * prevalence (Lf)
round(l_mat_preval$CoB$Lf*l_cntr_spec_params$India$m_inflow_total_volumes[1:nrow(l_mat_preval$CoB$Ls),],1)
# plot Lf trend
plot(rowSums(l_mat_preval$CoB$Lf*l_cntr_spec_params$India$m_inflow_total_volumes[1:nrow(l_mat_preval$CoB$Ls),]),
     ylab = "Lf inflow",type="b")
# same:
# ll <- matrix(unlist(lapply(1:36, function(x)
#   rowSums(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,x+(0:4)*36]))),
#   nrow=nrow(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol)) # 1+

# incidence output
l_incid_age_tfrom_imm$India$result %>%
  group_by(year,L_type) %>% # 
  summarise(value=sum(value)) %>%
ggplot(aes(x=year,y=value,color=L_type)) + # facet_wrap(~L_type) + 
  geom_line() + geom_point() + 
  geom_vline(xintercept = c(2006,2018)) + theme_bw()
  
# NUM prevalent cases in UK

l_mat_preval$UK$Ls <- apply(array(l_incid_age_tfrom_imm$l_sol$df_dom[,1:720], 
            dim=c(nrow(l_incid_age_tfrom_imm$l_sol$df_dom[,1:720]),36,20)), MARGIN=c(1,2), sum)
l_mat_preval$UK$Lf <- apply(array(l_incid_age_tfrom_imm$l_sol$df_dom[,(1:720)+720], 
            dim=c(nrow(l_incid_age_tfrom_imm$l_sol$df_dom[,(1:720)+720]),36,20)), MARGIN=c(1,2), sum)

plot(rowSums(l_mat_preval$UK$Ls),type="b",ylab="Ls (UK) preval",log = "y",ylim = c(1e2,8e5))
lines(rowSums(l_mat_preval$UK$Lf),ylab="Lf (UK) preval",col="red")

# pop sizes
# Ls
plot(1975:2020,rowSums(l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol[,(1:36)+36*1])/1e6,ylim = c(300,1400))
# tot pop from SEIR model
plot(1975:2020,rowSums(seir_pop_dyn)/1e6,ylim = c(300,1400),col="blue")
# tot pop size
lines(1975:2020,rowSums(
  l_cntr_spec_params$India$CoB_pop_dyn[-(1:with(joint_CoB_UK_params,data_start_year-sim_start_yr)),]/1e6))