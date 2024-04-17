# check country of origin prevalence
# t_sel <- nrow(joint_dde_sol)
if (grepl("last|stat|end",sel_plot_var)) {
l_preval_t_end <- lapply(1:3, function(x) 
  100*joint_dde_sol[nrow(joint_dde_sol),(1:joint_CoB_UK_params$n_age) +
          x*joint_CoB_UK_params$n_age]/CoB_pop_dyn[
            nrow(joint_dde_sol)*joint_CoB_UK_params$time_step,] )
y_max <- lapply(l_preval_t_end, max)
par(mfrow=c(1,2))
plot( (1:joint_CoB_UK_params$n_age)*cntr_orig_params$d_age, l_preval_t_end[[1]],
     xlab="Age",ylab="% L_s",type="b",
     ylim=c(0,lapply(l_preval_t_end,max)[[1]]*1.05))
plot( (1:joint_CoB_UK_params$n_age)*cntr_orig_params$d_age,l_preval_t_end[[2]],
     col="blue",type="b",ylab="% L_f (blue), I",
     ylim=c(0,lapply(l_preval_t_end, max)[[2]]*1.05),xlab="age"); abline(v=val_abline)

# dev.off()
} else {
# prevalence dynamics 
l_dyn_preval = lapply(1:3, function(x) 
(joint_dde_sol[seq.default(1,nrow(joint_dde_sol),by=2),(1:joint_CoB_UK_params$n_age) + 
                    x*joint_CoB_UK_params$n_age]/CoB_pop_dyn) %>%
  as.data.frame() %>% mutate(year=cntr_orig_params$sim_start_yr:cntr_orig_params$sim_end_yr) %>%
  pivot_longer(!year) %>% 
  mutate(varname=c("Ls","Lf","I")[x],
         age=as.numeric(gsub("V","",name))*cntr_orig_params$d_age,
         age_dec=ceiling(age/10),
         dec_ind=1+((age-cntr_orig_params$d_age) %% 10)/cntr_orig_params$d_age ) %>%
rowwise() %>% mutate(age_dec_char=paste0((age_dec-1)*10,"-",age_dec*10)) )
names(l_dyn_preval)=c("Ls","Lf","I")
# plot
l_dyn_preval[[k_var]] %>%
ggplot(aes(x=year,y=value*100,color=factor(dec_ind),group=dec_ind)) + 
  facet_wrap(~age_dec_char) + geom_line() + 
  xlab("") + ylab("% popul") + labs(color="index of 2.5 yr \nagegroup within decade") +
  ggtitle(paste0(k_var," prevalence in ",sel_eth_group, " popul")) +
  theme_bw() + standard_theme

# p_dyn <- 
}