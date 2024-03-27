# with contact structure
cntr_orig_params$cntr_orig_params$time_step_CoB <- 1/12
# t_max <- nrow(CoB_pop_dyn)*(1/cntr_orig_params$time_step_CoB)
# order of state variables: S, Ls, Lf, I
# cntr_orig_params$model_type <- c("ode","dde")[2]
# cntr_orig_params$m_CoB_pop_dyn <- CoB_pop_dyn
CoB_inf_dyn <- matrix(0,nrow=nrow(CoB_pop_dyn)*(1/cntr_orig_params$time_step_CoB),
                      ncol=cntr_orig_params$n_age*4)
# initial condition
for (k in 1:(1/cntr_orig_params$time_step_CoB)) {
  CoB_inf_dyn[k,1:cntr_orig_params$n_age] <- round(CoB_pop_dyn[1,])
  CoB_inf_dyn[k,(1:cntr_orig_params$n_age) +
                3*cntr_orig_params$n_age] <- 1e3
}
# SIMUL
tic()
for (t_k in ((1/cntr_orig_params$time_step_CoB)+1):nrow(CoB_inf_dyn) ) {
  t_val <- floor(t_k/(1/cntr_orig_params$time_step_CoB))
  CoB_inf_dyn[t_k,] <- CoB_inf_dyn[t_k-1,] + 
    cntr_orig_params$time_step_CoB*deriv_fast_slow_latent_contacts_extFoI(
    time=t_val,state_vars=CoB_inf_dyn[t_k-1,],
    pop_params=c(cntr_orig_params, list(m_pop_dyn=CoB_pop_dyn,model_type="dde")),
    C_M=cont_matr) }
toc()

# popul norm
cntr_orig_latents_pop_norm <- left_join(
  CoB_inf_dyn %>% as.data.frame() %>% 
    filter(row_number() %% (1/cntr_orig_params$time_step_CoB)==1) %>%
    mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),
           var_name=c("S","L_s","L_f","I")[ceiling(agegroup/joint_CoB_UK_params$n_age)],
           agegroup=agegroup-(ceiling(agegroup/joint_CoB_UK_params$n_age)-1
           )*joint_CoB_UK_params$n_age),
  CoB_pop_dyn %>%
    as.data.frame() %>% mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup",values_to="pop") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),pop=pop) ) %>%
  mutate(perc_pop=value/pop,perc_pop=ifelse(perc_pop>1,NA,perc_pop))

# prevalence dynamics
if (F) {
  # in abs numbers
  cntr_orig_latents_pop_norm %>%
    ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) + 
    geom_line() + facet_wrap(~var_name,scales="free_y") + 
    xlab("") + ylab("million") + theme_bw() + standard_theme
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dynamics_dde.png",
         width=33,height=16,units="cm") 
  
  # as % of popul
  cntr_orig_latents_pop_norm %>%
    ggplot(aes(x=time,y=100*perc_pop,group=agegroup,color=agegroup)) + geom_line() +
    facet_wrap(~var_name,scales="free_y") + ylab("% popul") + xlab("") +
    theme_bw() + standard_theme
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dde_test.png",
         width=33,height=16,units="cm") 
}