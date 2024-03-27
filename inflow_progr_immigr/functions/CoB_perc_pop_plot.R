pp <- left_join(
  joint_dde_sol[,1:(4*joint_CoB_UK_params$n_age)] %>% 
    as.data.frame() %>% filter(row_number() %% (1/joint_CoB_UK_params$time_step)==1) %>%
    mutate(time=cntr_orig_params$sim_start_yr+row_number()) %>%
    pivot_longer(!time,names_to="agegroup") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),
           var_name=c("S","L_s","L_f","I")[ceiling(agegroup/joint_CoB_UK_params$n_age)],
           agegroup=agegroup-(
             ceiling(agegroup/joint_CoB_UK_params$n_age)-1)*joint_CoB_UK_params$n_age),
  CoB_pop_dyn %>% 
    as.data.frame() %>% mutate(time=cntr_orig_params$sim_start_yr+row_number()) %>%
    pivot_longer(!time,names_to="agegroup",values_to="pop") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup))) ) %>%
  mutate(perc_pop=value/pop,
         perc_pop=ifelse(perc_pop>1,NA,perc_pop)) %>%
ggplot(aes(x=time,y=100*perc_pop,group=agegroup,color=as.numeric(agegroup))) + 
  geom_line() + facet_wrap(~var_name,scales="free_y") + 
  xlab("") + ylab("% pop") + theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
pp_cob_inf <- CoB_inf_dyn %>%
  as.data.frame() %>% mutate(time=1881+(row_number()-1)*cntr_orig_params$time_step_CoB) %>%
  pivot_longer(!time,names_to="agegroup",values_to="value") %>%
  mutate(agegroup=as.numeric(gsub("V","",agegroup)),
         var_name=c("S","L_s","L_f","I")[
           ceiling(agegroup/joint_CoB_UK_params$n_age)]) %>%
ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) +
  geom_line() + facet_wrap(~var_name,scales="free_y") +
  xlab("") + ylab("million") +
  theme_bw() + standard_theme
