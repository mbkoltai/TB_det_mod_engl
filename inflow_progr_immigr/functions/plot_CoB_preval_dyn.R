# prevalence (in CoB) in 1975 or its dynamics
if (F) {
  k_plot_type=2; k_var=2
  fcn_CoB_prevalence_plot(joint_sol=list_joint_sol$ode_sol[,-1],
                          plot_type=c("stat","dyn")[k_plot_type],
                          joint_params=joint_CoB_UK_params, 
                          cob_matr_pop_dyn = CoB_pop_dyn,
                          val_abline=20, var_name=c("Ls","Lf","I")[k_var],
                          sel_eth=sel_eth_group,plot_theme=standard_theme)
  # save
  paste0(folder_path,sel_eth_group,"/prevalence_",c("stat","dyn")[k_plot_type],"_",
         c("Ls","Lf","I")[k_var],".png") %>% 
    ggsave(width=44,height=22,units="cm")
}