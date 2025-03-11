### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
l_fit_params <- list(p_F=0.6, sigma_F=1/5,slowprogr_baseval=1/1e3,
                     slow_progr_expdep=0.03,k_recov=1/7,
                     foi_init=list("Bangladesh"=0.18,"India"=0.18,
                                   "Pakistan"=0.18,"Sub_Saharan_Africa"=0.16) ) 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# foldername, CAPTION
l_fit_params <- fcn_add_caption_l_fit_param(
  list_fit_param = l_fit_params,
  joint_pars = joint_CoB_UK_params)

# CALCULATE
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params[joint_CoB_UK_params$fit_param_names],
  model_type=joint_CoB_UK_params$CoB_model_type,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr, # l_ets_truncated, l_data$l_ets_plot_multi_cntr
  flag_reshape=T)
toc()


# plot total numbers in ETS vs model
if (F) {
fcn_plot_all_eth_ets_model_yearly_total(
  list_ets = l_data$l_ets_plot_multi_cntr, # l_ets_truncated
  list_model_incid = l_incid_age_tfrom_imm,
  hjust_val = 0, y_text_adj = 0.55,
  fit_params = l_fit_params,
  joint_params=joint_CoB_UK_params,
  list_cntr_spec_params=l_cntr_spec_params)
  # SAVE
  if (F) {
    paste0( l_fit_params$full_path,
            "all_eth_totals_fit_Ltypes.png",collapse="") %>% 
      ggsave(width=44,height=22,units="cm")
  }
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# by time since entry

if (F) {
fcn_plot_joint_fit(sel_var="n_t_5yr",
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params,  fit_params=l_fit_params,
                   geomtext_yval = 0.7,hjust_val = -0.2,
                   list_ets_data=l_data$l_ets_plot_multi_cntr,
                   list_cntr_spec_params=l_cntr_spec_params,
                   # log_flag=T
                   )
  if (F) {
    with(l_fit_params, paste0(l_fit_params$full_path,"/joint_fit_TSINCE_LOG.png")) %>%
      ggsave(width=44,height=22,units="cm")
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# by AGE

if (F) {
l_incid_age_tfrom_imm$Pakistan$result %>%
  filter(year>=2006 & year<2019) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) 
  }

fcn_plot_joint_fit(sel_var="age",
                   hjust_val=-0.3, geomtext_yval=1,
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params, 
                   fit_params=l_fit_params,
                   list_ets_data=l_data$l_ets_plot_multi_cntr, # l_ets_truncated
                   list_cntr_spec_params=l_cntr_spec_params)
if (F) {
  with(l_fit_params,
       paste0(l_fit_params$full_path,"/joint_fit_AGE.png")) %>%
    ggsave(width=44,height=22,units="cm")
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# check likelihoods

if (F) {
l_data$l_ets_plot_multi_cntr$India$df_ets_plot

View(
  left_join(
l_incid_age_tfrom_imm$India$result %>% 
  group_by(year,n_t_5yr,age) %>% summarise(value=sum(value)) %>%
  filter(year %in% unique(l_data$l_ets_plot_multi_cntr$India$df_ets_plot$year) ),
l_data$l_ets_plot_multi_cntr$India$df_ets_plot %>%
  rename(n_case_ets=value) # group_by(year,n_t_5yr) %>% 
) %>% mutate(LLH=dpois(x=n_case_ets,lambda=value,log=T))
)
}