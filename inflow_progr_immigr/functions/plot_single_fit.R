### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
l_fit_params <- list(p_F=0.8, sigma_F=1/2,slowprogr_baseval=1/1e3,
                     slow_progr_expdep=0.1,k_recov=1/3,
                     foi_init=list("Bangladesh"=0.18,"India"=0.12,
                                   "Pakistan"=0.18,"Sub_Saharan_Africa"=0.15) ) 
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
  fit_params = l_fit_params,
  colnames_df_result=colnames(l_incid_age_tfrom_imm$India$result),
  joint_params=joint_CoB_UK_params,
  list_cntr_spec_params=l_cntr_spec_params)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# by time since entry

if (F) {
fcn_plot_joint_fit(sel_var="n_t_5yr",
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params, 
                   fit_params=l_fit_params,
                   # colnames_df_result=colnames(l_incid_age_tfrom_imm$India$result),
                   list_ets_data=l_data$l_ets_plot_multi_cntr,
                   list_cntr_spec_params=l_cntr_spec_params,
                   log_flag=T)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# by AGE

l_incid_age_tfrom_imm$Pakistan$result %>% 
  filter(year>=2006 & year<2019) %>%
  group_by(year,age) %>%
  summarise(value=sum(value))

fcn_plot_joint_fit(sel_var="age",hjust_val = -0.4, geomtext_yval=1.2,
                   list_incid_age_tfrom_imm=l_incid_age_tfrom_imm[names(l_cntr_spec_params)],
                   joint_params=joint_CoB_UK_params, 
                   fit_params=l_fit_params,
                   list_ets_data=l_data$l_ets_plot_multi_cntr, # l_ets_truncated
                   list_cntr_spec_params=l_cntr_spec_params)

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