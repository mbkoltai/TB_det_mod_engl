# l_fit_params = list(p_F=0.18, sigma_F=0.24,
#                     sigma_S_baseval=5e-4, slow_progr_expdep=0.08,
#                     foi_init=list("India"=0.16,"Pakistan"=0.49,
#                                   "Bangladesh"=0.2,"Sub_Saharan_Africa"=0.21))
#
# LLH: -24156.2 (params: 0.132,0.171,0.000267,0.0995,0.391,0.425,0.268,0.385)
# LLH: -23237.5 (params: 0.12,0.0839,3.84e-05,0.174,0.38,0.513,0.447,0.631)

# foi_exp_last_yrs=list("India"=1,"Pakistan"=1,
# "Bangladesh"=1,"Sub_Saharan_Africa"=1)

# RUN SIMUL
# (progression matrices internally regenerated from progression parameters)
tic()
l_incid_age_tfrom_imm = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params,
  ethn_names=names(l_ets_plot_multi_cntr),
  list_foi_estimates=l_foi_estimates[[l_foi_estimates$sel_opt]],
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_ets_plot_multi_cntr,
    flag_reshape = T)
toc()

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(names(l_cntr_spec_params), 
              function(x) l_incid_age_tfrom_imm[[x]]$LLH)) %>% sum()

# plot
l_joint_fit_captions <- fcn_joint_fit_caption_df_llh(
  list_fit_params = l_fit_params,
  list_cntr_spec_params = l_cntr_spec_params,
  joint_params = joint_CoB_UK_params,
  l_ets_plot = l_ets_plot_multi_cntr,
  k_sel_fit_pars = 4)

# PLOT for ALL ETHNIC GROUPS
log_flag=F
lapply(names(l_incid_age_tfrom_imm),
       function(xx) data.frame(l_incid_age_tfrom_imm[[xx]]$result,ethn=xx)) %>% 
  bind_rows() %>%
  filter(year %in% unique(l_ets_plot_multi_cntr$India$df_ets_plot$year)) %>%
  group_by(ethn,year,n_t_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) %>%
ggplot(aes(x=n_t_5yr,y=value)) + facet_grid(ethn~year,scales="free_y") + # 
  geom_line() + 
  geom_point(data=fcn_ets_reshape_plot(
    sel_plot_var="n_t_5yr",
    list_ets_plot = l_ets_plot_multi_cntr), color="red",alpha=1/2) +
  geom_text(data=l_joint_fit_captions$df_llh_plot,aes(label=LLH),size=3) +
  xlab("time since entry") + ylab("# cases") + 
  ggtitle(label=paste0("LLH=",
            round(sum(unlist(lapply(names(l_cntr_spec_params),
            function(xx) l_incid_age_tfrom_imm[[xx]]$LLH))))) ) +
  labs(caption = paste0(l_joint_fit_captions$caption_str,",FOI:",l_foi_estimates$sel_opt)) + 
  theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        strip.text=element_text(size=13))
