# if and when
l_params$joint$backgr_emig[c("truthval","year")] <- list(T, 2008:2020)
# backgr emigr rates
l_params$cntr_spec <- fcn_assign_backgr_em_rates(
              list_cntr_spec=l_params$cntr_spec,
              em_rate_vals=c("India"=8e-2, "Pakistan"=1e-3,
                            "Bangladesh"=5e-3,
                            "Sub_Saharan_Africa"=1e-3) )
# immigration scale-up
l_params$joint$flag_imm_scaling[c("truthval","start_yr")] <- list(F,2008)
l_params$cntr_spec <- fcn_assign_immigr_scaling(
                        list_cntr_spec = l_params$cntr_spec,
                        joint_pars = l_params$joint)

l_singlerun_params <- fcn_add_caption_l_fit_param(
    list_pars=l_params,
    list_fit_param=l_singlerun_params[l_params$joint$all_adj_params] )


# l_params$joint$t_max_ODE=1
l_singlerun_params$df_tot_pop <- fcn_calc_plot_age_distr_census(
                      list_single_run = l_singlerun_params,
                      list_pars = l_params,
                      # l_ONS_data = l_params$data$l_ONS_data,
                      plot_flag=T)

with(l_singlerun_params,
paste0(c("output/inflow_progr_immigr/manual_fits/demogr/pop_age_distr",
  gsub(" |-|\\.","",unlist(strsplit(x=fit_par_caption,split = "\n"))[4:5]),
  ".pdf"),collapse="")) %>%
     ggsave(width=44,height=22,units="cm")
