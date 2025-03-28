# if and when
l_params$joint$backgr_emig[c("truthval","year")] <- list(T, 2006:2020)
# backgr emigr rates
l_params$cntr_spec <- fcn_assign_backgr_em_rates(
              list_cntr_spec=l_params$cntr_spec,
              em_rate_vals=c("India"=1e-3, "Pakistan"=1e-3,
                            "Bangladesh"=1e-3,
                            "Sub_Saharan_Africa"=1e-3) )
# immigration scale-up
l_params$joint$flag_imm_scaling=F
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
                      plot_flag = T)

# with(l_params, paste0("output/inflow_progr_immigr/manual_fits/demogr/pop_age_distr",
#       ifelse(joint$backgr_emig$truthval,paste0("_backgr_em_",fcn_shorten_geogr_names(
#           fcn_print_name_vals( unlist(lapply(cntr_spec, function(x)
#           x$K_emigr_baseline)),btwn_name_val="",btwn_vars=","))),""), ".pdf")) %>%
#     ggsave(width=44,height=22,units="cm")
