l_params$joint$nonlin_flag <- list(CoB=F,UK=F)

l_params$cntr_spec <- fcn_assign_backgr_em_rates(
  list_pars = l_params,
  start_yr=list("India"=2009, "Pakistan"=2011,
                "Bangladesh"=2009, "Sub_Saharan_Africa"=2004),
  stop_yr=list("India"=2018,"Pakistan"=2014,"Bangladesh"=2014,
               "Sub_Saharan_Africa"=2014), #  %>% lapply(function(x) x-1)
  max_n_tse=3,
  em_rate_vals=c("India"=0.15,"Pakistan"=0.05,
                 "Bangladesh"=0.05,"Sub_Saharan_Africa"=0.05)*c(1,0,0,0) ) # 

# manual setting
if (F) {
l_singlerun_params <- fcn_add_caption_l_fit_param(
  list_pars = l_params,
  list_fit_param = create_named_fit_param_list(
    par_vals = with(l_params$joint$fixed_param_vals,
          c(0.2,0.24, # "p_F", "sigma_F",
            slowprogr_baseval, 0.2, # "slowprogr_baseval", "slow_progr_expdep"
            k_recov, k_TB_death,  #
            c(1e-4,1e-4,1e-04,1e-6)*0, # FoI_UK 
             c(7e-4,8e-4,7e-04,8e-4) ) ), # FoI_CoB,
    par_names = l_params$joint$all_adj_params,
    cntr_names=names(l_params$cntr_spec) ) )
}

# from mcmc
if (T) {
l_singlerun_params <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc=l_mcmc_loop$df_mcmc_params, #  %>% mutate(across(contains("foi_uk"),~0)), 
    list_par=l_params,
    sel_opt=list("type"=c("last_n","range")[1],"n_sel"=40))
}

### ### ### ### ### ### ### ### ### ### ### ### 
# !!!!!!!!!! RUN SIMUL !!!!!!!!!!!!!!!
tic()
l_singlerun_params$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
  joint_params=l_params$joint,
  fit_params=l_singlerun_params,
  list_cntr_spec_params=l_params$cntr_spec,
  list_data=l_params$data, # l_ets_truncated,
  flag_reshape=T,
  LLH_age_struct=list(calc=F,LLH=F))
toc()

# all likelihoods
unlist(lapply(l_singlerun_params$l_incid_age_tfrom_imm, `[[`, "LLH")) %>% sum()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# TSE or age-groups separately, dynamics by year

if (T) {
  lapply(1:4, function(x) fcn_plot_tse_age_year_sel_eth(
    list_par = l_params,
    sel_eth = l_params$joint$cntr_names[x],
    list_singlerun = l_singlerun_params, 
    # y_scale_val="fixed",
    sel_yrs = seq(2006,2018,2),
    save_flag=T) )
}

if (F) {
# TREND of ALL cases (sim vs ETS)
fcn_plot_time_trend_allcases(
  list_par=l_params,
  list_singlerun=l_singlerun_params,
  save_flag=T)
}

if (F) {
  # panels are years, x-axis TSE/age
  fcn_plot_dyn_panels_age_tse_years(
    panels_by_yr=T,
    sel_var=c("n_tse","age")[1],
    sel_yrs = seq.default(2006,2018,2),
    list_single_run=l_singlerun_params,
    list_params=l_params,
    save_flag=F)
}

if (F) {
  # panels are TSE/age groups, x-axis years
  fcn_plot_dyn_panels_age_tse_years(
    sel_var=c("n_tse","age")[1],
    list_single_run=l_singlerun_params,
    list_params=l_params,
    sel_var_plot_max=12,
    save_flag=T)
}


if (F) {
  fcn_plot_cob_preval_dyn(
    list_par=l_params,
    list_single_run=l_singlerun_params,
    save_flag=F)
}

if (F) {
  fcn_calc_plot_age_distr_census(
    list_single_run=c(l_singlerun_params[setdiff(names(l_singlerun_params), "p_F")],p_F=0),
    list_pars=list(
        joint=c(l_params$joint[setdiff(names(l_params$joint),"nonlin_flag")],
                list(nonlin_flag=list(CoB=T,UK=T)) ),
        cntr_spec=l_params$cntr_spec,
        data=l_params$data),
    plot_flag=T)
  # ggsave(paste0(l_singlerun_params$full_path,"/popul_age_struct.pdf"),
  #    width=44,height=22,units="cm")
}