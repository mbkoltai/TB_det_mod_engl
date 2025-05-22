# model LIN or NONLIN?
# LOAD all params from saved files
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# l_params$joint$nonlin_flag <- list(CoB=F,UK=F)

# BACKGROUND EMIGR RATE 
if ( length(l_params$cntr_spec$India$backgr_emig$rate) != 
     with(l_params$joint,(sim_end_yr-imm_flow_sim_start_yr)*n_age/d_age) ) {

# check rates (backgr_emig_rate)
# unlist(lapply(names(l_params$cntr_spec), \(x) unique(l_params$cntr_spec[[x]]$backgr_emig$rate)))
l_params$cntr_spec <- fcn_assign_backgr_em_rates(
  list_pars = l_params # ,
  # start_yr=list("India"=2009,"Pakistan"=2011,"Bangladesh"=2009, "Sub_Saharan_Africa"=2004),
  # stop_yr=list("India"=2018,"Pakistan"=2014,"Bangladesh"=2014,"Sub_Saharan_Africa"=2014), 
  # max_n_tse=1,start_age_gr = 1,
  # em_rate_vals=c("India"=0,"Pakistan"=0,"Bangladesh"=0,"Sub_Saharan_Africa"=0)
  )

}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS data shld be in line w/ model settings

if (max(l_params$data$l_ets_plot_multi_cntr$India$matr_ets$n_tse) != 
    with(l_params$joint,(sim_end_yr-imm_flow_sim_start_yr)/d_age) ) {
l_params$data$l_ets_plot_multi_cntr <- fcn_create_ets_data_struct(joint_pars = l_params$joint)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
## Emigration matrices - check dimension

if ( with(l_params$joint, (sim_end_yr-imm_flow_sim_start_yr)/d_age) !=
with(l_params, ncol(cntr_spec$India$K_emigr$all)/joint$n_age) ) {

l_params$cntr_spec <- fcn_create_emigr_matrs(list_cntr_spec_par = l_params$cntr_spec,
                       list_data = l_params$data,
                        joint_params = l_params$joint)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# manual setting
if (F) {
l_singlerun <- fcn_add_caption_l_fit_param(
  list_pars = l_params,
  list_fit_param = create_named_param_list(
    single_val_pars = c("p_F"=0.379,"sigma_F"=0.22,
      "slowprogr_baseval"=1e-4,"slow_progr_expdep"=0.125,
      "k_recov"=1/2, "k_TB_death"=0 ), 
    foi_uk = c(11.9,22.2,28.2,15.5)/1e4,
    foi_cob = c(22,23.4,15.7,33.8)/1e4, 
    uk_trend = c(1998.78,0.11), 
    cob_trend = c(1979.5,0.0556)   )
  )
}

# from mcmc
if (F) {
l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc=l_mcmc_loop$df_mcmc_params, # %>% 
    # mutate(across(contains("foi_uk"),~0)), 
    # mutate(across(contains("foi_cob"),~0)), 
    list_par=l_params,
    sel_opt=list("type"=c("last_n","range")[1],"n_sel"=50))
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# !!!!!!!!!! RUN SIMUL !!!!!!!!!!!!!!!
tic()
l_singlerun$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
  joint_params=l_params$joint,
  fit_params=l_singlerun,
  list_cntr_spec_params=l_params$cntr_spec,
  list_data=l_params$data, # l_ets_truncated,
  flag_reshape=T,
  LLH_age_struct=list(calc=F,LLH=F) )
toc()

# all likelihoods
unlist(lapply(l_singlerun$l_incid_age_tfrom_imm, `[[`, "LLH")) %>% sum()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# TSE or age-groups separately, dynamics by year

if (T) {
  lapply(1:4, function(x)
    fcn_plot_tse_age_year_sel_eth(
        list_par = l_params,
        sel_eth = l_params$joint$cntr_names[x],
        list_singlerun = l_singlerun, 
        y_scale_val="fixed",
        sel_yrs = seq(2006,2018,2),
        save_flag=T )
    )
}

if (F) {
# TREND of ALL cases (sim vs ETS)
fcn_plot_time_trend_allcases(
  list_par=l_params,
  list_singlerun=l_singlerun,
  save_flag=F)
}

if (F) {
  # TSE/AGE distribution by YEAR
  fcn_plot_dyn_panels_age_tse_years(
    panels_by_yr=T,
    sel_var=c("n_tse","age")[2],
    sel_yrs = c(2006:2011, seq.default(2012,2018,2)),
    list_single_run=l_singlerun,
    y_scale = "fixed",  
    list_params=l_params,
    save_flag=F)
}

if (F) {
# time trend, faceted by TSE/age
fcn_plot_dyn_panels_age_tse_years(
    sel_var=c("n_tse","age")[1],
    list_single_run=l_singlerun,
    list_params=l_params, y_scale="fixed",
    sel_var_plot_max=15,
    save_flag=T)
}


if (F) {
  fcn_plot_cob_preval_dyn(
    list_par=l_params,
    list_single_run=l_singlerun,
    y_uplim_val=1/10,sel_years = c(2e3,2010,2018),
    save_flag=F)
}

if (F) {
  fcn_calc_plot_age_distr_census(
    list_single_run=c(l_singlerun[setdiff(names(l_singlerun),"p_F")],p_F=0),
    list_pars=list(
        joint=c(l_params$joint[setdiff(names(l_params$joint),"nonlin_flag")],
                list(nonlin_flag=list(CoB=T,UK=T)) ),
        cntr_spec=l_params$cntr_spec,
        data=l_params$data),
    plot_flag=T)
  # ggsave(paste0(l_singlerun$full_path,"/popul_age_struct.pdf"),
  #    width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# inspect age distribs

# l_singlerun$l_incid_age_tfrom_imm$India$result %>%
#   filter(year %in% 2006:2018) %>%
#   group_by(n_tse,age_br) %>%
#   # summarise(value=sum(value)) %>%
#   # pivot_wider(names_from = n_tse) %>%
#   # filter(L_type %in% "Lf") %>%
# ggplot(aes(x=age_br,y=value,group=interaction(year,L_type),color=L_type)) + 
#   facet_wrap(~n_tse,scales="free_y") +
#   geom_line() + 
#   # scale_x_discrete(breaks=show_every_nth(n=3)) +
#   theme_bw() + l_params$joint$standard_theme + 
#   theme(axis.text.x=element_text(size=9))
# 
# ### ### ### ### 
# tic()
# xx <- fcn_calc_joint_params_all_groups(
#   joint_params=l_params$joint,
#   fit_params=l_singlerun,
#   list_cntr_spec_params=l_params$cntr_spec,
#   list_data=l_params$data, # l_ets_truncated,
#   flag_reshape=F,
#   LLH_age_struct=list(calc=F,LLH=F))
# toc()
# 
# lapply(1:with(l_params$joint, n_dim/n_age), function(x) fcn_split_matrix_vert(
#           mat = Reduce("+",lapply(1:2, function(x) 
#                   fcn_split_matrix_vert(mat=xx$India$result,n_split=2)[[x]]*c(exp(0.14*(0:44)),0.33)[x] )),
#           n_split = with(l_params$joint, n_dim/n_age)
#                         )[[x]][(2006:2018)-1950+1,] %>% 
#                 as.data.frame() %>% mutate(n_tse=x,year=2006:2018) %>%
#                 pivot_longer(!c(n_tse,year),names_to="age") %>%
#                 mutate(age=as.numeric(gsub("V","",age)))  ) %>%
#   bind_rows() %>%
# ggplot(aes(x=age,y=value,group=year,color=year)) + 
#   facet_wrap(~n_tse,scales="free_y") +
#   geom_line() + # scale_x_discrete(breaks=show_every_nth(n=3)) +
#   theme_bw() + l_params$joint$standard_theme + 
#   theme(axis.text.x = element_text(size=9))

# x_Ls <- xx$India$result[(2006:2018)-1950+1,1:(35*45)]
# x_Ls[1,]


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# everyth in one run

# # l_params$joint$foi_trend$CoB=NULL
# # l_params$joint$start_yr l_params$joint$exp_coeff
# # l_params$joint$foi_trend$uk
# 
# l_params$joint$foi_trend$uk <- list(exp_coeff=1/2,start_yr=2006)
# # l_params$joint$foi_trend$cob <- NULL # list(exp_coeff=5,start_yr=2008)
# 
# if (F) {
#   l_singlerun <- fcn_add_caption_l_fit_param(
#   list_pars = l_params,
#   list_fit_param = create_named_fit_param_list(
#     par_vals = with(l_params$joint$fixed_param_vals,
#           c(0.141,0.264, # "p_F", "sigma_F",
#             slowprogr_baseval, 0.229, # "slowprogr_baseval", "slow_progr_expdep"
#             k_recov, k_TB_death,  #
#             c(0.00034,0.000305,0.000451,9.72e-05), # FoI_UK 
#              c(0.000846,0.000905,0.000535,0.000995) ) ), # FoI_CoB,
#     par_names = l_params$joint$all_adj_params,
#     cntr_names=names(l_params$cntr_spec) ) )
# }
# 
# if (T) {
# l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
#     datafr_mcmc=l_mcmc_loop$df_mcmc_params, #  %>% mutate(across(contains("foi_cob.Bangladesh"),~3e-4))
#     # %>% mutate(across(contains("foi_uk"),~0)), 
#     list_par=l_params,
#     sel_opt=list("type"=c("last_n","range")[1],"n_sel"=40))
# }
# 
# # l_singlerun$foi_cob$Bangladesh <- 3e-4
# 
# ### ### ### ### ### ### ### ### ### ### ### ### 
# # !!!!!!!!!! RUN SIMUL !!!!!!!!!!!!!!!
# tic()
# l_singlerun$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
#   joint_params=l_params$joint,
#   fit_params=l_singlerun,
#   list_cntr_spec_params=l_params$cntr_spec,
#   list_data=l_params$data, # l_ets_truncated,
#   flag_reshape=T,
#   LLH_age_struct=list(calc=F,LLH=F))
# toc()
# 
# # all likelihoods
# unlist(lapply(l_singlerun$l_incid_age_tfrom_imm, `[[`, "LLH")) %>% sum()
# 
# # sum by year
# # l_singlerun$l_incid_age_tfrom_imm$Bangladesh$result %>% 
# #   filter(year %in% 2006:2018) %>% group_by(year) %>% summarise(sum(value))
# # l_params$data$l_ets_plot_multi_cntr$Bangladesh$df_ets_plot %>%
# #   group_by(year) %>% summarise(sum(value,na.rm = T))
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# 
# fcn_plot_tse_age_year_sel_eth(
#     list_par = l_params,
#     sel_eth = l_params$joint$cntr_names[1],
#     list_singlerun = l_singlerun, 
#     # y_scale_val="fixed",
#     y_axes_up_lim=20,
#     sel_yrs = seq(2006,2018,2),
#     save_flag=F)
# 
# if (F) {
# # TREND of ALL cases (sim vs ETS)
# fcn_plot_time_trend_allcases(
#   list_par=l_params,
#   list_singlerun=l_singlerun,
#   save_flag=F)
# }
# 
# if (F) {
#   fcn_plot_cob_preval_dyn(
#     list_par=l_params,
#     sel_years = c(2010,2012,2015,2020),
#     list_single_run=l_singlerun,
#     save_flag=F)
# }
# 
# # latent dynamics in UK
# if (F) {
# lapply(fcn_split_matrix_vert(fcn_calc_joint_params_all_groups(
#   joint_params=l_params$joint,
#   fit_params=l_singlerun,
#   list_cntr_spec_params=l_params$cntr_spec,
#   list_data=l_params$data, # l_ets_truncated,
#   flag_reshape=F,
#   LLH_age_struct=list(calc=F,LLH=F))$India$result,
#   n_split=2), rowSums) %>% 
#   bind_cols() %>% setNames(nm=c("Ls","Lf")) %>%
#   mutate(year=1950:2020) %>%
#   pivot_longer(!year) %>%
#   filter(year>=2e3) %>%
# ggplot(aes(x=year,y=value,group=1)) + 
#   facet_wrap(~name,scale="free_y") + 
#   geom_line() + geom_point() +
#   theme_bw() + l_params$joint$standard_theme
# }
