# model LIN or NONLIN?
# LOAD all params from saved files
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# l_params$joint$nonlin_flag <- list(CoB=F,UK=F)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# check if parameters consistent wth imm start year setting
# l_params$joint$imm_flow_sim_start_yr
l_params <- fcn_check_params_dep_imm_start_yr(list_param = l_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# manual setting
if (F) {
l_singlerun <- fcn_add_caption_l_fit_param(
  list_pars = l_params,
  list_fit_param = create_named_param_list(
    joint_params = l_params$joint,
    single_val_pars = c("p_F"=0.77,"sigma_F"=0.53,
      "slow_progr_expdep"=0.14,
      "cob_trend_coeff" = 0.076, 
      "uk_trend_coeff" = 0.14, 
      "cob_trend_yr" = l_params$joint$fixed_param_vals$cob_trend_yr, 
      "uk_trend_yr" = l_params$joint$fixed_param_vals$uk_trend_yr,
      "slowprogr_baseval"=1e-4, "k_recov"=1/2, "k_TB_death"=0),
    foi_cob = c(5.2,5.5,4,7)/1e4, 
    foi_uk = c(3.3,2.9,1.7,2.8)/1e4   ) 
  )

}

# from mcmc
if (F) {
l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc=l_mcmc_loop$df_mcmc_params, 
    list_par=l_params,
    sel_opt=list("type"=c("last_n","range")[1],"n_sel"=50))

    # %>% mutate(across(contains("foi_uk"),~0)), 
    # mutate(across(contains("foi_cob"),~0)), 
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

if (F) {
  lapply(list(1:4,4)[[1]], function(x)
    fcn_plot_tse_age_year_sel_eth(
        list_par = l_params,
        sel_eth = l_params$joint$cntr_names[x],
        list_singlerun = l_singlerun, 
        # y_scale_val="fixed",
      y_axes_up_lim = 15,
        sel_yrs = seq(2006,2018,2),
        save_flag=T)   )
}

if (F) {
# TREND of ALL cases (sim vs ETS)
fcn_plot_time_trend_allcases(
  list_par=l_params, # y_fixed=T,
  list_singlerun=l_singlerun,
  save_flag=T)
}

if (F) {
  # TSE/AGE distribution by YEAR
  lapply(list(1:2,1)[[1]], \(x) fcn_plot_dyn_panels_age_tse_years(
    panels_by_yr=T,
    sel_var=c("n_tse","age")[x],
    sel_yrs = c(2006:2011, seq.default(2012,2018,2)),
    list_single_run=l_singlerun,
    # y_scale = "fixed", # plot_pars=list(alpha=1/3,size=1.5),
    list_params=l_params,
    save_flag=T) )
}

if (F) {
# time trend, faceted by TSE/age
lapply(list(1:2,1)[[T]], \(x) fcn_plot_dyn_panels_age_tse_years(
    sel_var=c("n_tse","age")[x],
    list_single_run=l_singlerun,
    list_params=l_params, # y_scale="fixed",
    sel_var_plot_max=12,
    save_flag=T) )
}

# PREVALENCE
if (F) {
  fcn_plot_cob_preval_dyn(
    list_par=l_params,
    list_single_run=l_singlerun,
    y_uplim_val=0.02,sel_years=c(2e3,2010,2018),
    save_flag=T)
}

# prevalence of all latent
if (F) {
  
# data
with(list(df_TB_pred=l_params$data$TB_predict$df_aggreg_eth_age %>%
  filter(n_test>5) %>%
  mutate(ethnicity=substr(ethnicity,1,nchar(ethnicity)-1),
    ethnicity=ifelse(grepl("Afric",ethnicity),"SSA",ethnicity),
    eth=fcn_shorten_geogr_names(ethnicity)) %>%
  rename(value=prop_pos),
  latent_testing=l_params$data$latent_testing_2019_2023 %>% 
    mutate(eth=fcn_shorten_geogr_names(CoB)) %>%
    filter(grepl("positivit",name)) ),
  # modelled
fcn_plot_cob_preval_dyn(
  list_par=l_params,
  list_single_run=l_singlerun,
  y_uplim_val=0.02,
  plot_flag=F) %>%
  filter(year %in% seq.default(2006,2018,4) & varname %in% c("Ls","Lf")) %>%
  group_by(year,eth,age) %>%
  summarise(value=sum(value)) %>%
ggplot(aes(x=age,y=100*value)) + facet_wrap(~eth) +
  geom_line(aes(group=year,color=year)) + 
  # geom_point(data=df_TB_pred,aes(x=age,y=100*value,size=n_test),inherit.aes=F,alpha=1/3) +
  geom_hline(data=latent_testing, aes(yintercept=value*100,linetype=factor(year)),
    color="black",alpha=1/2,linewidth=1) +
  guides(linetype=guide_legend(title="LTBI data", order=2) ) +
  ylab("% LTBI") + labs(color="modelled prevalence") +
  theme_bw() + l_params$joint$standard_theme # + theme(legend.)
  )
  
  if (F) {
    ggsave(paste0(l_singlerun$full_path,"/LTBI_preval_with_TB_report_data.pdf"),
          width=44,height=22,units="cm")
    }
    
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
  # SAVE
  ggsave(paste0(l_singlerun$full_path,"/popul_age_struct.pdf"),
     width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# TB case numbers 2019-2024
if (F) {
read_csv(
  "data/Tuberculosis-in-England-reports/England_TB_totals_2019_2025_monthly.csv") %>%
  pivot_longer(!Month,names_to = "year") %>%
  mutate(year=as.numeric(gsub(" \\(number\\)","",year)),
        year_month=my(paste0(Month,year))) %>%
  arrange(year_month) %>%
  complete(year_month=seq(min(year_month),max(year_month),by="1 month")) %>%
  filter(year_month <= max(year_month[!is.na(value)])) %>%
  group_by(year) %>%
  mutate(year_total=sum(value,na.rm=T)) %>%
  pivot_longer(!c(year_month,year,Month),names_to="var_type") %>%
  filter(var_type == "value" | (var_type %in% "year_total" & Month %in% "June" & year<2025) ) %>%
  mutate(bar_width = ifelse(var_type %in% "year_total", 200, 25),
        var_type=ifelse(var_type %in% "year_total","yearly total","by month")  ) %>%
ggplot(aes(x=year_month,y=value,fill=var_type)) + 
  facet_wrap(~var_type,scale="free_y") +
  geom_col(aes(width=bar_width),position="identity",alpha=1/2) +
  scale_x_date(date_breaks="12 months") + 
  xlab("") + ylab("TB cases in England") + labs(fill="") +
  theme_bw() + l_params$joint$standard_theme
# save
ggsave(paste0("output/ETS_plots","/TB_cases_2019_2025.pdf"),
     width=44,height=22,units="cm")
}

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
