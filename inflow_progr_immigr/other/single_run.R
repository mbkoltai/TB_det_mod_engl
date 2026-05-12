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
# l_params$joint$fixed_param_vals[c("cob_trend_yr","uk_trend_yr")] <- list(2012,2012)
l_singlerun <- fcn_add_caption_l_fit_param(
  list_pars = l_params,
  list_fit_param = create_named_param_list(
    joint_params = l_params$joint,
    single_val_pars = c("p_F"=0.69,"sigma_F"=0.265,
        "slow_progr_expdep"=0.12,
        "uk_trend_coeff" = 0.05,
        "uk_trend_yr" = l_params$joint$fixed_param_vals$uk_trend_yr, # 
        "slowprogr_baseval"=1e-4, "k_recov"=1/2, "k_TB_death"=0),
    cob_trend_coeff = c(0.505,0.495,0.53,0.49),
    cob_trend_yr = setNames(object=list(2012,2007,2006,2005),nm=l_params$joint$cntr_names),
      # l_params$joint$fixed_param_vals$cob_trend_yr,
    foi_cob = c(4.8,6,4.7,7.8)/1e4,
    foi_uk = c(3.4,2.9,1.8,2.4)/1e4 )  )
}

# from mcmc
l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc=l_mcmc$df_mcmc_params,
    list_par=l_params,
    sel_opt=list("type"=c("last_n","range")[1],"n_sel"=50) ) # ,show_output=T

# edit existing param vector
if (F) {
  l_singlerun <- fcn_assign_single_paramvect_from_existing(l_single = l_singlerun,
                      list_par = l_params,
        par_change = list("uk_trend_coeff"=0,
            "cob_trend_coeff"=lapply(l_singlerun$cob_trend_coeff, \(x) x*0) )
        )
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

# TREND of ALL cases (sim vs ETS)
if (F) {
fcn_plot_time_trend_allcases(
  list_par=l_params, # y_fixed=T,
  list_singlerun=l_singlerun,
  save_flag=T)
}

# save l_single
if (F) {
save(l_singlerun,file=paste0(l_singlerun$full_path,"l_singlerun.Rdata"))
}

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
  # TSE/AGE distribution by YEAR
  lapply(list(1:2,2)[[1]], \(x) fcn_plot_dyn_panels_age_tse_years(
    panels_by_yr=T,
    sel_var=c("n_tse","age")[x],
    sel_yrs=c(seq.default(2006:2011),2012:2018),
    list_single_run=l_singlerun,
    # y_scale = "fixed", # plot_pars=list(alpha=1/3,size=1.5),
    list_params=l_params,
    save_flag=T) )
}

if (F) {
# time trend, faceted by TSE/age
lapply(list(1:2,1)[[1]], \(x) fcn_plot_dyn_panels_age_tse_years(
    sel_var=c("n_tse","age")[x],
    list_single_run=l_singlerun,
    list_params=l_params, # y_scale="fixed",
    sel_var_plot_max=12,
    save_flag=T) )
}

# PREVALENCE BY AGE
if (F) {
  fcn_plot_cob_preval_dyn(
    list_par=l_params,
    list_single_run=l_singlerun,
    y_uplim_val=0.02,sel_years=c(2e3,2010,2018),
    save_flag=T)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# overall prevalence (whole pop) 

# source("inflow_progr_immigr/functions/load_plot_theme.R")

fcn_plot_cob_preval_dyn(
  list_par=l_params,
  list_single_run=l_singlerun,age_spec_preval = F,
  plot_flag=F) %>% pivot_longer(!c(eth,year)) %>%
  mutate(LTBI_pos=name %in% c("Ls","Lf","R")) %>%
  filter(LTBI_pos) %>%
  group_by(eth,year) %>%
  summarise(value=sum(value)) %>%
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
  filter(year>2010) %>%
ggplot(aes(x=year,y=value*100,color="Model")) + facet_wrap(~eth) +
  geom_line(linewidth=1,alpha=2/3) +
  geom_point(data=l_params$data$latent_testing_2019_2023 %>% 
    mutate(eth=fcn_shorten_geogr_names(CoB)) %>%
    filter(grepl("positivit",name)),aes(color="Data"),size=5,alpha=1/2) +
  scale_color_manual(name="", values = c("Model"="black","Data"="blue")) +
  xlab("") + ylab("% LTBI positive") + 
  labs(caption="Data from Tuberculosis in England, 2024 report.\nModelled prevalence=Ls+Lf+R") +
  scale_x_continuous(breaks=2000:2024) +
  scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + l_params$joint$standard_theme

if (F) {
    ggsave(paste0(l_singlerun$full_path,
      "/LTBI_preval_no_age_model_report.pdf"),
          width=44,height=22,units="cm")
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# CENSUS age distrib

if (F) {
  fcn_calc_plot_age_distr_census(
    list_single_run=c(l_singlerun[setdiff(names(l_singlerun),"p_F")],p_F=0),
    list_pars=list(
        joint=c(l_params$joint[setdiff(names(l_params$joint),"nonlin_flag")],
                list(nonlin_flag=list(CoB=F,UK=T)) ),
        cntr_spec=l_params$cntr_spec,
        data=l_params$data),
    plot_flag=T)
  # SAVE
  ggsave(paste0(l_singlerun$full_path,"/popul_age_struct.pdf"),
     width=44,height=22,units="cm")
}

# # prevalence dynamics
# if (F) {
# fcn_plot_cob_preval_dyn(
#   list_par=l_params,
#   list_single_run=l_singlerun,
#   y_uplim_val=0.02,
#   plot_flag=F) %>%
#   filter(varname %in% c("Ls","Lf") & year>1990) %>% # year %in% seq.default(2006,2018,4) & 
# ggplot(aes(x=year,y=value*100,group=age,color=age)) + #
#   facet_grid(varname~eth,scale="free_y") +
#   geom_line() + 
#   xlab("") + ylab("% population") + labs(caption=l_singlerun$fit_par_caption) +
#     ggtitle("% latent prevalence among new immigrants") +
#   theme_bw() + l_params$joint$standard_theme # + theme(legend.position="top")
#   # save
#   ggsave(paste0(l_singlerun$full_path,"/latent_preval_dyn.pdf"),
#           width=44,height=22,units="cm")
# }
# 
# # prevalence of all latent by age vs LTBI data
# if (F) {
# # data
# with(list(df_TB_pred=l_params$data$TB_predict$df_aggreg_eth_age %>%
#   filter(n_test>5) %>%
#   mutate(ethnicity=substr(ethnicity,1,nchar(ethnicity)-1),
#     ethnicity=ifelse(grepl("Afric",ethnicity),"SSA",ethnicity),
#     eth=fcn_shorten_geogr_names(ethnicity)) %>%
#   rename(value=prop_pos),
#   latent_testing=l_params$data$latent_testing_2019_2023 %>% 
#     mutate(eth=fcn_shorten_geogr_names(CoB)) %>%
#     filter(grepl("positivit",name)) ),
#   # modelled
# fcn_plot_cob_preval_dyn(
#   list_par=l_params,
#   list_single_run=l_singlerun,
#   y_uplim_val=0.02,
#   plot_flag=F) %>%
#   filter(year %in% seq.default(2006,2018,4) & varname %in% c("Ls","Lf")) %>%
#   group_by(year,eth,age) %>%
#   summarise(value=sum(value)) %>%
# ggplot(aes(x=age,y=100*value)) + facet_wrap(~eth) +
#   geom_line(aes(group=year,color=year)) + 
#   # geom_point(data=df_TB_pred,aes(x=age,y=100*value,size=n_test),inherit.aes=F,alpha=1/3) +
#   geom_hline(data=latent_testing, aes(yintercept=value*100,linetype=factor(year)),
#              color="black",alpha=1/2,linewidth=1) +
#   guides(linetype=guide_legend(title="LTBI data",order=2) ) +
#   scale_y_continuous(breaks = seq.default(0,30,5)) +
#   ylab("% LTBI") + labs(color="modelled prevalence") +
#   theme_bw() + l_params$joint$standard_theme # + theme(legend.)
#   )
#   
#   if (F) {
#     ggsave(paste0(l_singlerun$full_path,"/LTBI_preval_with_TB_report_data.pdf"),
#           width=44,height=22,units="cm")
#     }
#     
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# run with and without FoI in the UK
l_comp <- fcn_simul_comp_uk_foi(
                 joint_pars=l_params$joint, 
                 list_cntr_spec=l_params$cntr_spec,
                 list_single_run=l_singlerun)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# comparison of uk-foi vs NO uk-foi cases

# PLOT age/TSE distribution by YEAR, 
# w/ vs w/o UK infections

local({
    
  sel_yrs <- c(2006,2008,2010,2012:2018)
  save_flag=T
  
  for (sel_var in c("n_tse","age") ) {
  p <- lapply(1:length(l_comp), function(n_list_comp) 
      lapply(1:length(l_comp[[n_list_comp]]), # l_incid_age_tfrom_imm
        function(n_df) 
          data.frame(l_comp[[n_list_comp]][[n_df]]$result,
            ethn=names(l_comp[[n_list_comp]])[n_df], # $l_incid_age_tfrom_imm
            fit_type=names(l_comp)[n_list_comp]) )  %>% 
        bind_rows() %>%
        filter(year %in% sel_yrs) %>% # 
        group_by(ethn,year,!!sym(sel_var),fit_type) %>% # age
        summarise(value=sum(value)) %>%
        mutate(ethn=fcn_shorten_geogr_names(ethn) )  ) %>%
    bind_rows() %>%
    mutate(fit_type=gsub("no_","no ",
      gsub("uk_foi","UK infections",fit_type))) %>%
ggplot(aes(x=get(sel_var),y=value)) + 
    facet_grid(ethn~year,scales="free") + # 
    geom_line(aes(group=fit_type,color=fit_type)) + # ,linewidth=1
    geom_point(data=fcn_ets_reshape_plot(
      sel_plot_var=sel_var,
      list_ets_plot=l_params$data$l_ets_plot_multi_cntr,
      joint_pars=l_params$joint) %>%
        mutate(ethn=fcn_shorten_geogr_names(gsub("\n|-","_",ethn))) %>%
        filter(year %in% sel_yrs),
      color="black",alpha=1/3,size=1) +
    xlab(ifelse(grepl("age",sel_var),sel_var,"t-since-entry")) + ylab("# cases") + 
    labs(caption = l_singlerun$fit_par_caption ) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top",legend.title=element_blank() )
  if (grepl("age",sel_var)) { p <- p + scale_x_discrete(breaks=show_every_nth(n=6))}
  p
  # SAVE
  if (save_flag) {
    with(l_singlerun, 
      paste0(full_path, "foi_comp/n_case_by_",sel_var,"_fit_comp.pdf",collapse="")) %>%
      ggsave(width=36,height=20,units="cm") }

  p
  }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot UK-acquired vs imported-progressed cases
# by TSE and age (x-axis) all years on ONE panel

local({
  sel_var_plot_y=c("prop","n_inf")[2]
  save_flag=T
  
  df_plot <- lapply(c("age","n_tse"), function(sel_var)
    with(l_singlerun, lapply(1:length(l_comp), function(n_list_comp)
      lapply(1:length(l_comp[[n_list_comp]]), # $l_incid_age_tfrom_imm
        function(n_df) data.frame(
          l_comp[[n_list_comp]][[n_df]]$result, # $l_incid_age_tfrom_imm
          ethn=names(l_comp[[n_list_comp]])[n_df],
          fit_type=names(l_comp)[n_list_comp]) ) %>%
        bind_rows() %>%
        filter(year %in% 2006:2018) %>% #
        group_by(ethn,year,!!sym(sel_var),fit_type) %>%
        summarise(value=sum(value)) %>%
        mutate(ethn=fcn_shorten_geogr_names(ethn) ) )) %>%
      bind_rows() %>%
      group_by(ethn,year,!!sym(sel_var)) %>%
      summarise(value_uk_inf=value[!grepl("no",fit_type)]-value[grepl("no",fit_type)],
        value_imp_inf=value[grepl("no",fit_type)],
        value_tot=value[!grepl("no",fit_type)],
        prop_uk=value_uk_inf/value_tot)   ) %>%
    bind_rows() %>%
    mutate(age_num=as.numeric(age)*l_params$joint$d_age,
      n_tse=n_tse*l_params$joint$d_age) %>%
    select(!age) %>%
    rename(age=age_num,`time-since-entry`=n_tse) %>%
    pivot_longer(c(age,`time-since-entry`),names_to = "x_var",values_to = "x_value") %>% 
    filter(!is.na(x_value)) %>%
    pivot_longer(c(value_uk_inf,value_imp_inf,value_tot,prop_uk),
      names_to="y_var",values_to="y_value")
  
  p <- df_plot %>%
    filter(grepl(ifelse(grepl("prop",sel_var_plot_y),"prop_uk","inf"),y_var))  %>%
    mutate(y_var=gsub("value_uk_inf","UK-acquired",gsub("value_imp_inf","imported",y_var))) %>%
    ggplot(aes(x=x_value,y=y_value*ifelse(grepl("prop",sel_var_plot_y),100,1),
      group=interaction(x_var,y_var,year),color=x_var,alpha=year,
      linetype=y_var)) + # prop_uk*100
    geom_line() + 
    # geom_point(data=dataa.frame() aes(y=10),color=NA) +
    facet_wrap(~ethn,scales="free_y") + # ifelse(grepl("prop",sel_var_plot_y),"fixed","free_y")
    xlab("age/time-since-entry (year)") + # sel_var_plot_x
    ylab(ifelse(grepl("prop",sel_var_plot_y),
      "UK-acquired cases as % of total","number of cases")) +
    # scale_linetype_manual() +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top",legend.title=element_blank())
  # SAVE
  if (save_flag) {
    with(l_singlerun, 
      paste0(full_path, "foi_comp/",
        ifelse(grepl("prop",sel_var_plot_y),"prop_uk","n_uk_"),
        "inf_by_age_TSE.pdf",collapse="")) %>%
      ggsave(width=36,height=24,units="cm") }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Prop UK-acquired out of ALL cases, by year

local({
  # sel_var_y=c("value_tot","value_imp_inf")[1]
  save_flag <- c(csv=F,plot=F)
  # all cases or only TSE < 5, 10..
  
  df_prop <- lapply(c(5,10,30,70), function(x_tse)
    lapply(names(l_comp$uk_foi), function(x)
      with(list(uk_foi=(l_comp$uk_foi[[x]]$result %>%
          group_by(year) %>%
          summarise(value=sum(value[n_tse<=x_tse])))$value, 
        no_uk_foi=(l_comp$no_uk_foi[[x]]$result %>%
            group_by(year) %>%
            summarise(value=sum(value[n_tse<=x_tse])))$value),
        data.frame(ethn=fcn_shorten_geogr_names(x),
          year=unique(l_comp$uk_foi$India$result$year),
          uk_inf=uk_foi-no_uk_foi,
          uk_imp=no_uk_foi,
          n_tse=x_tse) %>%
          mutate(prop_uk_acq=uk_inf/(uk_imp+uk_inf)) )  ) %>%
      bind_rows() %>%
      filter(year %in% 2006:2018) ) %>% 
    bind_rows() 
  
  p <- df_prop %>%
    mutate(n_tse=ifelse(n_tse %in% 70,"all",n_tse),
      n_tse=factor(n_tse,levels=unique(n_tse))) %>%
    group_by(year,n_tse) %>%
    mutate(prop_uk_acq_all=sum(uk_inf)/sum(uk_imp+uk_inf)) %>%
    pivot_longer(c(prop_uk_acq_all,prop_uk_acq)) %>%
    mutate(ethn=ifelse(name %in% "prop_uk_acq_all","all",ethn)) %>%
    select(!c(uk_inf,uk_imp)) %>%
    distinct() %>%
    rename(prop_uk_acq=value) %>%
ggplot(aes(x=year,y=prop_uk_acq*100,group = n_tse,color=factor(n_tse))) + 
    facet_wrap(~ethn) + 
    geom_line(linewidth=1) + geom_point(shape=21,alpha=1/2,size=2) +
    scale_x_continuous(breaks=2006:2018) + 
    scale_y_continuous(limits=c(0,NA)) +
    labs(color="TSE ≤") + # scale_y_log10() +
    # ggtitle("proportion of UK-acquired (of total)") +
    xlab("") + ylab("% of cases UK-acquired") + # ratio/
    labs(caption = l_singlerun$fit_par_caption ) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top")
  # SAVE
  if (save_flag[["plot"]]) {
    with(l_singlerun, 
      paste0(full_path,"foi_comp/","uk_inf_prop_tot.pdf",collapse="")) %>%
      ggsave(width=44,height=22,units="cm") }
  
  # SAVE csv
  # by ethnicity
  if (save_flag[["csv"]]) {
    write_csv(df_prop %>% 
        mutate(uk_inf=round(uk_inf),
          uk_imp=round(uk_imp)),
      file=paste0(l_singlerun$full_path,
        "uk_nonuk_case_prop_by_eth.csv"))
    # aggregated
    write_csv(df_prop %>% 
        group_by(year,n_tse) %>%
        summarise(uk_imp_inf=sum(uk_imp),
          uk_acq_inf=sum(uk_inf),
          prop_uk_acq=signif(uk_acq_inf/(uk_acq_inf+uk_imp_inf),3),
          uk_acq_per_imp_case=signif(uk_acq_inf/uk_imp_inf,3)) %>%
        mutate(uk_acq_inf=round(uk_acq_inf),
          uk_imp_inf=round(uk_imp_inf)) %>%
        arrange(n_tse,year),
      file=paste0(l_singlerun$full_path,
        "uk_nonuk_case_prop_aggreg.csv"))
  }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# TB case numbers 2019-2024
if (F) {
read_csv(
  "data/Tuberculosis_in_England_data//England_TB_totals_2019_2025_monthly.csv") %>%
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
#     datafr_mcmc=l_mcmc$df_mcmc_params, #  %>% mutate(across(contains("foi_cob.Bangladesh"),~3e-4))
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
