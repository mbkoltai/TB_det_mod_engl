### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
#
#   all_adj_params <- c("p_F",             # 1
#                     "sigma_F",           # 2
#                     "slowprogr_baseval", # 3
#                     "slow_progr_expdep", # 4
#                     "k_recov",           # 5
#                     "k_TB_death",        # 6
#                     "foi_uk",            # 7-10
#                     "foi_cob"            # 11-14
#                     )
#   fit_param_names <- grep("p_F|sigma|slow|foi",all_adj_params,value=T) # |foi
# 

# LOAD all params from saved files
load(file="inflow_progr_immigr/l_params.Rdata")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
source("inflow_progr_immigr/functions/load_plot_theme.R")

# # generate params again
# if (F) {
#   source("inflow_progr_immigr/functions/create_param_lists.R")
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# LOAD Rdata file from MCMC
load(
  paste0(
    "repo_output/foicob_foiuk_fixed_expdecay_startyr2005/",
    "foicob_foiuk_fixed_expdecay_startyr2005_1_20260320_181244_end103309_nit_19142.Rdata"
  # "repo_output/",
  # "cobtrendfit_uktrendfit_2000_foicobconst_foiukconst_NONLIN/",
  # "cobtrendfit_uktrendfit_2000_foicobconst_foiukconst_NONLIN",
  # "_1_20260522_194430_end024341_nit_28693.Rdata"
  )
  )

# ... AND assign fitting params from MCMC sampling (mean of last n / sel range rows)...
l_singlerun_params <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc = l_mcmc$df_mcmc_params, 
    list_par=l_params,
    sel_opt=list("type"=c("last_n","range")[1],
                  "n_sel"=50))

### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### 
# ADJUSTING FoI values and trends

if (F) {

# to manually reset FoI LEVELS, if switching between LINEAR and NONLINEAR MODEL VERSION
l_singlerun_params[grepl("^foi_cob", names(l_singlerun_params))] <- 0.15
l_singlerun_params[grepl("^foi_uk", names(l_singlerun_params))] <- 0.01
# l_singlerun_params[grepl("^foi_", names(l_singlerun_params))] <- 
#   lapply(l_singlerun_params[grepl("^foi_", 
#         names(l_singlerun_params))], function(x) x * 2)

# TO TURN OFF EXPONENTIAL DECAY for FoI
l_singlerun_params$cob_trend_coeff[] <- 0
l_singlerun_params$uk_trend_coeff <- 0

}

### ### ### ### ### ### ### ### ### ### ### ### 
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

########################## ########################## ##########################
########################## ########################## ##########################

# all likelihoods
unlist(lapply(l_singlerun_params$l_incid_age_tfrom_imm, `[[`, "LLH")) %>% sum()

########################## ########################## ##########################
########################## ########################## ##########################
# TREND of ALL cases (sim vs ETS)

# RE-RUN plot theme is broken
source("inflow_progr_immigr/functions/load_plot_theme.R")

fcn_plot_time_trend_allcases(
  list_par=l_params,
  list_singlerun=l_singlerun_params,
  # caption_flag=F,
  save_flag=F)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# TSE or age-groups separately, dynamics by year
# change "sel_var" in function, to switch between age and TSE

fcn_plot_dyn_panels_age_tse_years(
  panels_by_yr=T,
  sel_var=c("n_tse","age")[2],
  list_single_run=l_singlerun_params,
  list_params=l_params,
  sel_var_plot_max=12,
  sel_yrs = seq(2006,2018,2),
  save_flag=F)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot prevalence in CoB for given years

fcn_plot_cob_preval_dyn(
  list_par=l_params,
  list_single_run=l_singlerun_params,
  save_flag=F)

########################## ########################## ##########################
# BARPLOT of TSE/AGE, fill by latent type

local({
  k_var=c("age","n_tse")[2]
  save_flag=F
  
  fcn_plot_tsince_age_Ltype(
    list_singlerun_params = l_singlerun_params,
    sel_var=k_var,
    n_show_age=8,
    yr_steps = 2,  
    l_ets_data = l_params$data$l_ets_plot_multi_cntr,
    cntr_names = names(l_params$cntr_spec),
    plot_opts = list(
          point_alpha_val=1/4,
          standard_theme=l_params$joint$standard_theme,
          point_size=1,
          int_size=1/3) )
  
  if (save_flag) {
    paste0( l_singlerun_params$full_path,
      k_var,"_L_type.pdf",collapse="") %>% 
      ggsave(width=44,height=22,units="cm")
  }
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# prevalences for immigr flows -------------------

local({
  save_flag = F
  # plot_sel options:
  # "static_age_by_compt"  : age distribution at fixed year(s), one facet per compartment (S/Ls/Lf/...)
  # "dyn_agegroups_1compt" : time series for one selected compartment, faceted by 10-yr age brackets
  # "dyn_allcompt_selage"  : time series for all compartments, faceted by selected ages (every 6 yr)
  plot_sel  = c("static_age_by_compt", "dyn_agegroups_1compt", "dyn_allcompt_selage")[3]
  sel_yr_static_plot <- 2006:2018
  
  for (k_x in 1:1) {
    x_sel=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[k_x]
    
    tic()
    l_singlerun_params$l_incid_age_tfrom_imm$l_sol <- fcn_single_run_joint_alg_dde_model(
      sel_eth = x_sel,
      fit_params = l_singlerun_params[l_params$joint$all_adj_params],
      joint_pars = l_params$joint,
      list_cntr_spec_pars = l_params$cntr_spec)
    toc()
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    # static age distribution of prevalence, faceted by compartments (S, Ls, Lf...)
    if ("static_age_by_compt" %in% plot_sel) {
      p_allvar <- lapply(1:5, function(x) {
        splits <- fcn_split_matrix_vert(
                      mat=l_singlerun_params$l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol,
                      n_split=5)
        (splits[[x]]/Reduce("+", splits)) %>% data.frame() %>%
          mutate(varname=l_params$joint$var_types[[x]],year=1950:2020)} ) %>%
        bind_rows() %>%
        filter(year %in% sel_yr_static_plot) %>%
        pivot_longer(!c(year,varname),names_to = "age") %>%
        mutate(age=as.numeric(gsub("X","",age)),
          varname=factor(varname,levels=l_params$joint$var_types)) %>%
        ggplot(aes(x=age,y=value*100,group=year,color=year)) + 
          facet_wrap(~varname,scales="free_y") +
          geom_line(alpha=1/2) + # geom_point() +
          scale_y_continuous(limits = function(x) c(0, max(max(x), 25))) +
          labs(x="age group",y="%") + theme_bw()
      print(p_allvar)
      if (save_flag) { }
    }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    # dynamics (x=years) for a selected compartment, faceted by 10-yr age brackets,
    # within each bracket the 2-yr groups are separate lines
    if ("dyn_agegroups_1compt" %in% plot_sel) {
      l_singlerun_params$l_plot_preval <- list(
        "plot_type"=c("stat","dyn")[2],
        "var_name"=c("Ls","Lf","I")[2],
        "y_scale"=c("fixed","free_y")[1],
        "statplot_sel_year"=2020-(l_params$joint$sim_end_yr-
            nrow(l_singlerun_params$l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol)),
        "min_year"=2000,
        "val_abline"=20)
      p_preval <- fcn_CoB_prevalence_plot(
        list_joint_fit_captions=l_singlerun_params$l_joint_fit_captions,
        joint_sol=l_singlerun_params$l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol,
        plot_params=l_singlerun_params$l_plot_preval,
        joint_params=l_params$joint)
      print(p_preval)
      if (save_flag) {
        with(l_singlerun_params, paste0(full_path,"preval/",
          l_plot_preval$var_name,"_preval_",
          l_plot_preval$plot_type, "_",
          l_joint_fit_captions$x_sel,
          ".pdf",collapse="")) %>%
          ggsave(width=44,height=22,units="cm")
      }
    }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    # dynamics for all compartments, at selected ages (every 6 yr), faceted by age
    if ("dyn_allcompt_selage" %in% plot_sel) {
      p_dyn <- with(list(df_age_prev_lin=fcn_calc_agespec_prev_comp_model(
        df_input=l_singlerun_params$l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol,
        n_comp=length(l_params$joint$var_types),
        n_age=l_params$joint$n_age)), 
        do.call(rbind,
          with(l_params$joint, lapply(1:5, 
            function(x) df_age_prev_lin[,(x-1)*n_age+(1:n_age)] %>%
              as.data.frame() %>% 
              mutate(time=1950:2020,
                var=l_params$joint$var_types[x]) ))) %>%
            pivot_longer(!c(time,var),names_to = "agegr") %>% 
            mutate(agegr=as.numeric(gsub("V","",agegr))) %>%
            filter(agegr %% 3==0 & !var %in% "I") %>%
            mutate(agegr=agegr*l_params$joint$d_age) %>%
          ggplot(aes(x=time,y=100*value,group=var,colour=var)) + 
          facet_wrap(~paste0("age=",agegr,"yr")) +
          geom_line(linewidth=3/4) + ylab("% popul") +
          ggtitle(x_sel) +
          theme_bw() + l_params$joint$standard_theme )
      print(p_dyn)
      if (save_flag) {
        with(l_singlerun_params, paste0(full_path, 
          "preval/dyn_preval_",l_joint_fit_captions$x_sel,
          ".pdf",collapse="")) %>%
          ggsave(width=44,height=22,units="cm")
      }
    }
    
  } # end of forloop
}) # end of local

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# comparison of uk-foi vs NO uk-foi cases

# run with and without FoI in the UK
# if (F) {
l_singlerun_params$l_comp <- fcn_simul_comp_uk_foi(
                                joint_pars=l_params$joint, 
                                list_cntr_spec=l_params$cntr_spec,
                                list_single_run=l_singlerun_params)
# }


# PLOT age/TSE distribution by YEAR, 
# w/ vs w/o UK infections

local({
  sel_var=c("n_tse","age")[1]
  sel_yrs <- seq(2006,2018,2)
  save_flag=F
  
  p <- with(l_singlerun_params,
    lapply(1:length(l_comp), function(n_list_comp) 
      lapply(1:length(l_comp[[n_list_comp]]), # l_incid_age_tfrom_imm
        function(n_df) 
          data.frame(l_comp[[n_list_comp]][[n_df]]$result,
            ethn=names(l_comp[[n_list_comp]])[n_df], # $l_incid_age_tfrom_imm
            fit_type=names(l_comp)[n_list_comp]) )  %>% 
        bind_rows() %>%
        filter(year %in% sel_yrs) %>% # 
        group_by(ethn,year,!!sym(sel_var),fit_type) %>% # age
        summarise(value=sum(value)) %>%
        mutate(ethn=fcn_shorten_geogr_names(ethn) )  ) ) %>%
    bind_rows() %>%
    mutate(fit_type=gsub("no_","no ",
      gsub("uk_foi","UK infections",fit_type))) %>%
    ggplot(aes(x=get(sel_var),y=value)) + 
    facet_grid(ethn~year,scales="free_y") + # 
    geom_line(aes(group=fit_type,color=fit_type),linewidth=1) + 
    geom_point(data=fcn_ets_reshape_plot(
      sel_plot_var=sel_var,
      list_ets_plot=l_params$data$l_ets_plot_multi_cntr,
      joint_pars=l_params$joint) %>%
        mutate(ethn=fcn_shorten_geogr_names(gsub("\n|-","_",ethn))) %>%
        filter(year %in% sel_yrs),
      color="black",alpha=1/2) +
    xlab(ifelse(grepl("age",sel_var),sel_var,"t-since-entry")) + ylab("# cases") + 
    labs(caption = l_singlerun_params$fit_par_caption ) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top",legend.title=element_blank())
  if (grepl("age",sel_var)) { p <- p + scale_x_discrete(breaks=show_every_nth(n=6))}
  p
  # SAVE
  if (save_flag) {
    with(l_singlerun_params, 
      paste0(full_path, "foi_comp/n_case_by_",sel_var,"_fit_comp.pdf",collapse="")) %>%
      ggsave(width=36,height=20,units="cm") }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### 
# plot UK-acquired vs imported-progressed cases
# by TSE and age (x-axis) all years on ONE panel

local({
  # sel_var_plot_x=c("age","n_tse")[2]
  sel_var_plot_y=c("prop","n_inf")[2]
  save_flag=F
  
  df_plot <- lapply(c("age","n_tse"), function(sel_var)
    with(l_singlerun_params, lapply(1:length(l_comp), function(n_list_comp)
      lapply(1:length(l_comp[[n_list_comp]]), # $l_incid_age_tfrom_imm
        function(n_df) data.frame(
          l_singlerun_params$l_comp[[n_list_comp]][[n_df]]$result, # $l_incid_age_tfrom_imm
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
    filter(grepl(ifelse(grepl("prop",sel_var_plot_y),
              "prop_uk","inf"),y_var))  %>%
    mutate(y_var=gsub("value_uk_inf","UK-acquired",
            gsub("value_imp_inf","imported",y_var))) %>%
    ggplot(aes(x=x_value,y=y_value*ifelse(grepl("prop",sel_var_plot_y),100,1),
      group=interaction(x_var,y_var,year),
      color=x_var,alpha=year,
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
    with(l_singlerun_params, 
      paste0(full_path, "foi_comp/",
        ifelse(grepl("prop",sel_var_plot_y),"prop_uk","n_uk_"),
        "inf_by_age_TSE.pdf",collapse="")) %>%
      ggsave(width=36,height=24,units="cm") }
  p
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Prop UK-acquired out of ALL cases, by year

local({
  # sel_var_y=c("value_tot","value_imp_inf")[1]
  save_flag <- c(csv=F,plot=F)
  # all cases or only TSE < 5, 10..
  
  df_prop <- lapply(c(5,10,30,70), function(x_tse)
    lapply(names(l_singlerun_params$l_comp$uk_foi), function(x)
      with(list(uk_foi=(l_singlerun_params$l_comp$uk_foi[[x]]$result %>%
          group_by(year) %>%
          summarise(value=sum(value[n_tse<=x_tse])))$value, 
        no_uk_foi=(l_singlerun_params$l_comp$no_uk_foi[[x]]$result %>%
            group_by(year) %>%
            summarise(value=sum(value[n_tse<=x_tse])))$value),
        data.frame(ethn=fcn_shorten_geogr_names(x),
          year=1950:2020,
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
    ggplot(aes(x=year,y=prop_uk_acq,group = n_tse,color=factor(n_tse))) + 
    facet_wrap(~ethn) + 
    geom_line(linewidth=1) + geom_point(shape=21,alpha=1/2,size=2) +
    scale_x_continuous(breaks=2006:2018) + 
    scale_y_continuous(limits=c(0,NA)) +
    labs(color="") + # scale_y_log10() +
    # ggtitle("proportion of UK-acquired (of total)") +
    xlab("") + ylab("proportion of UK-acquired cases") + # ratio/
    labs(caption = l_singlerun_params$fit_par_caption ) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position="top")
  # SAVE
  if (save_flag[["plot"]]) {
    with(l_singlerun_params, 
      paste0(full_path,"foi_comp/","uk_inf_prop_tot.pdf",collapse="")) %>%
      ggsave(width=44,height=22,units="cm") }
  
  # with(l_params$joint,
  #     paste0(fcn_print_hier_list(
  #           l_singlerun_params[fit_param_names]),
  #     ifelse(backgr_emig$truthval,
  #       paste0("STemScaleBy",backgr_emig$scale_value,
  #         "from",min(backgr_emig$year)),"")))
  
  # SAVE csv
  # by ethnicity
  if (save_flag[["csv"]]) {
    write_csv(df_prop %>% 
        mutate(uk_inf=round(uk_inf),
          uk_imp=round(uk_imp)),
      file=paste0(l_singlerun_params$full_path,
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
      file=paste0(l_singlerun_params$full_path,
        "uk_nonuk_case_prop_aggreg.csv"))
  }
  
  p
  
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT LLH diff by year-eth, TSE on x-axis

local({
  save_flag=F; plot_flag=T; flag_diff_plot=T
  sel_var <- c("n_tse","age")[2]
  
  df_llh <- left_join(
    with(l_singlerun_params, 
      lapply(1:length(l_comp), function(n_list_comp) 
        lapply(1:length(l_comp[[n_list_comp]]),
          function(n_df) 
            data.frame(l_comp[[n_list_comp]][[n_df]]$result,
              ethn=names(l_comp[[n_list_comp]])[n_df],
              fit_type=names(l_comp)[n_list_comp]) %>% 
            filter(year %in% 2006:2018) ) %>%
          bind_rows() ) ) %>% bind_rows() %>%
      group_by(year,n_tse,age,ethn,fit_type) %>%
      summarise(value=sum(value)) %>% 
      mutate(fit_type=gsub("no_","no ",
        gsub("uk_foi","UK infections",fit_type)) ),
    ### join with
    lapply(names(l_params$data$l_ets_plot_multi_cntr), function(sel_eth)
      l_params$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
        mutate( # n_tse_aggr=ifelse(n_tse>=65,65,n_tse),
          ethn=sel_eth) %>%
        group_by(ethn,year,n_tse,age) %>%
        summarise(value=ifelse(all(is.na(value)),NA,sum(value,na.rm=T))) ) %>%
      bind_rows() %>% rename(data=value) ) %>%
    mutate(LLH=dpois(x=data,lambda=value,log=T)) %>%
    group_by(ethn,year,!!sym(sel_var),fit_type) %>% # 
    summarise(LLH=ifelse(all(is.na(LLH)),NA,sum(LLH,na.rm=T)))
  
  df_llh_text <- df_llh %>%
    group_by(ethn,year,fit_type) %>%
    summarise(sum_LLH=sum(LLH,na.rm=T),
      max_val=min(LLH,na.rm = T)) %>%
    group_by(ethn,year,fit_type) %>%
    mutate(max_val=ifelse(grepl("no",fit_type),0,0.9)*max_val,
      x_val=ifelse(grepl("no",fit_type),15,35)) %>%
    mutate(ethn=fcn_shorten_geogr_names(ethn))
  
  if (flag_diff_plot) {
    df_llh <- df_llh %>% 
      group_by(year,ethn,!!sym(sel_var)) %>% 
      summarise(diff_llh=LLH[!grepl("no",fit_type)]-LLH[grepl("no",fit_type)],
        better_fit=ifelse(diff_llh>0,"with inf","no inf")) %>%
      mutate(ethn=fcn_shorten_geogr_names(ethn))
    df_llh_text <- df_llh_text %>% group_by(year,ethn) %>% 
      summarise(diff_llh=sum_LLH[!grepl("no",fit_type)]-sum_LLH[grepl("no",fit_type)],
        better_fit=ifelse(diff_llh>0,"with inf","no inf"),
        llh_text=paste0(round(sum_LLH[!grepl("no",fit_type)]),
          ifelse(diff_llh>0," > "," < "),
          round(sum_LLH[grepl("no",fit_type)]) ))
  }
  
  # plot
  if (plot_flag) {
    p <- df_llh %>%
      ggplot(aes(x=get(sel_var),y=LLH)) +
      facet_grid(ethn~year,scales="free_y") +
      geom_line(aes(group=fit_type,color=fit_type),linewidth=1) +
      geom_text(data=df_llh_text,
        show.legend=F,size=4.5,
        aes(x=x_val,y=max_val,label=round(sum_LLH),color=fit_type)) +
      scale_color_manual(values = c("blue","darkorange")) +
      xlab(sel_var) + ylab("logLLH") +
      theme_bw() + l_params$joint$standard_theme +
      theme(legend.title=element_blank(),legend.position="top")
    
    if (flag_diff_plot) {
      p <- df_llh %>%
        ggplot(aes(x=get(sel_var),y=diff_llh)) +
        facet_grid(ethn~year) +
        geom_col(aes(fill=better_fit),linewidth=1/5,color="black",alpha=1/2) +
        geom_text(data=df_llh_text, show.legend=F,size=4.5,
          aes(x=ifelse(grepl("age",sel_var),"[36,38)",15),y=-30,
            label=llh_text,color=better_fit)) + # 
        scale_fill_manual(values=c("blue","darkorange")) +
        scale_color_manual(values=c("blue","darkorange")) +
        xlab(sel_var) + ylab("diff. logLLH (inf-no inf)") +
        theme_bw() + l_params$joint$standard_theme +
        theme(legend.title=element_blank(),legend.position="top")
      if (grepl("age",sel_var)) {
        p <- p + scale_x_discrete(breaks=show_every_nth(n=8))
      }
      
    }
    
    # SAVE
    if (save_flag) {
      with(l_singlerun_params, paste0(full_path,
        "foi_comp/LLH_",ifelse(flag_diff_plot,"diff",""),
        "year_",sel_var,".pdf",collapse="")) %>%
        ggsave(width=44,height=22,units="cm") }
    p
  }
  
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot model vs data by year-TSE, age on x-axis

local({
  save_flag=plot_flag=T
  sel_eth=names(l_singlerun_params$l_incid_age_tfrom_imm)[1]
  sel_yrs=c(2006,2010,2012,2014:2018)
  sel_tse=c(1:13)
  
  df_ets_plot <- l_params$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
    mutate(n_tse_aggr=ifelse(n_tse>=65,65,n_tse)) %>%
    group_by(year,n_tse_aggr,age) %>%
    summarise(value=ifelse(all(is.na(value)),NA,sum(value,na.rm=T))) %>%
    filter(year %in% sel_yrs & n_tse_aggr %in% sel_tse)
  
  df_model_out <- with(l_singlerun_params, lapply(1:length(l_comp), function(n_list_comp) 
    lapply(1:length(l_comp[[n_list_comp]]),
      function(n_df) 
        data.frame(l_comp[[n_list_comp]][[n_df]]$result,
          ethn=names(l_comp[[n_list_comp]])[n_df],
          fit_type=names(l_comp)[n_list_comp]) %>% 
        filter(year %in% 2006:2018) ) %>%
      bind_rows() ) ) %>% bind_rows() %>%
    group_by(year,n_tse,age,ethn,fit_type) %>%
    summarise(value=sum(value)) %>% 
    mutate(fit_type=gsub("no_","no ",gsub("uk_foi","UK infections",fit_type)),
      n_tse_aggr=ifelse(n_tse>=65,65,n_tse)) %>%
    group_by(year,n_tse_aggr,age,ethn,fit_type) %>%
    summarise(value=ifelse(all(is.na(value)),NA,sum(value,na.rm=T))) %>%
    filter(grepl(sel_eth,ethn) & 
        year %in% sel_yrs & n_tse_aggr %in% sel_tse )
  
  df_llh <- left_join(
    df_model_out,
    df_ets_plot %>% rename(data=value)) %>%
    mutate(LLH=dpois(x=data,lambda=value,log=T)) %>%
    group_by(ethn,year,n_tse_aggr,fit_type) %>% # 
    summarise(LLH=ifelse(all(is.na(LLH)),NA,sum(LLH,na.rm=T)),
      min_val=min(value), max_val=max(c(data,value),na.rm = T)) %>%
    group_by(ethn,n_tse_aggr) %>%
    mutate(min_val=min(min_val)+2, max_val=0.9*max(max_val),
      x_val=ifelse(grepl("no",fit_type),unique(df_ets_plot$age)[2],
        unique(df_ets_plot$age)[5]),
      y_val=ifelse(grepl("no",fit_type),min_val,max_val))
  # 
  print(head(df_llh))
  
  # plot
  if (plot_flag) {
    p <- df_model_out %>%
      ggplot(aes(x=age,y=value)) +
      geom_line(aes(group=fit_type,color=fit_type),linewidth=1) + # 
      geom_point(data=df_ets_plot,alpha=1/2,size=2) +
      geom_point(data=df_ets_plot %>% mutate(value=10),color=NA) +
      geom_text(data=df_llh,show.legend=F,size=5,
        aes(x=x_val,y=max_val,label=round(LLH),color=fit_type)) +
      facet_grid(n_tse_aggr~year,scales="free_y") +
      scale_x_discrete(breaks=show_every_nth(n=3)) +
      scale_color_manual(values = c("blue","darkorange")) +
      xlab("") + ylab(paste0(sel_eth,": number of cases")) +
      theme_bw() + l_params$joint$standard_theme +
      theme(legend.title=element_blank(),legend.position="top")
    
    # SAVE
    if (save_flag) {
      with(l_singlerun_params, paste0(full_path,
        "foi_comp/n_case_year_TSE_",sel_eth,".pdf",collapse="")) %>%
        ggsave(width=44,height=33,units="cm") }
    p
  }
  
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# AGGREG across TSE, show age

left_join(lapply(1:length(l_comp), 
  function(n_list_comp) 
    lapply(1:length(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm),
      function(n_df) 
        data.frame(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm[[n_df]]$result,
          ethn=names(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm)[n_df],
          fit_type=names(l_comp)[n_list_comp]) %>% 
        filter(year %in% 2006:2018) ) %>%
    bind_rows() ) %>% bind_rows() %>%
    group_by(year,n_tse,age,ethn,fit_type) %>%
    summarise(value=sum(value)) %>% 
    filter(year %in% 2006:2018), # grepl(sel_eth,ethn) & 
  lapply(names(l_params$data$l_ets_plot_multi_cntr), function(x) 
    l_params$data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
      mutate(ethn=x)) %>% bind_rows() %>%
    rename(data=value)) %>%
  mutate(LLH=dpois(x=data,lambda=value,log=T)) %>%
  group_by(year,age,ethn,fit_type) %>%
  summarise(LLH=sum(LLH,na.rm=T)) %>%
  ggplot(aes(x=age,y=LLH,color=fit_type,group=fit_type)) +
  geom_point(alpha=2/3) + # size=1.5,
  geom_line() +
  facet_grid(ethn~year,scales="free_y") + 
  theme_bw() + l_params$joint$standard_theme +
  xlab("") + ggtitle("by AGE") +
  theme(legend.title=element_blank(),legend.position="top",
    axis.text.x=element_text(angle=90,size=9),
    axis.text.y=element_text(size=9)) +
  scale_x_discrete(breaks=show_every_nth(n=3)) # +
# scale_y_continuous(limits = c(0,NA))
# SAVE
with(l_singlerun_params,
  paste0(full_path, "foi_comp/LLH_age_year_aggreg.png",collapse="")) %>%
  ggsave(width=44,height=25,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot fit for ONE ETHNIC group (in UK)
fcn_plot_single_ethn_fit_tsince_age(
  df_incid=l_singlerun_params$l_incid_age_tfrom_imm$l_sol,
  l_ets=l_params$data$l_ets_plot_multi_cntr,
  sel_eth_group="India",
  var_plot=c("n_tse","age")[1], 
  log_flag_val=T, 
  default_params = l_params$joint,
  fit_params = l_singlerun_params[l_params$joint$fit_param_names])

# SAVE
if (F) {
  with(l_singlerun_params,
    paste0(full_path, l_joint_fit_captions$x_sel,"_fit.png",collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# RETIRED FUNCTIONS

# # assign fitting params manually
# l_singlerun_params <- fcn_add_caption_l_fit_param(
#     list_pars = l_params,
#     list_fit_param = create_named_param_list(
#       single_val_pars = # with(l_params$joint$fixed_param_vals)
#       c(0.6,0.14, # "p_F", "sigma_F",
#         1e-4, 0.11, # "slowprogr_baseval", "slow_progr_expdep"
#         0.5, 0,  # k_recov (recovery rate from active TB), k_TB_death
#         c(0.19,0.2,0.1,0.13) # exponential coeffs for FoI_CoB
#         ) , 
#       # par_names = l_params$joint$all_adj_params,
#       cntr_names=names(l_params$cntr_spec) 
#       )
#   )


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # # plot total numbers in ETS vs model, split by latent type

# fcn_plot_all_eth_ets_model_yearly_total(
#   list_model_incid = l_singlerun_params$l_incid_age_tfrom_imm,
#   y_text_adj = 0.1,
#   list_ets = l_params$data$l_ets_plot_multi_cntr, # l_ets_truncated
#   fit_params = l_singlerun_params, joint_params=l_params$joint,
#   list_cntr_spec_params=l_params$cntr_spec)
# # # SAVE
# # if (F) {
# #   paste0( l_singlerun_params$full_path,
# #            "all_eth_totals_fit_Ltypes.png",collapse="") %>% 
# #     ggsave(width=44,height=22,units="cm")
# # }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # plot LLH
# local({
#   
#   save_flag=F
# for (sel_eth in names(l_singlerun_params$l_incid_age_tfrom_imm)[1]) {
#   
# # sel_eth <- names(l_singlerun_params$l_incid_age_tfrom_imm)[1]
# p <- left_join(lapply(1:length(l_comp), function(n_list_comp) 
#               lapply(1:length(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm),
#          function(n_df) 
#            data.frame(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm[[n_df]]$result,
#                       ethn=names(l_comp[[n_list_comp]]$l_incid_age_tfrom_imm)[n_df],
#                       fit_type=names(l_comp)[n_list_comp]) %>% 
#                   filter(year %in% 2006:2018) ) %>%
#     bind_rows() ) %>% bind_rows() %>%
#   group_by(year,n_tse,age,ethn,fit_type) %>%
#   summarise(value=sum(value)) %>% 
#   filter(grepl(sel_eth,ethn) & year %in% 2006:2018),
#   l_params$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
#   rename(data=value)) %>%
#   mutate(LLH=dpois(x=data,lambda=value,log=T)) %>%
#   group_by(year,n_tse,age,ethn) %>%
#   summarise(better_LLH=ifelse(LLH[grepl("no_uk",fit_type)]>=LLH[!grepl("no_uk",fit_type)],
#                               "no_uk_foi","uk_foi"),
#             diff_LLH=max(LLH)-min(LLH)) %>%
# ggplot(aes(x=age,y=diff_LLH)) +
#   geom_point(aes(color=better_LLH),size=1.5,alpha=2/3) +
#   facet_grid(n_tse~year,scales="free_y") + 
#   theme_bw() + l_params$joint$standard_theme +
#   xlab("") + ggtitle(sel_eth) +
#   theme(legend.title=element_blank(),legend.position="top",
#     axis.text.x=element_text(angle=90,size=9),
#     axis.text.y=element_text(size=9)) +
#   scale_x_discrete(breaks=show_every_nth(n=3)) +
#   scale_y_continuous(limits = c(0,NA))
# #
# p
# # SAVE
# if (save_flag) {
# with(l_singlerun_params, 
#   paste0(full_path, "foi_comp/diff_LLH_year_TSE_",sel_eth,".png",collapse="")) %>%
#     ggsave(width=44,height=33,units="cm") }
# }
#   p
# })

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# LLH, aggregate
# 
# with(l_singlerun_params,
# left_join(lapply(1:length(l_comp), function(n_list_comp) 
#               lapply(1:length(l_comp[[n_list_comp]]),
#          function(n_df) 
#            data.frame(l_comp[[n_list_comp]][[n_df]]$result,
#                       ethn=names(l_comp[[n_list_comp]])[n_df],
#                       fit_type=names(l_comp)[n_list_comp]) %>% 
#                   filter(year %in% 2006:2018) ) %>%
#     bind_rows() ) %>% bind_rows() %>%
#   group_by(year,n_tse,age,ethn,fit_type) %>%
#   summarise(value=sum(value)) %>% 
#   filter(year %in% 2006:2018) , # grepl(sel_eth,ethn) & 
#   lapply(names(l_params$data$l_ets_plot_multi_cntr), function(x) 
#     l_params$data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
#       mutate(ethn=x)) %>% bind_rows() %>%
#   rename(data=value) ) ) %>%
#   mutate(LLH=dpois(x=data,lambda=value,log=T)) %>%
#   group_by(year,n_tse,ethn,fit_type) %>%
#   summarise(LLH=sum(LLH,na.rm=T)) %>%
#   mutate(fit_type=gsub("no_","no ",gsub("uk_foi","UK infections",fit_type))) %>% 
#   mutate(n_tse=ifelse(n_tse>=60,60,n_tse),
#         n_tse=ifelse(n_tse<=15,15,n_tse)) %>%
#   group_by(year,n_tse,ethn,fit_type) %>%
#   summarise(LLH=sum(LLH,na.rm=T)) %>%
#   mutate(ethn=fcn_shorten_geogr_names(ethn)) %>%
# ggplot(aes(x=year,y=LLH,color=fit_type,group=fit_type)) +
#   geom_point(alpha=2/3) + # size=1.5,
#   geom_line() +
#   facet_grid(ethn~n_tse,scales="free_y") + 
#   theme_bw() + l_params$joint$standard_theme +
#   xlab("") + ylab("log-LLH") +
#   theme(# axis.text.y=element_text(size=9),
#      # axis.text.x=element_text(angle=90,size=9),
#     legend.title=element_blank(),legend.position="top")
# scale_x_discrete(breaks=show_every_nth(n=3)) +
# scale_y_continuous(limits = c(0,NA))
# SAVE
# with(l_singlerun_params, 
#   paste0(full_path, "foi_comp/LLH_year_TSE_aggreg.pdf",collapse="")) %>%
#     ggsave(width=36,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# demographics: entire immigr population age struct

# l_singlerun_params$df_tot_pop <- fcn_calc_plot_age_distr_census(
#   list_single_run = l_singlerun_params,
#   list_pars=l_params,
#   l_ONS_data = l_params$data$l_ONS_data,
#   plot_flag=T)

 # paste0("output/inflow_progr_immigr/manual_fits/demogr/pop_age_distr_",
 #        gsub("=","",gsub("\n|\n |: ",",",
 #          l_singlerun_params$fit_par_caption)),".pdf") %>%
 #    ggsave(width=44,height=22,units="cm")



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # single calc using `run_joint_alg_dde_model()`
# 
# # x_sel <- names(l_params$cntr_spec)[4]
# 
# ll_params = list(
#     # universal params
#     t_step_uk=l_params$joint$t_step_uk,
#     t_step_CoB=l_params$joint$t_step_CoB,
#     CoB_model_type=l_params$joint$CoB_model_type,
#     n_dim=l_params$joint$n_dim,
#     d_age=l_params$joint$d_age,
#     n_age=l_params$joint$n_age,
#     k_TB_death=l_params$joint$k_TB_death,
#     sim_start_yr=l_params$joint$sim_start_yr,
#     sim_end_yr=l_params$joint$sim_end_yr,
#     agestr_data_start_yr=l_params$joint$agestr_data_start_yr,
#     data_start_year=l_params$joint$data_start_year,
#     # country-INDEPENDENT fitting params
#     k_recov=l_singlerun_params$k_recov,
#     p_F=l_singlerun_params$p_F,
#     sigma_S=fcn_create_progr_vect_matr(l_params=l_singlerun_params,
#                      default_params=l_params$joint)$sigma_S_vals,
#     sigma_F=l_singlerun_params$sigma_F,
#     # country-SPECIFIC fitting (FOI) params
#     foi_cob=l_singlerun_params$foi_cob[[x_sel]],
#     # country-specific demogr/FOI params
#     scaling_fact_initguess=l_params$joint$scaling_fact_initguess,
#     pop_struct_1975=l_params$cntr_spec[[x_sel]]$CoB_pop_dyn[
#       with(l_params$joint,data_start_year-sim_start_yr)+1,],
#     contact_matr=l_params$cntr_spec[[
#       x_sel]]$cont_matr, 
#     m_CoB_deaths_by_age=l_params$cntr_spec[[
#       x_sel]]$m_CoB_deaths_by_age,
#     ann_births_from1950=l_params$cntr_spec[[
#       x_sel]]$ann_births,
#     # parameters for domestic (UK) pop
#     m_inflow_total_volumes=l_params$cntr_spec[[
#       x_sel]]$m_inflow_total_volumes )
# # sparse matrices
# ll_params$K_sum_fast <- Matrix(fcn_create_progr_vect_matr(l_params = l_singlerun_params,
#                       default_params=l_params$joint)$K_progr_fast + 
#                        l_params$joint$K_age + 
#                        l_params$cntr_spec[[
#                           x_sel]]$K_emigr + 
#                        l_params$cntr_spec[[
#                           x_sel]]$K_death ,sparse=T)
# ll_params$K_sum_slow <- Matrix(fcn_create_progr_vect_matr(
#                        l_params = l_singlerun_params,
#                         default_params=l_params$joint)$K_progr_slow + 
#                         l_params$joint$K_age + 
#           l_params$cntr_spec[[x_sel]]$K_emigr + 
#           l_params$cntr_spec[[x_sel]]$K_death ,sparse=T)
# # RUN
# # x_sel
# tic(); xx=run_joint_alg_dde_model(l_pop_params = ll_params); toc()
# xx$m_Ls_preval <- with(l_params$joint, t(as.data.frame(lapply(1:nrow(xx$df_dom),
#               function(n_r) unlist(lapply(1:n_age, 
#               function(x) sum(xx$df_dom[n_r,((1:(max_t/d_age))-1)*n_age+x])))))))
# rownames(xx$m_Ls_preval) <- c()
# # plot Ls PREVALENT cases
# plot((1:46)+1975,xx$m_Ls_preval[,1],ylim = c(0,range(xx$m_Ls_preval)[2]))
# lapply(1:ncol(xx$m_Ls_preval), function(x) lines((1:46)+1975,xx$m_Ls_preval[,x]))
# 
# # vs data
# l_params$data$l_ets_plot_multi_cntr$Sub_Saharan_Africa$matr_ets %>% 
#   pivot_longer(!c(year,n_t_since_imm)) %>% 
#   group_by(year,name) %>% summarise(value=sum(value,na.rm =T)) %>%
#   pivot_wider(names_from = name) %>% relocate(`85+`,.after = last_col())

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# total_immigr inflow
# if (F) {
#   fcn_plot_immigr_totals(joint_pars = l_params$joint,
#                          min_plot_year=1980,
#                           l_cntr_spec_pars=l_params$cntr_spec,
#                          flag_plot_return=T) # ,min_plot_year = 1980
# }
# 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot CoB dynamics (absolute numbers [millions])

data.frame(l_singlerun_params$l_incid_age_tfrom_imm$l_sol$CoB_dyn_sol) %>% 
  setNames(c(unlist(lapply(c("S","L_s","L_f","I","R"), 
    function(x) paste0(x,1:l_params$joint$n_age))))) %>%
  mutate(time=with(l_params$joint,data_start_year:sim_end_yr)) %>%
  pivot_longer(!time) %>%
  filter(grepl("L|I",name)) %>%
  mutate(age=as.numeric(gsub("[^0-9]","",name)),
    name=gsub("[^a-zA-Z]","",name)) %>% # filter(time > 1950) %>%
  ggplot(aes(x=time,y=value/1e6,group=age,color=age*2.5)) +
  facet_wrap(~name,scales="free_y") + labs(color="age") + 
  scale_y_continuous(expand=expansion(mult=0.01)) +
  ylab("million ppl") + geom_line(alpha=1/2) + theme_bw()
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/manual_fits/foi_",
    l_singlerun_params$foi_opt,"/",l_singlerun_params$l_joint_fit_captions$par_names,
    "/",x_sel,"_CoB_dyn.png") %>% 
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT exponential fits for FOI estimates 
# (last 6 values are repetitions of end-7th value)

if (F) {
  bind_rows(l_foi_estimates$exp_fits$arrays) %>% 
    mutate(year=1950:2020,type="exp_fit") %>%
    pivot_longer(!c(year,type)) %>%
    ggplot(aes(x=year,y=value,)) + facet_wrap(~name,scales = "free_y") +
    geom_line() + 
    geom_point(data=bind_rows(l_foi_estimates$estims) %>% 
        mutate(year=1950:2020,type="estim") %>%
        pivot_longer(!c(year,type)),
      aes(x=year,y=value),alpha=1/2) + 
    geom_line(data=bind_rows(l_foi_estimates$estims) %>% 
        mutate(year=1950:2020,type="estim") %>%
        pivot_longer(!c(year,type)),
      aes(x=year,y=value),alpha=1/2) +
    xlab("") + ylab("FOI") +
    theme_bw() + l_params$joint$standard_theme
  if (F) {
    ggsave(filename="output/inflow_progr_immigr/mcmc/joint_fits/FOI_exp_fits.png",
      width=44,height=22,units="cm")
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# l_params$joint[l_params$joint$fit_params] <- list(p_F=0.4,
#                                         sigma_F=1/3,
#                                         slowprogr_baseval=5/1e4,
#                                         slow_progr_expdep=0.12,
#                                         foi_cob=0.1, foi_exp_last_yrs=1)
#
# plot(1950:2020,l_foi_estimates$estims[[1]],xlab="",ylab="FOI",
#      col=c("black","red","blue","darkgreen")[1],ylim=c(0,0.033))
# lapply(2:length(l_foi_estimates$estims), function(x) 
#   lines(1950:2020,l_foi_estimates$estims[[x]],
#         col=c("black","red","blue","darkgreen")[x],type="b") )
# lapply(1:length(l_foi_estimates$exp_fits$arrays), function(x) 
#   lines(1950:2020,l_foi_estimates$exp_fits$arrays[[x]],
#         col=c("black","red","blue","darkgreen")[x]) )
#
# list(
#   c("India"=1,"Pakistan"=1,"Bangladesh"=1,"Sub_Saharan_Africa"=1),
#   l_foi_estimates$exp_fits$arrays,
#   l_foi_estimates$estims)[[1]]
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# interpolate inflow data
# interpolated_matrix <- with(l_params$cntr_spec$India, 
#                             matrix(NA, nrow=nrow(m_inflow_total_volumes)/l_params$joint$t_step_uk,
#                                        ncol=ncol(m_inflow_total_volumes)))
# 
# # Perform the interpolation for each column
# for (i in 1:nrow(l_params$cntr_spec$India$m_inflow_total_volumes)) {
#   interpolated_matrix[i/l_params$joint$t_step_uk+c(-1,0),] <- matrix(
#             rep(l_params$cntr_spec$India$m_inflow_total_volumes[i,],1/l_params$joint$t_step_uk),
#                   nrow=1/l_params$joint$t_step_uk)*l_params$joint$t_step_uk
# }
# 
# # check
# plot((1:nrow(interpolated_matrix))/2,rowSums(interpolated_matrix),type = "b")
# lines(rowSums(l_params$cntr_spec$India$m_inflow_total_volumes)/2,col="blue",type="p",cex=2)
# abline(v = 51)
#
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# from unstructured array
# if (F) {
#   input_array <- c(p_F=0.16,sigma_F=0.16,slowprogr_baseval=0.000189,
#                    slow_progr_expdep=0.121,k_recov=0.1,
#                    foi_cob.IND=0.123,foi_cob.PAK=0.144,foi_cob.BAN=0.199,foi_cob.SSA=0.353)
#   l_singlerun_params<-list(); names(l_singlerun_params) <- l_params$joint$fit_param_names
#   l_singlerun_params$foi_cob <- list()
#   l_singlerun_params$foi_cob[names(l_params$cntr_spec)] <- with(l_params$joint, 
#                     input_array[length(fit_param_names):(length(fit_param_names)+3)])
#   l_singlerun_params[with(l_params$joint,
#      fit_param_names[1:(length(fit_param_names)-1)])] <- with(l_params$joint,
#                     input_array[1:(length(fit_param_names)-1)])
# }
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # OR load from LatHypCube sampling ...
# 
# if (F) {
#   fcn_assign_single_paramvect_from_LHS(df_lhs = lhs_partable, sel_type = "max",
#                                        joint_params = l_params$joint,
#                                        cntr_name = names(l_params$cntr_spec))
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# remove cases with t_since_entr > n_t_since*5 yrs
# if (F) {
# l_ets_truncated <- fcn_trunc_ets_by_tsince_age(
#                       type="age",n_age=20,
#                       list_ets=l_params$data$l_ets_plot_multi_cntr)
# }

# age-dependent infectiousness
# if (!hasName(l_params$joint,"vect_infness")) {
# l_params$joint$vect_infness <- with(list(
#   xval=0:(l_params$joint$n_age-1), ymin=1/20,x_half=8,k=4), 
#   ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
# }

