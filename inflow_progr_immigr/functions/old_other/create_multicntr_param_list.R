# load functions
# if (!exists("parse_args")) { source("inflow_progr_immigr/functions/main_fcns.R") }
# package conflicts
# conflicted::conflict_prefer("select", "dplyr")
# conflicted::conflict_prefer("filter", "dplyr")
# conflicted::conflict_prefer("lag", "dplyr")

source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

if (create_params_from_scratch) {
l_cntr_spec_params <- list()
names_cntr_spec_params <- c("cont_matr",
                            "K_death",
                            "m_CoB_deaths_by_age",
                            "CoB_pop_dyn", # "CoB_pop_age_struct",
                            "ann_births_before_1950",
                            "ann_births_from_1950",
                            "m_inflow_total_volumes",
                            "baseline_emigr_aggr",
                            "immigr_agedistrib_aggr",
                            "K_emigr"   )

# PARAMETER LIST
  joint_CoB_UK_params <- list()
  joint_CoB_UK_params$max_agelim <- 90
    # this is when immigr inflows shld start in the model. we have data from 1975, but need
  # earlier inflows in the model
  # extra params
# before 1950 we have no death rates, 
# we use the rates to result in 1950 distribution
  joint_CoB_UK_params$CoB_pop_start_year <- 1881
  joint_CoB_UK_params$agestr_data_start_yr <- 1950
  joint_CoB_UK_params$sim_end_yr <- 2020
  joint_CoB_UK_params$imm_data_start_year <- 1975
  joint_CoB_UK_params$imm_flow_sim_start_yr <- 1950
  joint_CoB_UK_params$assumed_imm_flow <- list(
    India="same",
    Pakistan="same",
    Bangladesh="zero", # "grad_buildup"
    Sub_Saharan_Africa="zero")
  
  joint_CoB_UK_params$max_t_fromimmigr <- with(joint_CoB_UK_params,sim_end_yr-imm_flow_sim_start_yr)
  joint_CoB_UK_params$age_resol <- 2.5
  joint_CoB_UK_params$fitting_age_res <- 5
  joint_CoB_UK_params$n_init_infect <- 1e3
  # scale up to account for immigr from other countries?
  joint_CoB_UK_params$flag_imm_scaling=F
  joint_CoB_UK_params$scale_start_yr=ifelse(joint_CoB_UK_params$flag_imm_scaling,2000,NA)
  joint_CoB_UK_params$age_rep_struct <- c(6,rep(4,6),6)
  # years after immigration during which there is fast emigration
  joint_CoB_UK_params$fast_emigr_dur <- 7.5
  # before 2004 we have no data on how long ppl stayed, shld we assume the same as after
  # OR set a uniform value (across ages) manually
  joint_CoB_UK_params$fast_emigr_pre2004_manual <- T
  joint_CoB_UK_params$fast_emigr_pre2004_scalefact <- 1/5
  joint_CoB_UK_params$migr_journ_data_start_yr <- 2004
    
  joint_CoB_UK_params$LT_emigr <- 2 # if set to 2 -> no LT emigration
  # DDE (discrete model) parameters
  joint_CoB_UK_params$t_step_CoB=1/2
  joint_CoB_UK_params$CoB_model_type=c("ode","dde")[2]
  joint_CoB_UK_params$scaling_fact_initguess=c(1,1/2,1/5,1/4,1/3)
  joint_CoB_UK_params$foi_type <- c("const","exp")[1]
  
  source("inflow_progr_immigr/functions/load_foi_estims.R")
  
# loop through ethnic groups
for (sel_eth_group in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {

  joint_CoB_UK_params$sel_eth_group=sel_eth_group
  message(joint_CoB_UK_params$sel_eth_group)
  # source ETS/ONS data
  source("inflow_progr_immigr/functions/ets_data_ons_denoms.R") 
  # ets_input
  ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
  # mortality calculation
  # source("inflow_progr_immigr/functions/mortality_calc.R")
  joint_CoB_UK_params$death_rate_per_yr <- fcn_load_mort_rates(
    sel_eth = joint_CoB_UK_params$sel_eth_group,
    file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
    folder_path_surv_rates="data/mortality/")
  
  ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
  # load immigration data
  source("inflow_progr_immigr/functions/load_immigr_data.R")
  
  # params in country of origin
  source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
  
  joint_CoB_UK_params <- c(joint_CoB_UK_params,
      list(
      n_age=joint_CoB_UK_params$max_agelim/joint_CoB_UK_params$age_resol,
      d_age=joint_CoB_UK_params$age_resol,
      p_F=0.37,
      sigma_F=2/5, 
      slowprogr_baseval=1e-4, 
      slow_progr_expdep=0.12,
      foi_cob=7/100,
      k_recov=1/2, # recovery from TB
      k_TB_death=0,  # TB deaths
      foi_exp_last_yrs=1,
      vect_foi=l_foi_estimates[[joint_CoB_UK_params$sel_eth_group
      ]]/l_foi_estimates[[joint_CoB_UK_params$sel_eth_group]][1]
      )
    )

  
  # build the list
  source("inflow_progr_immigr/functions/construc_param_list.R")
  # load contact matrix for country of orig
  source("inflow_progr_immigr/functions/contact_matrix.R")
  # INCLUDE forcing functions in `params` list
  source("inflow_progr_immigr/functions/params_forcing_functions.R")
  # CoB population dynam
  source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")
  joint_CoB_UK_params[["CoB_init_cond"]]=with(joint_CoB_UK_params,
                            CoB_pop_dyn[nrow(CoB_pop_dyn)-(sim_end_yr-CoB_pop_start_year),])
  # time_step for UK model
  joint_CoB_UK_params$t_step_uk <- joint_CoB_UK_params$t_step_CoB
  
  for (k_multicntr_par in names_cntr_spec_params) {
    l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]] <- 
      joint_CoB_UK_params[names_cntr_spec_params]
  }
  
  l_cntr_spec_params[[joint_CoB_UK_params$sel_eth_group]]$assumed_imm_flow <- 
                      joint_CoB_UK_params$assumed_imm_flow[[joint_CoB_UK_params$sel_eth_group]]
  
} # end of loop through ethnic groups
rm(list = c("names_cntr_spec_params","sel_eth_group"))

### ### ### ### ### ### 

# load ETS data
l_ets_plot_multi_cntr <- list()
for (x in c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")) {
  l_ets_plot_multi_cntr[[x]] = fcn_df_ETS_plot(
    ETS_tsince_aggr = joint_CoB_UK_params$ETS_time_since_entry_aggr,
    sel_eth = x, 
    joint_params = joint_CoB_UK_params,
    age_resol_aggr=5)
}

# remove unused variables
for (xx in names(l_cntr_spec_params)) {
  l_cntr_spec_params[[xx]][c("CoB_pop_age_struct","death_rate_1950")] = NULL
}


# if algebr solver fails, ODE solver shld run for how many yrs?
joint_CoB_UK_params$t_max_ODE=200

# aggregate into main list
joint_CoB_UK_params$l_foi_estimates <- l_foi_estimates; 
joint_CoB_UK_params$l_foi_estimates$type <- if (!is.null(joint_CoB_UK_params$l_foi_estimates$const)) {
  joint_CoB_UK_params$l_foi_estimates$type <- "const"
}
rm(l_foi_estimates)
joint_CoB_UK_params$data_col_dict <- data_col_dict; rm(data_col_dict)
joint_CoB_UK_params$standard_theme <- standard_theme; rm(standard_theme)
# data lists
l_data <- list()
l_data$l_ets_plot_multi_cntr <- l_ets_plot_multi_cntr; rm(l_ets_plot_multi_cntr)
l_data$l_ONS_data <- l_ONS_data; rm(l_ONS_data)


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# imputed initial conditions in 1950

# should the initial conditions be used?
if (!exists("flag_init_cond")) {flag_init_cond=F}
if (!exists("flag_init_cond_corr")) {flag_init_cond_corr=F}
joint_CoB_UK_params$flag_init_cond=flag_init_cond
# should census data of 1981 be adjusted by subtracting 1975-1980 immigration
joint_CoB_UK_params$flag_init_cond_corr=flag_init_cond_corr

# initial conditions (in the UK - any initial immigrant population)
if (joint_CoB_UK_params$flag_init_cond) {
  l_data$l_ONS_data$init_cond_1975$cumul_imm_1975_1980 <- data.frame(CoB=names(l_cntr_spec_params),
                 tot_imm_1975_1980=unlist(lapply(names(l_cntr_spec_params), 
                 function(x) sum(rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes)[1:6]) )))
  
  # 
  l_data$l_ONS_data$init_cond_1975$census_1981_CoB_inferred_age_distr <- read_csv(
    "data/demogr_migration_data/ONS_demographics/1981census/1981_census_CoB_inferred_age_distr.csv")
  
  # split it into 2.5yr brackets
  # "Aged 0-4": 2 (brackets)
  # "Aged 5-15": 4
  # "Aged 16-29": 6
  # "Aged 30-44": 6                
  # "Aged 45 to pensionable age" -> 45-65 -> 8
  # "Pensionable age and over"  -> 65-90 -> 10
  
  l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim <- with(l_data$l_ONS_data$init_cond_1975,
                 left_join(census_1981_CoB_inferred_age_distr %>%
                 group_by(CoB) %>% 
                 mutate(prop=value/sum(value),
                 CoB=ifelse(grepl("Africa",CoB),"Sub_Saharan_Africa",CoB)),
                 cumul_imm_1975_1980 ) %>% ungroup() %>%
                 mutate(tot_imm_by_age=tot_imm_1975_1980*prop,
                 value_corr=value-tot_imm_by_age,
                 n_age_brs=case_when(grepl("Aged 0-4",age) ~ 2,
                 grepl("5-15",age) ~ 4,
                 grepl("16-29",age) ~ 6,
                 grepl("Aged 30-44",age) ~ 6,
                 grepl("45 to pensionable",age) ~ 8,
                 grepl("and over",age) ~ 10) ) )
  # distribute to age brackets
  
  if (joint_CoB_UK_params$flag_init_cond_corr) { 
    ll <- lapply(lapply(names(l_cntr_spec_params), function(x)
      list(val=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
                  filter(CoB %in% x) %>% mutate(age_br_val=value_corr/n_age_brs))$age_br_val,
           n_rep=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
                    filter(CoB %in% x) %>% mutate(age_br_val=value_corr/n_age_brs))$n_age_brs)  ), 
      function(x) rep(x$val, x$n_rep) )
  } else {
    ll <- lapply(lapply(names(l_cntr_spec_params), function(x)
      list(val=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
                  filter(CoB %in% x) %>% mutate(age_br_val=value/n_age_brs))$age_br_val,
           n_rep=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
                    filter(CoB %in% x) %>% mutate(age_br_val=value/n_age_brs))$n_age_brs)  ), 
      function(x) rep(x$val, x$n_rep) )
    
  }
  
  names(ll) <- names(l_cntr_spec_params)
  
  for (k_cntr in names(l_cntr_spec_params)) {
    l_cntr_spec_params[[k_cntr]]$init_cond_1975 <- ll[[k_cntr]] 
  }
  
} # end of IF on initial condition
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# variable infectiousness by age
joint_CoB_UK_params$vect_infness <- list(
  rep(1,joint_CoB_UK_params$n_age),
  with(list( xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4), 
        ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
  )[[1]]

# variable types in CoB model
joint_CoB_UK_params$var_types <- c("S", "Ls", "Lf","I","R")

# REORDER joint param list
# params that will be fitted
  joint_CoB_UK_params$all_adj_params <- all_adj_params
  joint_CoB_UK_params$fit_param_names <- fit_param_names

  # fixed params
  joint_CoB_UK_params$fixed_param_vals <- joint_CoB_UK_params[
    grep(pattern = "foi",with(joint_CoB_UK_params,
    setdiff(all_adj_params,fit_param_names)),value=T,invert=T)]
  
  # SET FOI by CoBs
  if (any( grepl("foi", names(joint_CoB_UK_params$fixed_param_vals) ) )) {
    joint_CoB_UK_params$fixed_param_vals$foi_cob <- as.list(
                      rep(0.1,length(l_cntr_spec_params)) )
    names(joint_CoB_UK_params$fixed_param_vals$foi_cob) <- names(l_cntr_spec_params)
  }
  
# clean param list
vars_to_rm <- setdiff( names(joint_CoB_UK_params), 
                  # params to keep
                      c("all_adj_params",
                        "fixed_param_vals",
                        "standard_theme",
                        "t_max_ODE",
                        "t_step_uk",
                        "l_foi_estimates",
                        "data_col_dict",
                        "flag_init_cond",
                        "flag_init_cond_corr",
                        "vect_infness",
                        "var_types",
                        "t_step_CoB",
                        "CoB_model_type",
                        "n_dim",
                        "d_age",
                        "n_age",
                        "CoB_pop_start_year",
                        "sim_end_yr",
                        "agestr_data_start_yr",
                        "imm_flow_sim_start_yr",
                        "imm_data_start_year",
                        # "assumed_imm_flow",
                        "fitting_age_res",
                        "K_age_CoB",                        
                        "K_age",
                        "age_resol",
                        "flag_imm_scaling",
                        "max_agelim",
                        "n_init_infect",
                        "scale_start_yr",
                        "age_rep_struct",
                        "LT_emigr",
                        "fit_param_names",
                        "scaling_fact_initguess", 
                        "max_t",
                        "last_yr",
                        # fast emigr params
                        "fast_emigr_dur",
                        "t_emigr_data_start",
                        "fast_emigr_pre2004_manual",
                        "fast_emigr_pre2004_scalefact",
                        "migr_journ_data_start_yr",
                        # 
                        "n_switch_yr",
                        "immigr_scaling",
                        "immigr_scaling_reps",
                        "exp_series",
                        "all_immigr_sources")
  )

# remove unused elements of list
joint_CoB_UK_params <- joint_CoB_UK_params[
  !names(joint_CoB_UK_params) %in% c(vars_to_rm,joint_CoB_UK_params$fit_param_names) ]

joint_CoB_UK_params <- joint_CoB_UK_params[order(names(joint_CoB_UK_params))]

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# ETS full data
ETS_time_since_entry_imm <- read_csv("data/ETS files/ETS_time_since_entry.csv") %>%
  filter(ethgrp %in% c("Bangladeshi","Black_African","Indian","Pakistani")) %>%
  group_by(ethgrp,year,age,timesinceent) %>%
  summarise(n=sum(n)) %>%
  mutate(year_entry=year-timesinceent,
         age_entry=ifelse(age-timesinceent>=0,age-timesinceent,0),
         # year_age_entry=paste0(year_entry,"-",age_entry),
         eth=case_when(grepl("Bangl",ethgrp) ~ "Bangladesh",
                       grepl("India",ethgrp) ~ "India",
                       grepl("Afric",ethgrp) ~ "Sub_Saharan_Africa",
                       grepl("Pak",ethgrp) ~ "Pakistan")) %>%
  filter(!is.na(timesinceent) & !is.na(age)) %>% # ungroup() %>%
  rowwise() %>%
  mutate(year_index=max(1,year_entry-joint_CoB_UK_params$imm_data_start_year),
         age_index_trunc=min(c(joint_CoB_UK_params$n_age, 
                               max(c(1,ceiling(age_entry/joint_CoB_UK_params$d_age))) )),
         imm_vol=l_cntr_spec_params[[eth]]$m_inflow_total_volumes[year_index,age_index_trunc]/2.5) %>%
  ungroup() %>% select(!c(ethgrp,year_index,age_index_trunc)) %>% 
  relocate(eth,.before=year) %>% relocate(age_entry,.before=age) %>%
  relocate(year_entry,.after=year) %>% relocate(n,.after = last_col()) %>%
  group_by(eth, year_entry, age_entry) %>% # 
  mutate(preval_id=cur_group_id()) %>%
  group_by(eth, preval_id) %>%
  mutate(n_datapts_prev=n()) 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# emigration + uk mortality parameters
for (k_cntr in names(l_cntr_spec_params)) {
  
  l_cntr_spec_params[[k_cntr]]$uk_death_expfit <- as.list(coef(
    nls(formula = y ~ delta0*exp(gamma_death*x),
        start=list(
          delta0=abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1]),
          gamma_death=log(tail( fcn_scale_vector_nth_elem(
            abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1:joint_CoB_UK_params$n_age]),n=1 ),1))/
            with(joint_CoB_UK_params,max_agelim-d_age/2) ),
        data = with(joint_CoB_UK_params,
                    data.frame(x=seq.default(age_resol,max_agelim,by=age_resol)-age_resol/2,
                               y=abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1:n_age]) ) ) ) ))
  
  l_cntr_spec_params[[k_cntr]]$p_LT <- unlist(
    lapply(1:length(l_cntr_spec_params[[k_cntr]]$immigr_agedistrib_aggr$lt_prop), 
           function(x) rep(l_cntr_spec_params[[k_cntr]]$immigr_agedistrib_aggr$lt_prop[x], 
                           c(with(joint_CoB_UK_params,(age_rep_struct[-length(age_rep_struct)])*d_age), 
                             length(seq(75,max(ETS_time_since_entry_imm$age_entry)+1)))[x] )) )
  
  l_cntr_spec_params[[k_cntr]]$LT_em_rate <- unlist( # mean( 
    lapply(1:length(l_cntr_spec_params[[k_cntr]]$baseline_emigr_aggr), 
           function(x) rep(l_cntr_spec_params[[k_cntr]]$baseline_emigr_aggr[x], 
                           c(with(joint_CoB_UK_params,(age_rep_struct[-length(age_rep_struct)])*d_age), 
                             length(seq(75,max(ETS_time_since_entry_imm$age_entry)+1)))[x] )) ) # )
  
  l_cntr_spec_params[[k_cntr]]$ST_em_rate <- (-1/2)*log(1/2) # (-1/5)*log(0.1) # (-1/2)*log(1/2)
  l_cntr_spec_params[[k_cntr]]$df_fit_par <- with(l_cntr_spec_params[[k_cntr]], 
                                                  data.frame(eth=k_cntr,
                                                             age_entry=0:(length(p_LT)-1),
                                                             p_LT=p_LT,
                                                             ST_em_rate=ST_em_rate,
                                                             # LT_em_rate=LT_em_rate,
                                                             delta0=uk_death_expfit$delta0,
                                                             gamma_death=uk_death_expfit$gamma_death))
}

### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### 

# clean up list of variables
rm(list=ls()[(nchar(ls())<6 & !grepl("=",ls())) | grepl("flag",ls()) | grepl(
  "flag_init_cond|fcn_CoB_death_rate_byage|k_cntr|vars_to_rm|url|dupl_col|k_multi|lbunch",ls())] )

rm(create_params_from_scratch,all_adj_params,fit_param_names)

joint_CoB_UK_params <- joint_CoB_UK_params[!duplicated(names(joint_CoB_UK_params))]

# load TB predict
load("output/TB_predict/l_PREDICT_data.Rdata")
l_data$TB_predict$df_eth_age_2.5yr <- l_PREDICT_data$df_eth_age_2.5yr
l_data$TB_predict$df_eth_age_yrly <- l_PREDICT_data$df_aggreg_eth_age

} else {
  
  load("inflow_progr_immigr/inputs.Rdata")
  
  rm(create_params_from_scratch)
  
  # variable infectiousness by age
joint_CoB_UK_params$vect_infness <- list(
  rep(1,joint_CoB_UK_params$n_age),
  with(list( xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4), 
        ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
  )[[1]]

# pre-1975 inflow types
if (!identical(lapply(l_cntr_spec_params, `[[`, "assumed_imm_flow"),
      joint_CoB_UK_params$assumed_imm_flow)) {
  
for (cntr_name in names(l_cntr_spec_params) ) {
  
   l_cntr_spec_params[[cntr_name]]$m_inflow_total_volumes <- fcn_linear_interp_matrix(
      mat=l_cntr_spec_params[[cntr_name]]$m_inflow_total_volumes,
      n=with(joint_CoB_UK_params,imm_data_start_year-imm_flow_sim_start_yr)+1, 
      type=joint_CoB_UK_params$assumed_imm_flow[[cntr_name]] )
   # name
    l_cntr_spec_params[[cntr_name]]$assumed_imm_flow <- joint_CoB_UK_params$assumed_imm_flow[[cntr_name]]

}
  
}

# variable types in CoB model
# joint_CoB_UK_params$var_types <- c("S", "Ls", "Lf","I","R")  

# joint_CoB_UK_params$fast_emigr_pre2004_manual=F
# if (joint_CoB_UK_params$fast_emigr_pre2004_manual) {
#   joint_CoB_UK_params$fast_emigr_pre2004_scalefact <- 1/5
#   joint_CoB_UK_params$migr_journ_data_start_yr <- 2004
# }

  # IF LOADED LISTS not identical (bc other params to fit)
  if (!identical(joint_CoB_UK_params$fit_param_names,fit_param_names)) {
    joint_CoB_UK_params$fit_param_names <- fit_param_names
    
    # fixed params
    joint_CoB_UK_params$all_adj_params <- all_adj_params
    joint_CoB_UK_params$fixed_param_vals <- as.list(
          rep(1,length(setdiff(all_adj_params,fit_param_names))))
    names(joint_CoB_UK_params$fixed_param_vals) <- setdiff(all_adj_params,fit_param_names)
      
    for (k_par in c("k_recov","slowprogr_baseval","k_TB_death")) {
    if (any(grepl(k_par,names(joint_CoB_UK_params$fixed_param_vals)))) {
      joint_CoB_UK_params$fixed_param_vals[[k_par]]=c(
        "k_recov"=1/2,"slowprogr_baseval"=1e-5,"k_TB_death"=0)[k_par]
    }
    }
  rm(k_par)
  
  # SET FOI by CoBs
  if (any( grepl("foi", names(joint_CoB_UK_params$fixed_param_vals) ) )) {
    joint_CoB_UK_params$fixed_param_vals$foi_cob <- as.list( rep(0.1,length(l_cntr_spec_params)) )
    names(joint_CoB_UK_params$fixed_param_vals$foi_cob) <- names(l_cntr_spec_params)
  }
    
  }

  rm(list = c("all_adj_params","fit_param_names",
    "flag_init_cond","flag_init_cond_corr","url_list","standard_theme"))
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# fits for mortality rates (mort_rate ~ baseline*exp(k*age))

# l_cntr_spec_params$India$K_death are the UK death rates
# plot( (0:35)*2.5+1.25,abs(diag(l_cntr_spec_params$India$K_death)[1:36]),ylim=c(0,0.2))
# lines((0:35)*2.5+1.25, abs(diag(l_cntr_spec_params$India$K_death)[(1:36)+36]),col="red")
# lines(x=(0:35)*2.5+1.25, (0.0004681449)*exp(((0:35)*2.5+1.25)*0.06231),col="blue")

# for (k_cntr in names(l_cntr_spec_params) ) {
#   l_cntr_spec_params[[k_cntr]]$uk_death_expfit <- as.list(coef(
#     nls(formula = y ~ delta0*exp(gamma_death*x),
#         start=list(
#           delta0=abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1]),
#           gamma_death=log(tail( fcn_scale_vector_nth_elem(
#             abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1:joint_CoB_UK_params$n_age]),n=1 ),1))/
#             with(joint_CoB_UK_params,max_agelim-d_age/2) ),
#     data = with(joint_CoB_UK_params,
#                     data.frame(x=seq.default(age_resol,max_agelim,by=age_resol)-age_resol/2,
#                                y=abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1:n_age]) ) ) ) ))
# }

# if (F) {
#   # PLOT FIT
#   k_cntr <- names(l_cntr_spec_params)[4]
#   plot( (0:35)*2.5+1.25,abs(diag(l_cntr_spec_params[[k_cntr]]$K_death)[1:36]),ylim=c(0,0.2),main=k_cntr)
#   lines(x=(0:35)*2.5+1.25, 
#         y=with(as.list(l_cntr_spec_params[[k_cntr]]$uk_death_expfit), 
#                     delta0*exp(gamma_death*((0:35)*2.5+1.25)) ),
#         ylab="mort rate/yr",col="darkgreen")
#   
# }
