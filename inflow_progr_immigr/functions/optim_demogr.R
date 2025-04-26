### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ONS outflow data

outflows_2010_2020_SSA_south_asia <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/outflows_2010_2020_SSA_south_asia.cs.csv")

outflows_2010_2020_SSA_south_asia %>%
  mutate(year_month = dmy(paste0("01-", gsub("YE ","",year_month))), # Convert to date object
         year_quarter = paste0(year(year_month), "-Q", quarter(year_month))) %>%
  ggplot(aes(x=year_quarter,y=estimate,group=1)) + 
    facet_wrap(~ethn) + geom_line() + 
    xlab("") + theme_bw() + l_params$joint$standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# background emigr rates: if, when, from what age
# l_params$joint$backgr_emig[c("truthval","year","start_age_gr")] <- list(T, 2008:2020, 6)
# backgr emigr rates
l_params$cntr_spec <- fcn_assign_backgr_em_rates(
              list_pars = l_params,
              start_yr=list("India"=2010,
                            "Pakistan"=2005,
                            "Bangladesh"=2000,
                            "Sub_Saharan_Africa"=2010),
              em_rate_vals=c("India"=0.1,"Pakistan"=0.15,
                             "Bangladesh"=0.15,"Sub_Saharan_Africa"=0.1) )

# immigration scale-up
if (F) {
  l_params$joint$flag_imm_scaling[c("truthval","start_yr")] <- list(F,2008)
  l_params$cntr_spec <- fcn_assign_immigr_scaling(
    list_cntr_spec = l_params$cntr_spec,
    joint_pars = l_params$joint)
}

# assign zeros
l_pop <- lapply(l_singlerun_params, function(x) if (is.list(x)) lapply(x, function(y) 0) else 0)
l_pop <- fcn_add_caption_l_fit_param(
  list_pars=l_params,
  list_fit_param=l_pop )

l_params$joint[c("t_max_ODE","nonlin_flag")] <- list(1,list(CoB=F,UK=T))

l_pop$df_tot_pop <- fcn_calc_plot_age_distr_census(
  list_single_run = l_pop,
  list_pars = l_params,
  plot_flag=T)

if (F){
  with(l_singlerun_params,
    paste0(c("output/inflow_progr_immigr/manual_fits/demogr/pop_age_distr_",
      gsub(" |=|\\[|\\]|-|:|\\.","",unlist(strsplit(x=fit_par_caption,split = "\n"))[4:5]),
      ".pdf"),collapse="")) %>%
    ggsave(width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# optimisation

fcn_llh_pop_census <- function(l_fit_vals,
  list_start_yr_age,
  list_par,
  l_adj_par, 
  n_signif_digit=4,
  print_flag=F) {
  
  l_fit_rate <- as.list(l_fit_vals)
  names(l_fit_rate) <- fcn_shorten_geogr_names(list_par$joint$cntr_names)
  
  list_par$joint$backgr_emig[c("truthval","year","start_age_gr")] <- list(T, 
    list_start_yr_age$start_yr:2020, 
    list_start_yr_age$start_age_gr)
  list_par$cntr_spec <- fcn_assign_backgr_em_rates(
    list_pars = list_par,
    em_rate_vals=c("India"=l_fit_rate$IND,
      "Pakistan"=l_fit_rate$PAK,
      "Bangladesh"=l_fit_rate$BGD,
      "Sub_Saharan_Africa"=l_fit_rate$SSA))
  
  df_tot_pop <- fcn_calc_plot_age_distr_census(
    # set transmission params to 0, as only modelling demogr
    list_single_run = lapply(l_adj_par, 
      function(x) if (is.list(x)) lapply(x, function(y) 0) else 0),
    list_pars = list_par,
    plot_flag=F)
  
  llh_vals <- sum(-unlist(lapply(list_par$joint$cntr_names, function(x)
    dpois(x=round((list_par$data$l_ONS_data$ons_2011_2021_eth_age %>% 
        filter(ethn %in% x))$value),
      lambda=c(t(df_tot_pop[[x]])), log=T) )))
  if (print_flag) {
    print(paste0("LLH: ",round(llh_vals), ", ",
      paste0(unlist(list_start_yr_age),collapse = ", "),
      ", params:" ,paste0(signif(unlist(l_fit_rate),n_signif_digit),collapse=",")) )
  }
  return(llh_vals)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# calc -logLLH
fcn_llh_pop_census(l_fit_vals=c("India"=1e-2,"Pakistan"=2e-3,
  "Bangladesh"=2e-3,"Sub_Saharan_Africa"=2e-3),
  list_start_yr_age=list("start_yr"=2008,"start_age_gr"=6),
  list_par=l_params,
  l_adj_par=l_singlerun_params[l_params$joint$all_adj_params],
  n_signif_digit=3,
  print_flag=T)

# xx <- lapply(0:8, function(x) {
#   in_v <- rep(0,4)
#   if (x>0) {in_v[x/2] <- 0.01}
# out <- fcn_llh_pop_census(l_fit_vals=c(0.1,0.1,0.1,0.1)+in_v*ifelse(x %% 2==0,1,-1),
#                   list_start_yr_age = list(start_yr=2014,start_age_gr=5),
#                   list_par = l_params,
#                   l_adj_par = l_singlerun_params[l_params$joint$all_adj_params] );
# print(in_v); print(ifelse(x %% 2==0,1,-1))
# return(out)}
# )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
l_dem_opt<-list()
l_dem_opt$opt_res <- with(
  list(grid_vals=expand.grid(start_yr=c(2e3,2005,2010,2014:2019),
    start_age_gr=seq(8,12,by=1)) ),
  cbind(grid_vals,
    lapply( lapply(1:nrow(grid_vals), function(k)
      optimx(par=c("India"=1e-2,"Pakistan"=1e-2,
        "Bangladesh"=1e-2,"Sub_Saharan_Africa"=1e-2),
        fn=fcn_llh_pop_census,
        list_start_yr_age=list("start_yr"=grid_vals[k,1],"start_age_gr"=grid_vals[k,2]),
        list_par=l_params, print_flag=T,
        n_signif_digit=5,
        l_adj_par=l_singlerun_params[l_params$joint$all_adj_params],
        method="L-BFGS-B", # hessian=T,
        lower=c(rep(0,4)),upper=c(rep(0.1,4)),
        control=list(trace=1) ) ), # ,ndeps=rep(1e-3,4)
      function(x) unlist(x[c("par","value","counts","convergence","message" )])) %>% 
      bind_rows() ) %>% mutate(value=-as.numeric(value))
)

l_dem_opt$opt_res %>%
  ggplot(aes(x=start_yr,y=value,color=factor(start_age_gr),group=start_age_gr)) +
  # facet_wrap(~start_age_gr) +
  geom_line() + geom_point() + 
  # scale_x_continuous(breaks = seq.default(2008,2018,2)) + ylab("logLLH") +
  theme_bw() + l_params$joint$standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Latin Hypercube Sampling

l_dem_opt$lhs <- with(list(df_lhs_scaled=fcn_LHS_datafr(n_samples=500,param_ranges = list(
  start_yr=c(2014,2020),start_age_gr=c(5,15),
  India = c(0,0.1), Pakistan = c(0,0.1), 
  Bangladesh = c(0,0.1), Sub_Saharan_Africa=c(0,0.1)),
  param_int = c("start_yr","start_age_gr") )
), lapply(1:nrow(df_lhs_scaled), function(x) {
  result <- c(as.numeric(df_lhs_scaled[x,]),
    fcn_llh_pop_census(l_fit_vals=as.numeric(df_lhs_scaled[x,l_params$joint$cntr_names]),
      list_start_yr_age = as.list(df_lhs_scaled[x,c("start_yr","start_age_gr")]),
      list_par = l_params,
      l_adj_par = l_singlerun_params[l_params$joint$all_adj_params] ) );
  print(x);
  return(result)}
)
)

as.data.frame(do.call(rbind, l_dem_opt$lhs)) %>%
  setNames(c("start_yr","start_age_gr",
    "India","Pakistan","Bangladesh","Sub_Saharan_Africa",
    "LLH")) %>%
  filter(LLH<1.05*min(LLH)) %>%
  ggplot(aes(x=start_age_gr,y=-LLH)) + 
  facet_wrap(~start_yr) + 
  geom_point(alpha=1/2) + scale_x_continuous(breaks=5:15) +
  theme_bw() + l_params$joint$standard_theme

### ### ### ### 
left_join(
lapply(names(l_params$data$l_ets_plot_multi_cntr), 
  function(x) l_singlerun_params$l_incid_age_tfrom_imm[[x]]$result %>% 
    filter(year %in% 2006:2018) %>% 
    mutate(eth=x) ) %>% bind_rows() %>% 
    group_by(year,eth,age,n_tse) %>%
    summarise(simulated=sum(value,na.rm = T)), 
lapply(names(l_params$data$l_ets_plot_multi_cntr), 
  function(x) l_params$data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
  mutate(eth=x)  ) %>% bind_rows() %>% 
  rename(data=value) ) %>%
  group_by(year,eth,age) %>%
  summarise(data=sum(data,na.rm = T),simulated=sum(simulated)) %>%
View()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

ons2021_cob <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2025-04-14T13_16_55Z.csv") %>%
  select(!contains("Code")) %>%
  rename(country_of_birth=`Country of birth (extended) (190 categories)`,
        age=`Age (91 categories)`) %>%
  filter(grepl("Africa|India|Bangladesh|Pakistan",country_of_birth)) %>%
  filter(!grepl("North Africa|not otherwise|St Helena",country_of_birth)) %>%
  mutate(ethn=ifelse(grepl("Africa",country_of_birth),
                grep("Afr",l_params$joint$cntr_names,value=T),country_of_birth),
         ethn=sub(".*: ","",ethn),
         age=case_when(
                grepl("under",age) ~ 0,
                grepl("over",age) ~ 89,
                TRUE ~ as.numeric(str_extract(age, "\\d+"))),
    year=2021) %>%
  group_by(ethn,age,year) %>%
  summarise(value=sum(Observation)) 
  # %>%
  # mutate(age_br=ceiling((age+1)/l_params$joint$d_age)) %>%
  # group_by(ethn,age_br) %>%
  # summarise(value=sum(value))

bind_rows(
ons2021_cob %>% mutate(type="CoB"),
l_params$data$l_ONS_data$ons_2021_ethn_age %>% 
    mutate(type="eth") ) %>% # filter(year %in% 2021) %>% 
  ggplot(aes(x=age,y=value,group=type,color=type)) + 
    facet_wrap(~ethn,scales="free_y") +
    geom_line() + geom_point() +
    xlab("age") + theme_bw() + l_params$joint$standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# optimise FOI time trend (UK vs CoB)

