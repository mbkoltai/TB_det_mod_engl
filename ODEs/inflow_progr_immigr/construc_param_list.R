# define list of parameters
params <- fcn_params_list_create(
  max_age=max_agelim,
  max_t_fromimmigr=50,
  age_bracket_size=age_resol,
  tot_imm=tot_immigr_india_2019, # age_dist=age_distr,
  sigma_S_vect=pop_params$sigma_S, # unlist(lapply(pop_params$sigma_S, rep, 2))
  sigma_F=pop_params$sigma_F,
  # emigr/yr/person (fast emigr rate forces % of immigrants leave in first 5 OR 10 yrs, 
  # so that at t=5 the % staying = % long-term immigr in each age group)
  fast_rate_dur=fast_emigr_dur,
  emigr_rate=list(
    slow=list(unlist(lapply(1:length(baseline_emigr_aggr), function(x)
      rep(baseline_emigr_aggr[x],age_rep_struct[x]))),
      rep(0,max_agelim/age_resol) )[[LT_emigr]],
    fast=unlist(lapply(1:length(immigr_agedistrib_aggr$lt_prop), function(x)
      rep( 1- immigr_agedistrib_aggr$lt_prop[x]^(1/fast_emigr_dur),age_rep_struct[x]))) ),
  # deaths/yr/person
  death_rates=(death_rate_per_yr %>% filter(year==2020 & age<90) %>% ungroup() %>% 
                 select(year,age_group,rate_per_yr_aggr) %>% unique())$rate_per_yr_aggr,
  last_yr=2019,
  emigr_data_startyear=min(immigr_flows_agedistrib$EntryYear),
  imm_data_start_year=1975)