
# age-dependent slow progression
slow_prograte_age_dep=T
if (slow_prograte_age_dep) {
  cntr_orig_params$sigma_S <- rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
  cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
    cntr_orig_params, 
    sigma_S_baseval*exp(slow_progr_expdep*((slow_progr_age:n_age)-slow_progr_age)) ) 
  } else { 
  cntr_orig_params$sigma_S <- sigma_S_baseval 
  }
# plot(cntr_orig_params$sigma_S,type = "b",ylim=c(0,max(cntr_orig_params$sigma_S)*1.1))

###
# popul before cntr_orig_params$agestr_data_start_yr
# birth rate before cntr_orig_params$agestr_data_start_yr: per 1000 pop rate
india_crude_birth_rate_hist <- read_csv(
  "data/demogr_migration_data/india_crude_birth_rate_historical.csv")
# hist popul
india_historical_popul <- "data/demogr_migration_data/india_historical_popul.csv" %>% 
  read_csv() %>% filter(year >= min(india_crude_birth_rate_hist$year) & 
                          year<cntr_orig_params$agestr_data_start_yr) %>%
  mutate(pop_n=popul_million*1e6)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# CoB parameters
# what would be stationary distrib at cntr_orig_params$agestr_data_start_yr birth+death rate?
# ageing matrix
K_age_CoB <- matrix(0,joint_CoB_UK_params$n_age,joint_CoB_UK_params$n_age)
diag(K_age_CoB) <- (-1/joint_CoB_UK_params$age_resol)
diag(K_age_CoB)[joint_CoB_UK_params$n_age] <- 0
for (k in 1:joint_CoB_UK_params$n_age) {
  K_age_CoB[k,k-1] <- 1/joint_CoB_UK_params$age_resol }
# birth vector (from cntr_orig_params$agestr_data_start_yr)
births_approx <- approx(x=india_crude_birth_rate_hist$year,
                        y=india_crude_birth_rate_hist$births_per_1000pop/1e3,
                        xout=min(india_crude_birth_rate_hist$year):max(india_crude_birth_rate_hist$year))
cntr_orig_params$ann_births <- births_approx$y[
  births_approx$x>=cntr_orig_params$agestr_data_start_yr]*(
    1e3*rowSums(cntr_orig_params$m_india_agestruct))
# infer death rates to get stationary age structure
v_death_stat <- (c(cntr_orig_params$ann_births[1],rep(0,joint_CoB_UK_params$n_age-1)) + 
                   K_age_CoB %*% (cntr_orig_params$m_india_agestruct[1,]*1e3) )/(
                     cntr_orig_params$m_india_agestruct[1,]*1e3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# extra params
# before 1950 we have no death rates, 
# we use the rates to result in 1950
cntr_orig_params$sim_start_yr <- 1881
cntr_orig_params$agestr_data_start_yr <- 1950
cntr_orig_params$sim_end_yr <- 2020
cntr_orig_params$n_switch_yr <- with(cntr_orig_params,agestr_data_start_yr-sim_start_yr)
cntr_orig_params$death_rate_1950 <- c(v_death_stat)
cntr_orig_params$birth_rate_pre1950 <- india_historical_popul$pop_n*births_approx$y[
  births_approx$x %in% with(cntr_orig_params,sim_start_yr:agestr_data_start_yr)]

# define list of parameters
joint_CoB_UK_params <- fcn_params_list_create(
  max_age=max_agelim,
  max_t_fromimmigr=50,
  age_bracket_size=age_resol,
  tot_imm=tot_immigr_india_2019,
  sigma_S_vect=cntr_orig_params$sigma_S,
  sigma_F=cntr_orig_params$sigma_F,
  # emigr/yr/person (fast emigr rate forces % of immigrants leave in first 5 OR 10 yrs, 
  # so that at t=5 the % staying = % long-term immigr in each age group)
  fast_rate_dur=fast_emigr_dur,
  emigr_rate=list(
    slow=list( unlist(lapply(1:length(baseline_emigr_aggr), function(x)
      rep(baseline_emigr_aggr[x],age_rep_struct[x]))),
      rep(0,max_agelim/age_resol) )[[LT_emigr]],
    fast=unlist(lapply(1:length(immigr_agedistrib_aggr$lt_prop), function(x)
      rep( 1-immigr_agedistrib_aggr$lt_prop[x]^(1/fast_emigr_dur),age_rep_struct[x]))) ),
  # deaths/yr/person
  death_rates=(death_rate_per_yr %>% 
                 filter(year==cntr_orig_params$sim_end_yr & age<max_agelim) %>% 
                 ungroup() %>% select(year,age_group,rate_per_yr_aggr) %>% 
                 unique())$rate_per_yr_aggr,
  last_yr=cntr_orig_params$sim_end_yr-1,
  emigr_data_startyear=min(immigr_flows_agedistrib$EntryYear),
  imm_data_start_year=1975)

# 
india_crude_birth_rate_hist <- read_csv(
  "data/demogr_migration_data/india_crude_birth_rate_historical.csv")
births_approx <- approx(x=india_crude_birth_rate_hist$year,
                        y=india_crude_birth_rate_hist$births_per_1000pop/1e3,
                        xout=with(india_crude_birth_rate_hist,min(year):max(year)))

cntr_orig_params$ann_births <- births_approx$y[
  births_approx$x>=cntr_orig_params$agestr_data_start_yr]*(
    1e3*rowSums(cntr_orig_params$m_india_agestruct))