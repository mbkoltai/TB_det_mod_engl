# age-dependent slow progression
# slow_prograte_age_dep=T
if (T) {
  
  # simple exponential
  joint_CoB_UK_params$sigma_S <- with(joint_CoB_UK_params,
                                   slowprogr_baseval*exp(slow_progr_expdep*(0:(n_age-1))))
  } else { 
    joint_CoB_UK_params$sigma_S <- slowprogr_baseval 
}

# extra params
# before 1950 we have no death rates, 
# we use the rates to result in 1950 distribution
joint_CoB_UK_params$sim_start_yr <- 1881
joint_CoB_UK_params$agestr_data_start_yr <- 1950
joint_CoB_UK_params$sim_end_yr <- 2020

# popul before cntr_orig_params$agestr_data_start_yr
# birth rate before cntr_orig_params$agestr_data_start_yr: per 1000 pop rate
# CoB_crude_birth_rate_hist <- read_csv(
#   "data/demogr_migration_data/CoB_crude_birth_rate_historical.csv")
# hist popul

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# define list of parameters
l_age_grads = with(joint_CoB_UK_params,unlist(lapply(1:(n_age/2), function(x) 
  list(c(((d_age*2)*(x-1)):(x*d_age*2))[1:ceiling(d_age)],
       c((d_age*2*(x-1)):(x*d_age*2))[ceiling(d_age):(d_age*2)]) ),recursive=F))

message("create joint CoB-domestic parameter list (joint_CoB_UK_params)")

# cntr_orig_params
joint_CoB_UK_params <- c(
  joint_CoB_UK_params,
  fcn_params_list_create(
        max_age=joint_CoB_UK_params$max_agelim,
        max_t_fromimmigr=50,
        age_bracket_size=joint_CoB_UK_params$age_resol,
        tot_imm=sum(
              unique( (read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
                      filter(grepl(joint_CoB_UK_params$sel_eth_group,Country) & EntryYear==2019))$I0) ),
        sigma_S_vect=joint_CoB_UK_params$sigma_S,
        sigma_F=joint_CoB_UK_params$sigma_F,
    # emigr/yr/person (fast emigr rate forces % of immigrants leave in first 5 OR 10 yrs, 
    # so that at t=5 the % staying = % long-term immigr in each age group)
        fast_rate_dur=joint_CoB_UK_params$fast_emigr_dur,
        emigr_rate=list(
    # slow emigration rates (permanent rates)
        slow=list(
          unlist( lapply(1:length(joint_CoB_UK_params$baseline_emigr_aggr), function(x)
                        rep(joint_CoB_UK_params$baseline_emigr_aggr[x],
              joint_CoB_UK_params$age_rep_struct[x])) ),
              with(joint_CoB_UK_params,rep(0,max_agelim/age_resol)) )[[joint_CoB_UK_params$LT_emigr]],
    # fast emigration in first n years (% leaves in first n years)
    # rate = (1-p_LT^n_years_fast), where p_LT is fast emigration
        fast=unlist(
          lapply(1:length(joint_CoB_UK_params$immigr_agedistrib_aggr$lt_prop), 
                 function(x)
                rep(1 - joint_CoB_UK_params$immigr_agedistrib_aggr$lt_prop[x]^(1/joint_CoB_UK_params$fast_emigr_dur),
                joint_CoB_UK_params$age_rep_struct[x])) )  ),
  # deaths/yr/person
  death_rates=(left_join(
    joint_CoB_UK_params$death_rate_per_yr %>% 
        filter(year %in% joint_CoB_UK_params$sim_end_yr & age<joint_CoB_UK_params$max_agelim),
    bind_rows(lapply(1:length(l_age_grads), 
                     function(x) data.frame(n_age=x,age=l_age_grads[[x]]))) ) %>%
                 group_by(n_age) %>% mutate(prop=n/sum(n)) %>%
                 group_by(n_age) %>%
                 summarise(rate_per_yr=sum(prop*rate_per_yr)))$rate_per_yr,
  last_yr=joint_CoB_UK_params$sim_end_yr-1,
  emigr_data_startyear=min(joint_CoB_UK_params$migrant_journey_totals$EntryYear),
  imm_data_start_year=1975)
)

joint_CoB_UK_params$death_rate_per_yr=NULL

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# CoB parameters
# what would be stationary distrib at cntr_orig_params$agestr_data_start_yr birth+death rate?
# ageing matrix
joint_CoB_UK_params$K_age_CoB <- matrix(0,joint_CoB_UK_params$n_age,joint_CoB_UK_params$n_age)
diag(joint_CoB_UK_params$K_age_CoB) <- (-1/joint_CoB_UK_params$age_resol)
diag(joint_CoB_UK_params$K_age_CoB)[joint_CoB_UK_params$n_age] <- 0
for (k in 1:joint_CoB_UK_params$n_age) {
  joint_CoB_UK_params$K_age_CoB[k,k-1] <- 1/joint_CoB_UK_params$age_resol 
}

# birth vector (from cntr_orig_params$agestr_data_start_yr)
# births_approx <- approx(x=CoB_crude_birth_rate_hist$year,
#   y=CoB_crude_birth_rate_hist$births_per_1000pop/1e3,
#   xout=min(CoB_crude_birth_rate_hist$year):max(CoB_crude_birth_rate_hist$year))

joint_CoB_UK_params$n_switch_yr <- with(joint_CoB_UK_params,agestr_data_start_yr-sim_start_yr)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# historical birth rate
CoB_crude_birth_rate_hist <- read_csv(
  "data/demogr_migration_data/crude_birth_rate_births_per_1000_population.csv") %>%
  filter(country %in% ifelse(grepl("Africa",joint_CoB_UK_params$sel_eth_group),"Nigeria",
                             joint_CoB_UK_params$sel_eth_group)) %>% 
  pivot_longer(!country,names_to="year") %>%
  mutate(year=as.numeric(year)) %>%
  filter(year>=joint_CoB_UK_params$sim_start_yr)

if (max(CoB_crude_birth_rate_hist$year)<joint_CoB_UK_params$sim_end_yr) {
  CoB_crude_birth_rate_hist <- bind_rows(CoB_crude_birth_rate_hist,
  lapply(1:(joint_CoB_UK_params$sim_end_yr-max(CoB_crude_birth_rate_hist$year)), 
         function(x) tail(CoB_crude_birth_rate_hist,1)) %>% bind_rows() %>%
    mutate(year=(max(CoB_crude_birth_rate_hist$year)+1):joint_CoB_UK_params$sim_end_yr) )
}

joint_CoB_UK_params$ann_births_from_1950 <- (CoB_crude_birth_rate_hist$value[CoB_crude_birth_rate_hist$year >= 
                                         joint_CoB_UK_params$agestr_data_start_yr]/1e3)*(
    1e3*rowSums(joint_CoB_UK_params$m_CoB_agestruct))

# births_approx <- approx(x=CoB_crude_birth_rate_hist$year,
#                         y=CoB_crude_birth_rate_hist$value/1e3,
#                         xout=with(CoB_crude_birth_rate_hist,min(year):max(year)))

# SubSah Africa countries
# worldbank_country_regions$`Country Code`[grepl("Sahara",worldbank_country_regions$Region)]

if (grepl("Africa",joint_CoB_UK_params$sel_eth_group)) {

  CoB_tot_pop_hist <- "data/demogr_migration_data/Population-data-for-countries-etc-by-year.csv" %>% 
    read_csv() %>% rename(year=time,pop_n=Population) %>%
    filter(geo %in% tolower(c("AGO","BDI","BEN","BFA","BWA","CAF","CIV","CMR","COD","COG","COM","CPV",
                              "ERI","ETH","GAB","GHA","GIN","GMB","GNB","GNQ","KEN",
                              "LBR","LSO","MDG","MLI","MOZ","MRT","MUS","MWI","NAM","NER","NGA",
                              "RWA","SDN","SEN","SLE","SOM","SSD","STP","SWZ","SYC","TCD",
                              "TGO","TZA","UGA","ZAF","ZMB","ZWE")) &
             year >= min(CoB_crude_birth_rate_hist$year) & 
             year <= joint_CoB_UK_params$sim_end_yr) %>%
    select(!geo) %>% group_by(year) %>%
    summarise(name=joint_CoB_UK_params$sel_eth_group,pop_n=sum(pop_n))
    
} else {
CoB_tot_pop_hist <- "data/demogr_migration_data/Population-data-for-countries-etc-by-year.csv" %>% 
  read_csv() %>% rename(year=time,pop_n=Population) %>%
  filter(name %in% joint_CoB_UK_params$sel_eth_group &
    year >= min(CoB_crude_birth_rate_hist$year) & 
    year <= joint_CoB_UK_params$sim_end_yr) %>%
  select(!geo)
}

# number of births (per yr) before 1950
joint_CoB_UK_params$ann_births_before_1950 <- CoB_tot_pop_hist$pop_n[
  CoB_tot_pop_hist$year %in% with(joint_CoB_UK_params,sim_start_yr:(agestr_data_start_yr-1))]*(
    CoB_crude_birth_rate_hist$value/1e3)[
  CoB_crude_birth_rate_hist$year %in% 
    with(joint_CoB_UK_params,sim_start_yr:(agestr_data_start_yr-1))]

# per capita age-specific death rates to get 1950 age distrib
joint_CoB_UK_params$death_rate_1950 <- c( 
  ( c(joint_CoB_UK_params$ann_births_from_1950[1],rep(0,joint_CoB_UK_params$n_age-1)) + 
    joint_CoB_UK_params$K_age_CoB %*% (joint_CoB_UK_params$m_CoB_agestruct[1,]*1e3) )/(
      joint_CoB_UK_params$m_CoB_agestruct[1,]*1e3) )

rm(l_age_grads)
rm(CoB_crude_birth_rate_hist)
joint_CoB_UK_params$CoB_tot_pop_hist <- CoB_tot_pop_hist; rm(CoB_tot_pop_hist)
# rm(url_list)

# rm(joint_CoB_UK_params$immigr_agedistrib_aggr)

# xx = "data/demogr_migration_data/Population-data-for-countries-etc-by-year.csv" %>% 
# read_csv() %>% rename(year=time,pop_n=Population) %>% filter(name %in% joint_CoB_UK_params$sel_eth_group)
# plot(unlist(c(round((pop %>% filter(name %in% "Pakistan"))[,-(1:2)]/1e3,1))),type="b")
# lines(round(xx$pop_n[xx$year %in% c(1950+(0:14)*5)]/1e6,1),type = "b",col="blue")

# plot(cntr_orig_params$sigma_S,type = "b",ylim=c(0,max(cntr_orig_params$sigma_S)*1.1))


# exponential starting at a given age, until then flat sigmaS
# cntr_orig_params$sigma_S <- rep(cntr_orig_params$slowprogr_baseval, cntr_orig_params$n_age)
# cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
#   cntr_orig_params,
#   slowprogr_baseval*exp(slow_progr_expdep*((slow_progr_age:n_age)-slow_progr_age)) )
