library(wpp2019); data(pop)

tot_immigr_india_2019 <- sum(
  unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
            filter(grepl("India",Country) & EntryYear==2019))$I0))

# load india data
india_pop_age_struct <- left_join(
  popF %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to = "year") %>% rename(value_F=value),
  popM %>% filter(grepl("India",name)) %>% select(!country_code) %>%
    pivot_longer(!c(age,name),names_to = "year") %>% rename(value_M=value)) %>%
  mutate(value=value_M+value_F,
         age_num=as.numeric(factor(age,levels=unique(age)))) %>%
  mutate(age=ifelse(age_num>17,"85+",age)) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>% rowwise() %>%
  mutate(age_num=1+as.numeric(strsplit(age,split="\\-|\\+")[[1]][1])/5) %>%
  arrange(year,age_num)
# forcing function
fcn_india_agedistrib <- lapply(unique(india_pop_age_struct$age_num), 
                               function(x) approxfun(
                                 x=as.numeric(unique(india_pop_age_struct$year))-1950,
                                 y=india_pop_age_struct$value[india_pop_age_struct$age_num %in% x], rule=2) )
# split 5yr age groups to 2.5yr-groups
if (F) {
plot(seq.default(2.5,87.5,5),unlist(lapply(1:length(fcn_india_agedistrib),
                                           function(x) fcn_india_agedistrib[[x]](0) ) ),type="b")
ss <- smooth.spline(seq.default(2.5,87.5,by=5), 
                    unlist(lapply(1:length(fcn_india_agedistrib), 
                                  function(x) fcn_india_agedistrib[[x]](0))) )
points(seq.default(1.25,88.75,2.5),
       predict(object=ss,x=seq.default(1.25,88.75,2.5))$y,type="b",col="blue")
}

finer_age_resol <- seq.default(1.25,88.75,2.5)
split_pop_props <- lapply(0:70, function(t) ( (predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
                                            unlist(lapply(1:length(fcn_india_agedistrib), 
                function(x) fcn_india_agedistrib[[x]](t))) ),
              x=finer_age_resol)$y)/(rep(sapply(seq(1,length(finer_age_resol),by=2), 
                                         function(x) sum(predict(object=smooth.spline(seq.default(2.5,87.5,by=5), 
              unlist(lapply(1:length(fcn_india_agedistrib), 
              function(x) fcn_india_agedistrib[[x]](t))) ),
              x=finer_age_resol)$y[x:(x+1)])),each=2)) ) )
to_split_pop_sizes <- lapply(0:70, function(t_x) unlist(lapply(1:length(fcn_india_agedistrib), 
                function(x) rep(fcn_india_agedistrib[[x]](t_x),2) ) ))

# plot(seq.default(1.25,88.75,2.5), unlist(lapply(1:length(fcn_india_agedistrib), 
#              function(x) rep(fcn_india_agedistrib[[x]](0),2) ) )*split_pop_props,type="b")

# we need to break the 5-yr brackets into 2.5-yr
# matrix of pop size values
matr_india_agestruct <- t(bind_cols(lapply((0:70)+1, function(x) 
  to_split_pop_sizes[[x]]*split_pop_props[[x]] ) )) %>% as.matrix()
rownames(matr_india_agestruct) <- c()
# plot
if (F) {
data.frame(year=1950:2020,matr_india_agestruct) %>%
  filter(year %% 3==0) %>%
  pivot_longer(!year) %>% 
  mutate(age=as.numeric(gsub("X","",name))*2.5,decade=floor(year/10)*10) %>%
ggplot(aes(x=age,y=value/1e3,group=year,color=factor(year-decade))) + 
  facet_wrap(~decade,scales = "free_y") +
  geom_line() + geom_point(size=1/3,shape=21) + ylab("million") +
  theme_bw() + standard_theme
}

# death rates
india_annual_deaths_by_age <- left_join(
  read_csv("data/mortality/annual-deaths-by-age.csv") %>%
    filter(grepl("India",Entity)) %>% select(!c(Code)) %>%
    pivot_longer(!c(Entity,Year),names_to = "agegroup") %>%
    mutate(agegroup=str_extract(agegroup,"(?<=Age: )\\d+-\\d+|\\d+\\+"),
           agegroup=factor(agegroup,levels=unique(agegroup)),
           age_num=as.numeric(agegroup),
           agegroup=ifelse(age_num>17,"85+",as.character(agegroup)),
           age_num=ifelse(age_num>17,18,age_num)) %>%
    group_by(Entity,Year,age_num,agegroup) %>%
    summarise(value=sum(value)) %>% # ungroup() %>%
    mutate(agegroup=reorder(agegroup,age_num)) %>% filter(Year<=2020),
  # pop sizes by yr
  india_pop_age_struct %>% select(!age) %>% 
    rename(Year=year,pop=value) %>% 
    mutate(pop=pop*1e3,Year=as.numeric(Year)) ) %>%
  mutate(rate_per_cap=value/pop)

# forcing function (deaths)
fcn_india_death_rate_byage <- lapply(unique(india_annual_deaths_by_age$age_num), 
                                     function(x) approxfun(
              x=as.numeric(unique(india_annual_deaths_by_age$Year))-1950,
              y=india_annual_deaths_by_age$rate_per_cap[india_annual_deaths_by_age$age_num %in% x],
              rule=2) )
# by year
fcn_india_death_rate_by_year <- lapply(unique(india_annual_deaths_by_age$Year), 
                                       function(x) approxfun(
                                         x=unique(india_annual_deaths_by_age$age_num),
                                         y=unlist(lapply(unique(india_annual_deaths_by_age$age_num), function(x_age)
                                           fcn_india_death_rate_byage[[x_age]](x-1950))),rule=1) )
# values in matrix
matr_india_deaths_by_age <- t(bind_cols(
  lapply(1:length(unique(india_annual_deaths_by_age$Year)),
         function(x_yr) smooth.spline(
           x=1:(2*(max(india_annual_deaths_by_age$age_num))),
           y=rep(fcn_india_death_rate_by_year[[x_yr]](1:max(india_annual_deaths_by_age$age_num)),each=2),
           nknots=2*max(india_annual_deaths_by_age$age_num))$y) )) %>% as.matrix()
colnames(matr_india_deaths_by_age) <- c()

# FORCE OF INFECTION
source("ODEs/inflow_progr_immigr/foi_estimates.R")
v_foi <- ARI_dodd2016 # list(ARI_dodd2016,pred_nls/pred_nls[1])[[1]]
if (any(is.na(v_foi))) {
  # from https://ourworldindata.org/grapher/incidence-of-tuberculosis-sdgs
  v_foi[is.na(v_foi)] <- tail(v_foi[!is.na(v_foi)],1)*c(217,208,202,197)/225
}


# params in country of origin
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=70,
                   alpha_age=1/3, # alpha_time=1/6,
                   p_F=0.4,sigma_F=sigma_F_val,sigma_S_val=1/100,
                   m_india_agestruct=matr_india_agestruct, # 
                   m_india_deaths_by_age=matr_india_deaths_by_age, # 
                   vect_foi=v_foi/v_foi[1],foi_init=1/50,
                   prograte_turnpoint=62.5/2.5,prograte_exp=1/3)
# age-dependent slow progression
slow_prograte_age_dep=T
if (slow_prograte_age_dep) {
  cntr_orig_params$sigma_S <- rep(cntr_orig_params$sigma_S_val,cntr_orig_params$n_age)
  cntr_orig_params$sigma_S[with(cntr_orig_params,prograte_turnpoint:n_age)] <- with(
    cntr_orig_params, 
    sigma_S_val*exp(prograte_exp*((prograte_turnpoint:n_age)-prograte_turnpoint)))
} else { cntr_orig_params$sigma_S <- sigma_S_val }
# plot(cntr_orig_params$sigma_S,type = "b",ylim=c(0,max(cntr_orig_params$sigma_S)*1.1))


# define list of parameters
params <- fcn_params_list_create(
  max_age=max_agelim,
  max_t_fromimmigr=50,
  age_bracket_size=age_resol,
  tot_imm=tot_immigr_india_2019, # age_dist=age_distr,
  sigma_S_vect=cntr_orig_params$sigma_S, # unlist(lapply(cntr_orig_params$sigma_S, rep, 2))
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
  death_rates=(death_rate_per_yr %>% filter(year==2020 & age<90) %>% ungroup() %>% 
                 select(year,age_group,rate_per_yr_aggr) %>% unique())$rate_per_yr_aggr,
  last_yr=2019,
  emigr_data_startyear=min(immigr_flows_agedistrib$EntryYear),
  imm_data_start_year=1975)

