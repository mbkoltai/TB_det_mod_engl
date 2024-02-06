### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
source("fcns/main_fcns.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source ETS/ONS data
source("ODEs/inflow_progr_immigr/ets_data_ons_denoms.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source Ls/LF prevalence rates in country of origin
source("ODEs/inflow_progr_immigr/source_country.R")
# data in `sol_latent_fast_slow_decl_foi`
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE system with age AND time since immigr

folder_path <- "output/ODEs/time_since_immigr/model_data_comp/pF_0.3"

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# functions to create params and ODE system

# create matrices for ageing and disease progression
fcn_params_list_create <- function(max_age,max_t_fromimmigr,age_bracket_size,
                              tot_imm,emigr_rate,fast_rate_dur,death_rates,
                              sigma_S_vect,sigma_F,last_yr) {
  n_rep <- 5/age_bracket_size
  # dimensions
  n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
  n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=age_bracket_size))-1
  n_dim <- n_age_compartm*n_timefromimmigr_compartm
  delta_vect <- rep( c(rep(1/age_bracket_size,n_age_compartm-1),0),n_timefromimmigr_compartm)
  
  K_age = matrix(0,n_dim,n_dim); K_progr_slow=K_age; K_progr_fast=K_age
  K_emigr=K_age; K_death=K_age
  for (k_age_targ in 2:n_age_compartm) {
    for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
      linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
      linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
      K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
    }
  }
  diag(K_age) = (-delta_vect)
  # print(K_age)
  diag(K_progr_slow) <- -rep(sigma_S_vect,n_timefromimmigr_compartm)
  diag(K_progr_fast) <- -rep(rep(sigma_F,n_age_compartm),n_timefromimmigr_compartm)
  # emigration rates: a slow rate applying to everyone staying >5yrs
  diag(K_emigr) = -rep(emigr_rate$slow,n_timefromimmigr_compartm)
  # FAST rate applying for ppl <5 OR 10 yrs in the country
  inds_fast_emigr <- 1:(n_age_compartm*ifelse(fast_rate_dur<=5,1*n_rep,2*n_rep))
  diag(K_emigr)[inds_fast_emigr] = -rep(emigr_rate$fast,ifelse(fast_rate_dur<=5,1*n_rep,2*n_rep))
  diag(K_death) = -rep(death_rates,n_timefromimmigr_compartm)
  # inflow_vect=matrix(0,nrow = n_dim,ncol=1),
  # preval_by_age=preval_by_age,
  return(list(K_age=K_age,
              K_progr_slow=K_progr_slow,K_progr_fast=K_progr_fast,
              K_emigr=K_emigr,K_death=K_death,
              max_t=max_t_fromimmigr, 
              tot_imm=tot_imm,
              n_age=n_age_compartm,
              n_dim=n_dim,
              last_yr=last_yr) )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ODE system for latent cases
linear_age_timefromimmigr_ODE <- function(time, state_vars, params) {
  with(as.list(c(state_vars,params)),{
    x_t <- state_vars[1:(n_dim*2)]
    
    if (dyn_age_dist) {
    inflow_vect <- matrix(0,nrow = 2*n_dim,ncol=1)
    inflow_vect[c(1:n_age,(1:n_age)+n_dim),] <- matrix(
      c(unlist( lapply(1:n_age, function(x) 
        forcing_age_distr[[x]](time)*fcn_latent_inflow_forcing$L_s[[x]](time)) )*tot_imm,
        unlist( lapply(1:n_age, function(x) 
          forcing_age_distr[[x]](time)*fcn_latent_inflow_forcing$L_f[[x]](time)) )*tot_imm  ) )
    }
    if (dyn_prop_LT) {
    diag(K_emigr)[1:(2*n_age)] <- rep(log(sapply(1:n_age, 
                                                  function(x) forcing_LT_prop[[x]](time)))/10,2)
    }
    
    # output derivatives
    dx_dt <- inflow_vect*forcing_immigr_tot_prop_lastval(time) + 
                rbind( (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim],
                       (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
    incid_progr <- - rbind(K_progr_slow %*% x_t[1:n_dim], K_progr_fast %*% x_t[(1:n_dim)+n_dim])
    # output derivatives
    return(list(rbind(dx_dt,incid_progr)))
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ODE system for whole immigrant population
pop_linear_age_timefromimmigr_ODE <- function(time, state_vars, params) {
  with(as.list(c(state_vars,params)),{
    
    if (dyn_age_dist) {
      inflow_vect <- matrix(0,nrow = nrow(K_age),ncol = 1) 
      inflow_vect[1:n_age,] <- unlist(
        lapply(1:n_age, function(x) forcing_age_distr[[x]](time)))*tot_imm
    }
    if (dyn_prop_LT) {
      # params$forcing_LT_prop
      diag(K_emigr)[1:(2*n_age)] <- rep(log(sapply(1:n_age, 
                                      function(x) forcing_LT_prop[[x]](time)))/10,2)
    }
    # output derivatives
    dx_dt <- inflow_vect*forcing_immigr_tot_prop_lastval(time) + 
      (K_age+K_emigr+K_death) %*% state_vars
    return(list(dx_dt))
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# model parameters

# immigr age distrib
immigr_flows_agedistrib <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India",Country) & EntryYear<2020)
immigr_agedistrib_aggr <- immigr_flows_agedistrib %>%
  # filter(grepl("India",Country) & EntryYear<2020) %>% 
  group_by(agegroup) %>% 
  summarise(lt=sum(longterm_imm,na.rm=T),
            st=sum(shortterm_imm,na.rm=T),
            total=st+lt, lt_prop=lt/total)

# total immigration (from India) in 2019
tot_immigr_india_2019 <- sum(
  unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
    filter(grepl("India",Country) & EntryYear==2019))$I0))
# age distrib of immigrants
# stat_age_distr=F
# if (stat_age_distr) {
# age_distr <- unlist(lapply(1:nrow(immigr_agedistrib_aggr), function(x)
#    rep( immigr_agedistrib_aggr$total[x]/(sum(immigr_agedistrib_aggr$total)),
#        c(3,rep(2,6),3)[x])/c(3,rep(2,6),3)[x] ) )
# }


if (F) {
  # plot time trend of immigr by agegroup
immigr_flows_agedistrib %>% 
  group_by(EntryYear,agegroup) %>% 
  summarise(longterm_imm=sum(longterm_imm),shortterm_imm=sum(shortterm_imm)) %>%
  mutate(tot=longterm_imm+shortterm_imm) %>%
  group_by(EntryYear) %>% mutate(age_share=tot/sum(tot)) %>%
  pivot_longer(!c(agegroup,EntryYear)) %>%
  filter(grepl("age",name)) %>%
  mutate(value=ifelse(grepl("age",name),100,1)*value) %>%
ggplot(aes(x=EntryYear,y=value,color=name)) +
  geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
  geom_hline(data=immigr_agedistrib_aggr %>% mutate(prop=100*total/sum(total)),
             aes(yintercept=prop)) + scale_y_continuous(limits=c(0,NA)) +
  xlab("") + ylab("% of total") + theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"age_distrib_dynamics.png"),
       width=44,height=22,units="cm")
}

# long-term emigration rates
baseline_emigr_aggr <- (read_csv(
  "output/demogr_migration_data_plots/IBM/baseline_emigr_aggr.csv") %>% 
  filter(grepl("India",Ethnicity) & grepl("Non",ROB) & Year<2020) %>%
  group_by(age_grp) %>% summarise(value=mean(value_trunc)))$value

# death rates
# for age groups: 
uk_death_rate_byage <- read_csv("data/demogr_migration_data/uk_death_rate_byage.csv")
# deathrates_per_1000pop_by_age <- uk_death_rate_byage$deaths_per_1000pop
# names(deathrates_per_1000pop_by_age) <- uk_death_rate_byage$Age

# latent -> disease progression rate coeff (per year)
sigma_val <- 1/10
LT_emigr <- 2 # if set to 2 -> no LT emigration
# flag_preval_decay <- T
# decay coeff estimate:
# https://www.thelancet.com/journals/laninf/article/PIIS1473-3099(18)30625-X/fulltext
# estimates -1.7%/yr for 1990-2006, -1.8%/yr decay for 2006-2016
# prod(c(rep((100-1.7)/100,16), rep((100-1.8)/100,10))) -> 63.38% of init value
# -(params$max_t/26)*log(0.6338276) -> coeff=1.227634
# sigma_S_vect

# short-term emigr rates from data
joint_estimates_cntr_visacat <- read_csv(
  "output/demogr_migration_data_plots/migrant_journey/fits/joint_estimates_cntr_visacat.csv",
  show_col_types=FALSE) %>% 
  filter(nationality %in% "India" & name %in% "sep_yr") %>%
  mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
  summarise(emigr_coeff_per_yr=sum(param_estim*weight))

# define parameters
# dimensions
max_agelim <- 90; age_resol <- 2.5
age_rep_struct <- c(3,rep(2,6),3)*5

params <- fcn_params_list_create(
  max_age=max_agelim,
  max_t_fromimmigr=45,
  age_bracket_size=age_resol,
  tot_imm=tot_immigr_india_2019, # age_dist=age_distr,
  sigma_S_vect=unlist(lapply(pop_params$sigma_S, rep, 2)),
  sigma_F=pop_params$sigma_F,
  # emigr/yr/person (fast emigr rate forces % of immigrants leave in first 5 OR 10 yrs, 
  # so that at t=5 the % staying = % long-term immigr in each age group)
  fast_rate_dur=10,
  emigr_rate=list(
    slow=list(unlist(lapply(1:length(baseline_emigr_aggr), function(x)
      rep(baseline_emigr_aggr[x],age_rep_struct[x]))),
      rep(0,max_agelim/age_resol) )[[LT_emigr]],
    fast=unlist(lapply(1:length(immigr_agedistrib_aggr$lt_prop), function(x)
      rep( (-log(immigr_agedistrib_aggr$lt_prop)/10)[x],age_rep_struct[x])))  ),
  # deaths/yr/person
  death_rates=unlist(lapply(
    c(sum(uk_death_rate_byage$deaths_per_person[1:2]*c(1/5,4/5)),
      uk_death_rate_byage$deaths_per_person[3:(nrow(uk_death_rate_byage)-1)], 
      0.06, 0.15),rep,2)),
  last_yr=2019 )

# forcing fcn for age distrib of immigr flows
flag_dyn_agestruct <- T
if (!exists("dyn_age_distrib") & flag_dyn_agestruct) {
  
dyn_age_distrib <- lapply(unique(immigr_flows_agedistrib$EntryYear), 
                          function(yy) data.frame(year=yy,age_group=1:(max_agelim/age_resol),
                age_share=unlist(lapply(1:length(unique(immigr_agedistrib_aggr$agegroup)), 
                          function(n_age) 
                rep( (immigr_flows_agedistrib %>% mutate(value=I0*age_share) %>%
                       group_by(EntryYear,agegroup) %>% 
                       summarise(value=sum(value)) %>%
                       group_by(EntryYear) %>% mutate(age_share=value/sum(value)) %>%
                       filter(EntryYear %in% yy) )$age_share[n_age],
                     age_rep_struct[n_age])/age_rep_struct[n_age] )) ) ) %>% 
  bind_rows()
# plot
if (F) {
dyn_age_distrib %>%
ggplot(aes(x=year,y=age_share*100)) + geom_line() + 
    facet_wrap(~age_group,scales="free_y") + # ,color=factor(age_group),group=age_group
    theme_bw() + standard_theme 
  } # scale_y_log10()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# forcing function for LT prop in time 
# (aggregating visa categories, but not years)

if (F) {
# shortterm/longterm proportion in time
immigr_flows_agedistrib %>%
  group_by(EntryYear,agegroup) %>%
  mutate(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm),
         prop_LT=ifelse(grepl("Study",Visa),prop_LT,NA)) %>%
ggplot(aes(x=EntryYear,y=p,color=Visa)) +
  geom_line() + geom_point() + facet_wrap(~agegroup,scales="free_y") + 
  geom_line(aes(x=EntryYear,y=prop_LT,group=Visa),color="grey") +
  geom_point(aes(x=EntryYear,y=prop_LT,group=Visa),color="black") +
  scale_y_continuous(limits=c(0,NA)) +
  xlab("") + ylab("% long-term") + theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"prop_LT_dynamics.png"), width=44,height=22,units="cm")
}

# proprtional longterm immigrants
LT_prop <- immigr_flows_agedistrib %>%
  group_by(EntryYear,agegroup) %>%
  summarise(prop_LT=sum(longterm_imm)/sum(longterm_imm+shortterm_imm)) %>%
  mutate(n_agegroup=as.numeric(factor(unique(agegroup)))) %>%
  filter(EntryYear<=2016)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("ODEs/inflow_progr_immigr/load_immigr_data.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# INCLUDE OTHER PARAMETERS in `params` list
params$dyn_age_dist <- T; params$forcing_age_distr <- fcn_dyn_agedistrib
params$data_start_year <- 1975 # use_first_val <- T
# 
# forcing function for age distribution (values are proportions of total inflows)
fcn_dyn_agedistrib <- lapply(unique(dyn_age_distrib$age_group), 
                             function(x) approxfun(
      x=dyn_age_distrib$year[dyn_age_distrib$age_group %in% x]-(params$last_yr-params$max_t),
      y=dyn_age_distrib$age_share[dyn_age_distrib$age_group %in% x], rule=2) )

# trend of proportion long-term
# forcing function for proportion of longterm immigrants
prop_LT_tspan <- LT_prop$EntryYear[LT_prop$n_agegroup %in% 1]-(params$last_yr-params$max_t)
forcing_prop_LT <- lapply(unlist(lapply(unique(LT_prop$n_agegroup), 
                                        function(x) rep(x, age_rep_struct[x] ))), function(n_age)
                      approxfun( x=prop_LT_tspan,
                                 y=LT_prop$prop_LT[LT_prop$n_agegroup %in% n_age], rule=2) )
# smoothing
forcing_prop_LT_smooth <- lapply(1:length(forcing_prop_LT), function(n_age)
  approxfun( x=prop_LT_tspan,
             y=smooth(forcing_prop_LT[[n_age]](prop_LT_tspan)),
             rule=2) )
params$forcing_LT_prop <- forcing_prop_LT_smooth
params$dyn_prop_LT <- T
####
# plot
if (F) {
  bind_rows(lapply(1:18, function(n_age) 
    data.frame(year=2000:2019,n_age=n_age,
               approx_dir=forcing_prop_LT[[n_age]]((2000:2019)-params$data_start_year),
               smooth=forcing_prop_LT_smooth[[n_age]]((2000:2019)-params$data_start_year)) )) %>%
    pivot_longer(!c(year,n_age)) %>%
    ggplot() + geom_line(aes(x=year,y=value,color=name)) + 
    facet_wrap(~n_age) + theme_bw() + standard_theme
  # save
  ggsave(paste0(folder_path,"prop_LT_dynamics_smoothed.png"), 
         width=44,height=22,units="cm")
}
####

# trend of total immigration (forcing)
params$forcing_immigr_tot_prop_lastval <- approxfun(
  x=0:params$max_t,
  y=c( rep( ifelse(T,india_total_immigr[1],0),  # before 1975: 0 or last value?
           length.out=length((params$last_yr-params$max_t):(params$data_start_year-1)) ),
       india_total_immigr), rule=2)
# forcing function for L_s and L_f prevalence by age (values are proportions of total inflows)
params$fcn_latent_inflow_forcing <- lapply(c("L_s","L_f"), function(L_class)
  lapply( unlist(lapply(unique(sol_latent_fast_slow_decl_foi$age_num), rep, 2)), 
          function(x) approxfun(
            x=unique((sol_latent_fast_slow_decl_foi %>% filter(year>=params$data_start_year))$time)-1,
            y=unlist(array((sol_latent_fast_slow_decl_foi %>% filter(year>=params$data_start_year) %>%
                              select(!c(value,pop,name)) %>% 
                              pivot_wider(names_from=L_type,values_from=rate_per_cap) %>%
                              filter(age_num %in% x))[L_class]))/(5/age_resol), rule=2) ))
names(params$fcn_latent_inflow_forcing) <- c("L_s","L_f")

# SOLVE ODE SYSTEM
# for whole population
init_forborn_pop <- rep(0,nrow(params$K_age))
init_forborn_pop[1:20+(4*max_agelim/age_resol)]=10e3
tic(); pop_dyn <- ode(y=init_forborn_pop,
                      times=seq.default(0,params$max_t+2,by=1), 
                      func=pop_linear_age_timefromimmigr_ODE,
                      parms=params); toc()

# for latents and incident cases
tic()
solution_age_tfrom_imm <- ode(y=rep(0,nrow(params$K_age)*4),
                              times=0:params$max_t, 
                              func=linear_age_timefromimmigr_ODE, parms=params)
toc()

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- pop_dyn %>% data.frame() %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5)) %>%
  group_by(time,n_t_5yr,age_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=ifelse(age_5yr>max_agelim/5,"85+",age)) %>%
  ungroup() %>% arrange(n_t_5yr,age_5yr) %>%
  mutate(age=factor(age,levels=unique(age))) %>%
  relocate(value,.after = last_col())

# inspect pop dynamics
if (F) {

# look into datafr
  # View(pop_age_tfrom_imm %>% select(!c(name,agegroup)) %>% 
  #   group_by(age,time) %>% summarise(value=round(sum(value)/1e3,2)) %>% 
  #   filter(time %in% c(62,72)) %>% pivot_wider(names_from=age))
  
# aggregate by age
pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
  group_by(age,time) %>%
  summarise(value=sum(value)) %>%
  mutate(year=time+params$data_start_year,
         col_val=ifelse(year %in% c(2011,2021),1/3,NA) ) %>%
  filter(year>1975) %>%
ggplot(aes(x=year,y=value/1e3)) + 
  facet_wrap(~age,scales = "free_y") + 
  geom_line() + geom_point(aes(size=col_val),color="darkgrey",show.legend = F) + 
  geom_point(data=bind_rows(
    ons_2011_ethn_age_ROB %>% mutate(year=2011),
    ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
      filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
      mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]), color="red" ) +
  scale_size_continuous(limits=c(0,3)) + ggtitle("foreign-born Indian") +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousands") + theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"pop_dynamics_byage_ONS.png"),
       width=44,height=22,units="cm")
}

## mismatch in 2011
xx = left_join(
bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
  ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>% 
    filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
    mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
  rename(value_ons=value),
pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
  group_by(age,time) %>% summarise(value=sum(value)) %>%
  mutate(year=time+1949) %>% filter(year %in% c(2011,2021))) %>%
mutate(diff_ons_sim=value_ons-value)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# historical data
# 1961 CENSUS
countryofbirth_1961 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1961census/countryofbirth.csv")
#
(countryofbirth_1961 %>% select(geography,date,contains("India")) %>% 
    pivot_longer(!c(date,geography)) %>% filter(grepl("Sex: All",name)) %>% 
    unique() )$value %>% sum(na.rm=T)
foreignborn_nationality <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1961census/nationality.csv")
# 
(foreignborn_nationality %>% select(geography,date,contains("Aliens")) %>% 
    pivot_longer(!c(date,geography)) %>% filter(grepl("Sex: All",name)) %>% 
    unique())$value %>% sum(na.rm=T)
#
foreignborn_nationality %>% select(geography,contains("Sex: All")) %>% 
  unique() %>% pivot_longer(!geography) %>% 
  group_by(name) %>% summarise(sum(value,na.rm=T))
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


# dataframe of prevalence dynamics
preval_age_tfrom_imm <- solution_age_tfrom_imm[,1:(2*ncol(params$K_progr_slow)+1)] %>% 
  data.frame() %>% pivot_longer(!time) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)),
         L_type=ifelse(var_num<=params$n_dim,"L_s","L_f"),
         var_num=var_num-ifelse(var_num<=params$n_dim,0,1)*params$n_dim,
         n_t_imm=ceiling(var_num/(max_agelim/age_resol))*age_resol,
         # t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0((agegroup-1)*age_resol,"-",agegroup*age_resol),
         age=factor(age,levels=unique(age))) %>% relocate(value,.after = last_col() )
# inspect
preval_age_tfrom_imm %>% select(!c(agegroup,name,var_num)) %>% pivot_wider(names_from=age)

# dataframe of INCIDENT cases
incid_age_tfrom_imm <- solution_age_tfrom_imm[,
                          c(1,(2*nrow(params$K_progr_slow)+2):ncol(solution_age_tfrom_imm))] %>% 
  data.frame() %>% 
  pivot_longer(!time) %>% 
  mutate(var_num=as.numeric(gsub("X","",name))-2*nrow(params$K_progr_slow),
         L_num=ifelse(var_num<=params$n_dim,0,1),
         name=paste0("X",var_num-L_num*params$n_dim),
         n_t_imm=ceiling((var_num-L_num*params$n_dim)/(max_agelim/age_resol))*age_resol,
         agegroup=(var_num-L_num*params$n_dim) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0("[",(agegroup-1)*age_resol,",",agegroup*age_resol,")"),
         agegroup=ifelse(agegroup>17,18,agegroup),
         age=ifelse(agegroup>17,"85+",age)) %>%
  ungroup() %>% arrange(time,L_num,n_t_imm,agegroup) %>%
  mutate(age=factor(age,levels=unique(age)))  %>%
  group_by(L_num,n_t_imm,agegroup,age) %>% 
  mutate(value=value-lag(value,n=1L)) %>%
  relocate(c(value),.after=age)

# modelled rates per latent type
# per capita incident rates, modelled
if (F) {
left_join(incid_age_tfrom_imm,
          pop_age_tfrom_imm %>% rename(pop=value)) %>%
  mutate(year=time+(params$last_yr-params$max_t)) %>% # rate=1e5*value/pop
  select(!name) %>% relocate(year,.before=time) %>%
  filter(year %in% c(2010:2012,2017:2018)) %>%
  mutate(L_type=ifelse(L_num==0,"L_s","L_f")) %>% ungroup() %>% 
  select(!c(var_num,L_num,agegroup)) %>% pivot_wider(names_from=L_type) %>%
  mutate(L_t=L_s+L_f) %>% pivot_longer(cols=c(L_s,L_f,L_t),names_to = "L_type") %>%
  group_by(age,year,L_type) %>%
  summarise(value=sum(value),pop=sum(pop)) %>%
  mutate(rate_per_pop=1e5*value/pop,
         pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
ggplot(aes(x=age,y=rate_per_pop,group=interaction(year,L_type),color=factor(L_type))) + 
  facet_grid(~pop_data) + # L_type
  geom_line() + geom_point(shape=21) + 
  # scale_y_log10() + # scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + 
  scale_color_manual(values = c("blue","red","black")) +
  ggtitle("India TB case rates: modelled, 2011 & 2018/19") +
  xlab("") + ylab("cases per 100k pop") + labs(color="",linetype="") + 
  theme_bw() + standard_theme + theme(legend.position="top")
# save
ggsave(paste0(folder_path,"annualcases_byage_agedep_progr_model.png"),
       width=44,height=22,units="cm")
}

# check population dynamics against ONS
View(pop_age_tfrom_imm)

# join ETS with popul estimates to calc rates
ets_india_per_cap <- ETS_rates_per_pop %>%
  filter(year %in% c(2010:2012,2017:2018) & 
           grepl("India",ethgrp) & grepl("non",ukborn)) %>%
  mutate(source="ETS",pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>% 
  rename(age=age_grp5,`number of cases`=n,`rate per 100k pop`=rate_per_pop)

# per capita rates (modelled)
df_modelled_rates <- left_join(incid_age_tfrom_imm,
          pop_age_tfrom_imm %>% rename(pop=value)) %>%
  filter(agegroup>2) %>%
  mutate(year=time+(params$last_yr-params$max_t)) %>% # rate=1e5*value/pop
  select(!name) %>% relocate(year,.before=time) %>%
  filter(year %in% c(2011,2018)) %>%
  mutate(L_type=ifelse(L_num==0,"L_s","L_f")) %>% 
  group_by(age,year) %>%
  summarise(value=sum(value),pop=sum(pop)) %>%
  mutate(rate_per_pop=1e5*value/pop,source="model",
         pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) 
# generate plot (modelled vs data)
df_modelled_rates %>%
  rename(`rate per 100k pop`=rate_per_pop,`number of cases`=value) %>%
  pivot_longer(c(`rate per 100k pop`,`number of cases`),names_to="vartype") %>%
ggplot(aes(x=age,y=value,group=year,linetype=source,color=source)) + # ,color=factor(year)
  geom_line(linewidth=1.2) + geom_point(size=2) + 
  geom_line(data=ets_india_per_cap %>% filter(age_grp5_num>=2) %>% 
              pivot_longer(c(`rate per 100k pop`,`number of cases`),
                           names_to="vartype"),alpha=2/3) + 
  geom_point(data=ets_india_per_cap %>% filter(age_grp5_num>=2) %>% 
               pivot_longer(c(`rate per 100k pop`,`number of cases`),
                            names_to="vartype"),shape=21) +
  facet_grid(vartype~pop_data,scales="free_y") + # L_type
  scale_y_log10() + # scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + 
  ggtitle("India TB case rates: ETS data vs model, 2011 & 2018/19") +
  scale_color_manual(values = c("black","red")) +
  xlab("") + ylab("") + labs(color="",linetype="") + 
  theme_bw() + standard_theme + theme(legend.position="top")
if (F) {
  p <- p + geom_text(data=ets_india_per_cap %>% filter(age_grp5_num>=2 & year %in% c(2011,2018)),
              aes(y=rate_per_pop*1.2,label=paste0(n,"\n(",round(1e2*n/rate_per_pop),"k)")),
              show.legend=F) + # color="black",
     geom_text(data=df_modelled_rates  %>% filter(year %in% c(2011,2018)),
        aes(y=rate_per_pop*0.8,label=paste0(round(value),"\n(",round(1e2*value/rate_per_pop),"k)")),
              show.legend=F) } # color="black",
# ggsave
if (F) {
ggsave(paste0(folder_path,"annual_cases_rates_agedep_progr_model_data.png"), # _textvals
       width=44,height=22,units="cm")
}

# % fast-latent in incoming immigrants  (prevalence per capita)
if (F) {
bind_rows(
  lapply(1:params$n_age, function(x) params$fcn_latent_inflow_forcing$L_s[[x]](0:70)) %>% 
    bind_cols() %>% mutate(type="L_s"),
  lapply(1:params$n_age, function(x) params$fcn_latent_inflow_forcing$L_f[[x]](0:70)) %>% 
  bind_cols() %>% mutate(type="L_f")) %>% mutate(year=rep((0:70)+1949,2)) %>%
  pivot_longer(cols=!c(year,type),names_to="agegroup") %>% 
  rowwise() %>%
  mutate(agegroup=as.numeric(gsub("...","",agegroup)),
         agegroup=paste0("[",paste0(agegroup*5-c(5,0),collapse = "-"),")")) %>%
#   filter(type %in% "L_f") %>%
ggplot(aes(x=year,y=value*100,color=type,group=type)) + geom_line() +
  facet_wrap(~agegroup) + # ,scales = "free_y" # 
  scale_y_log10() + xlab("") + ylab("% latent (of yrly immigr pop)") +
  theme_bw() + standard_theme
# latent prevalence
ggsave(paste0(folder_path,"prevalence_latent_inflow.png"), width=44,height=22,units="cm")
}

# plot incidence dynamics (abs numbers)
incid_age_tfrom_imm %>%
  group_by(time,age) %>% 
  summarise(value=sum(value)) %>%
ggplot(aes(x=time,y=value)) + # ,color=n_t_imm,group=n_t_imm
  geom_line() + facet_wrap(~age,scales = "free_y") +
  theme_bw() + standard_theme

# # plot popul dynamics
# pop_age_tfrom_imm %>%
#   group_by(time,age) %>% 
#   summarise(value=sum(value)) %>%
#   ggplot(aes(x=time+(params$last_yr-params$max_t),y=value/1e3)) + # ,color=n_t_imm,group=n_t_imm
#   geom_line() + facet_wrap(~age,scales = "free_y") + 
#   xlab("") + ylab("thousand ppl") + theme_bw() + standard_theme


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# compare ETS data with model output

# panels: age brackets, x-axis: age at immigration
df_model_ETS_comb <- bind_rows(
solution_age_tfrom_imm_aggr %>%
  mutate(age_at_immigr=agegroup*age_resol-n_t_imm) %>%
  filter(age_at_immigr>=0 & agegroup>1) %>%
  rename(age_grp5=age,n=value) %>% mutate(type="simul") %>%
  select(!agegroup),
ETS_time_since_entry_aggr %>% filter(age_grp5_num>0 & grepl("India",ethgrp)) %>%
  mutate(age_grp5_num=ifelse(age_grp5_num>16,16,age_grp5_num)) %>%
  rename(n_t_imm=yr_since_imm) %>%
  group_by(age_grp5,age_grp5_num,age_at_immigr,ethgrp,n_t_imm) %>% # ,
  summarise(n=sum(n)) %>% group_by(age_grp5,ethgrp) %>%
  mutate(n_norm=n/sum(n),type="data") ) %>%
  group_by(age_grp5,type) %>%
  mutate(n_sum=sum(n)) %>%
  group_by(age_grp5) %>%
  mutate(n_max=max(n)) 

###
# plot AGE AT ENTRY on X-AXIS
text_subtitle <- paste0("fudgefactor=",max(fudge_factor_pre1980),
                        ifelse(flag_dyn_agestruct,", dyn_agestr=T",""),
                        ifelse(flag_preval_decay,paste0(", preval_decay=",params$decay_coeff),""))

df_model_ETS_comb %>%
  group_by(age_grp5,type) %>%
  mutate(n_max=ifelse(age_at_immigr==max(age_at_immigr),n_max,NA),
         n_sum=ifelse(age_at_immigr==max(age_at_immigr),n_sum,NA)) %>%
  group_by(age_grp5,age_at_immigr,type) %>%
  summarise(n=sum(n),n_sum=unique(n_sum),
            n_max=unique(n_max),age_grp5_num=unique(age_grp5_num)) %>%
ggplot(aes(x=age_at_immigr,y=n,color=type)) + 
  geom_line() + geom_point() +
  geom_text(aes(x=75,y=ifelse(grepl("data",type),0.8,0.95)*n_max,label=round(n_sum)),
            show.legend=FALSE) +
  # geom_vline(aes(xintercept=age_grp5_num*age_resol),linetype="dashed") +
  ggtitle(label="",subtitle=text_subtitle) +
  facet_wrap(~age_grp5,scales="free_y") +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("age AT immigr") + theme_bw() + 
  standard_theme + theme(
    legend.position="top",plot.subtitle=element_text(margin=margin(-20,0,-20,0)))
# save
ggsave(paste0(folder_path,"cumul_cases_age_at_imm",
              ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),
              max(fudge_factor_pre1980),".png"),
       width=44,height=22,units="cm")

# normalise by ONS pop denominators
ons_denoms <- bind_rows(
  ons_2011_ethn_age_ROB %>% filter(grepl("foreign",ROB)) %>% mutate(year=2011),
  ons_2021_ethn_age_ROB %>% filter(grepl("foreign",ROB)) %>% mutate(year=2021) ) %>%
  arrange(Ethnicity,agegroup,year) %>% select(!ROB) %>%
  pivot_wider(names_from=year,names_prefix="pop_") %>% 
  mutate(age_grp5_num=as.numeric(agegroup)-1 ) %>%
  filter(grepl("India",Ethnicity) )

# 
sol_last_yr <- solution_age_tfrom_imm %>% data.frame() %>% 
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
         age_grp5_num=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         age_grp5_num=ifelse(age_grp5_num==0,max_agelim/age_resol,age_grp5_num),
         age=paste0("[",(age_grp5_num-1)*age_resol,",",age_grp5_num*age_resol,")"),
         age_grp5_num=age_grp5_num-1,
         age_grp5_num=ifelse(age_grp5_num>=17,17,age_grp5_num),
         age=ifelse(age_grp5_num>=17,"85+",age)) %>%
  filter(time==(params$max_t)) %>%
  group_by(n_t_imm,age,age_grp5_num) %>%
  # INCIDENT cases: # [ppl in age/t-since group] x [progression rate]
  summarise(value=sum(value)*sigma_val) %>%
  ungroup() %>% arrange(n_t_imm,age_grp5_num) %>%
  mutate(age_grp5=factor(age,levels=unique(age))) # filter(n_t_imm<10) %>%
# plot
left_join(sol_last_yr %>% group_by(age_grp5,age_grp5_num) %>% 
            summarise(value=sum(value)),
          ons_denoms %>% ungroup %>% select(age_grp5_num,pop_2021)) %>%
  mutate(rate_per_pop=1e3*value/pop_2021) %>%
ggplot(aes(x=age_grp5,y=rate_per_pop,group=1)) + 
  geom_line() + geom_point() +
  geom_line(data=ETS_rates %>% filter(grepl("India",ethgrp) & year==2018),color="red") +
  geom_point(data=ETS_rates %>% filter(grepl("India",ethgrp) & year==2018),color="red") +
  theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"ETS_model_rates",
              ifelse(all(fudge_factor_pre1980==1),"",paste0("_fudgef",max(fudge_factor_pre1980))),
              ".png"), width=44,height=22,units="cm")

### ### ### ### ### ### ### ###
# plot YRS SINCE ENTRY on X-AXIS

df_model_ETS_comb %>%
  mutate(n_t_imm=ifelse(n_t_imm>60,60,n_t_imm)) %>%
  group_by(age_grp5,type) %>%
  mutate(n_max=ifelse(n_t_imm==max(n_t_imm),n_max,NA),
         n_sum=ifelse(n_t_imm==max(n_t_imm),n_sum,NA)) %>%
  group_by(age_grp5,n_t_imm,type) %>%
  summarise(n=sum(n),n_sum=unique(n_sum),
            n_max=unique(n_max),age_grp5_num=unique(age_grp5_num)) %>%
ggplot(aes(x=n_t_imm,y=n,color=type)) +
  geom_line() + geom_point() +
  geom_text(aes(x=50,y=ifelse(grepl("data",type),0.8,0.95)*n_max,label=round(n_sum)),
            show.legend=FALSE) +
  # geom_vline(aes(xintercept=age_grp5_num*age_resol),linetype="dashed") +
  facet_wrap(~age_grp5,scales="free_y") +
  scale_x_continuous(breaks=(0:6)*10) + scale_y_continuous(limits=c(0,NA)) +
  xlab("yrs since entry") + theme_bw() + labs(color="") +
  ggtitle(label="",subtitle=text_subtitle) +
  standard_theme + theme(legend.position="top",
    plot.subtitle=element_text(margin=margin(-20,0,-20,0)))
# save
ggsave(paste0(folder_path,"cumul_cases_yrs_since_imm",
              ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),
              max(fudge_factor_pre1980),".png"),
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot sums by age only
df_model_ETS_comb %>% group_by(type,age_grp5) %>%
  summarise(n_sum=sum(n)) %>%
ggplot(aes(x=age_grp5,fill=type,y=n_sum)) + 
  geom_bar(stat="identity",position="dodge") +
  ggtitle(label="",subtitle=paste0("fudgefactor=",max(fudge_factor_pre1980))) +
  xlab("") + theme_bw() + standard_theme + theme(
    plot.title = element_text(margin=margin(0,0,-10,0)))
# save
ggsave(paste0(folder_path,"cumul_cases_age_preval_exp_decay_agedistr_dyn",
              ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),max(fudge_factor_pre1980),".png"),
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot sums by yrs since immigr only

df_model_ETS_comb %>% rowwise() %>%
  group_by(type,n_t_imm) %>%
  summarise(n_sum=sum(n)) %>%
ggplot(aes(x=n_t_imm,fill=type,y=n_sum)) + 
  geom_bar(stat="identity",position="dodge") +
  xlab("years since entry") + ylab("# cases 2006-2019") +
  scale_x_continuous(breaks=(0:16)*5) + 
  scale_y_continuous(expand=expansion(0.01,0.01)) +
  ggtitle(label = "",subtitle=paste0("fudgefactor=",max(fudge_factor_pre1980))) +
  theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"cumul_cases_yrsinceimm_preval_exp_decay_agedistr_dyn",
              ifelse(all(fudge_factor_pre1980==1),"","_fudge_factor_pre1980"),".png"),
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot transient behaviour

solution_age_tfrom_imm %>% data.frame() %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
         # t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0((agegroup-1)*age_resol,"-",agegroup*age_resol),
         age=factor(age,levels=unique(age))) %>%
  ggplot(aes(x=time,y=value*sigma_val,group=n_t_imm,color=n_t_imm)) + 
  geom_line() + # *prop_LT
  facet_wrap(~age,scales="free_y") + ylab("# cases") + theme_bw()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# CUMULATIVE plots (last 12 yrs)

# plot: PANELS are age groups, X-AXIS time yrs entry
solution_age_tfrom_imm_aggr %>%
  filter(agegroup>1) %>%
  ggplot(aes(x=n_t_imm,y=value)) + # *prop_LT
  geom_line() + geom_point(size=2) +
  facet_wrap(~age,scales="free_y") + scale_y_continuous(limits=c(0,NA)) +
  xlab("yrs since immigr") + ylab("Σ cases in last 10 yrs") + 
  theme_bw() + standard_theme
# save
ggsave("output/ODEs/time_since_immigr/cumul_cases_age_tfromimmigr.png",
       width=44,height=22,units="cm")

# plot: PANELS are age groups, X-AXIS age AT entry
solution_age_tfrom_imm_aggr %>%
  mutate(age_at_immig=agegroup*age_resol-n_t_imm) %>%
  filter(age_at_immig>=0 & agegroup>1) %>%
  ggplot(aes(x=age_at_immig,y=value)) + # *prop_LT
  geom_line() + geom_point(shape=21) +
  geom_vline(aes(xintercept=(agegroup-1)*age_resol),linetype="dashed") +
  facet_wrap(~age,scales="free_y") + scale_y_continuous(limits=c(0,NA)) +
  xlab("age at immigr") + ylab("Σ cases in last 10 yrs") + 
  theme_bw() + standard_theme
# save
ggsave("output/ODEs/time_since_immigr/cumul_cases_age_ageAtImmigr.png",
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# analyse EU/non-EU immigr
# plot_flag = F
# if (plot_flag) {
#   
#   immigration_1964_to_2019 %>%
#     pivot_longer(!year) %>%
#     group_by(name) %>%
#     mutate(norm_val=value/tail(value,1)) %>%
#     filter(grepl("Non",name)) %>%
#     ggplot(aes(x=year,y=norm_val,color=name)) + geom_line() + 
#     xlab("") + ylab("normalised value") +
#     scale_x_continuous(breaks=1964+c(0:11)*5,expand=expansion(0.01,0.01)) +
#     theme_bw() + standard_theme
#   # save
#   ggsave(paste0(folder_path,"immigr_trend_by_origin.png"),
#          width=44,height=22,units="cm")
# }
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# decay_coeff,preval_uniform,preval_max,preval_age_coeff
# prevalence by age
# if (preval_uniform) { 
#   preval_by_age = preval_max } else {
#   ff <- function() { # preval_max <- 1/2
#     cumul_attack_rate <- 1 - exp(-(0:(max_agelim/age_resol-1))/preval_age_coeff)
#     preval_by_age <- (cumul_attack_rate/max(cumul_attack_rate))*preval_max 
#     return(preval_by_age)
#   }
#   preval_by_age <- ff()
#   }

# forcing for decay of prevalence
# params$fcn_preval_vect_t <- approxfun(
#   x=0:params$max_t,
#   y=cumprod(c(1, rep(1-0.5/100,21),  # 1949-1970
#               rep(1-2.5/100,20), # 1971-1990
#        rep(1-3/100,10), # 1991-2000
#        rep(1-5/100,19) ) ), # 2001-2019
#   rule=2)

# population of LATENTS (by age/t-since-immigr groups)
# latents_age_tfrom_imm <- solution_age_tfrom_imm[,1:(nrow(params$K_progr)+1)] %>% 
#   data.frame() %>% 
#   pivot_longer(!time) %>% 
#   mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
#          agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
#          agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
#          age=paste0("[",(agegroup-1)*age_resol,"-",agegroup*age_resol,")"),
#          agegroup=ifelse(agegroup>17,18,agegroup),
#          age=ifelse(agegroup>16,"85+",age)) %>%
#   ungroup() %>% arrange(n_t_imm,agegroup) %>%
#   mutate(age=factor(age,levels=unique(age))) 
# filter(time>=(params$max_t-12)) %>%
# group_by(n_t_imm,age,agegroup) %>%
# summarise(value=sum(value)) %>%

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# linear system test
# Define the initial conditions
# n_dim=6e2; initial_state <- runif(n_dim, min=0,max=1); initial_state=initial_state/sum(initial_state)
# K_matr <- matrix(0,nrow=n_dim, ncol=n_dim)
# # add edges (flows)
# for (n_c in 1:n_dim) {
#   nonzero_rows <- sample(1:n_dim, size=sample(0:(0.1*n_dim),size=1),replace=F) %>% unique %>% sort
#   K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min=0, max=1)
#   K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
# }
# # ODE system
# lin_ode_system <- function(time, state, parameters) {
#   K <- parameters$K # omega <- parameters["omega"]
#   # Return the derivatives
#   dX = K %*% state; return(list(dX)) }
# # Define the time span
# times <- seq(0, 3, by = 1/100)
# solution <- ode(y=initial_state, times=times, func=lin_ode_system, parms=list(K=K_matr))
### ### ### ### ### ### ### ###

# # analytical inflow model
# 
# # inflow of newly arrived: ---> L_FD(i), by rate lambda(i)
# # ageing of someone newly arrived: L_FD(i) ---> L_DD(i+1), by rate delta
# # ageing of someone already in country: L_DD(i) ---> L_DD(i+1), by rate delta
# # rate of progression to disease: sigma
# 
# sigma_val = 1/10
# max_age=80
# n_ag = 10
# delta_val=n_ag/max_age # 5-year age groups
# lambda_vals = (1:n_ag)*(n_ag:1)/64 # rep(1,n_ag) # 
# D_delta = delta_val/(delta_val+sigma_val)
# 
# L_FD = lambda_vals/(sigma_val+delta_val)
# L_DD = (1/(sigma_val+delta_val))*unlist(lapply(
#   1:n_ag, function(x) ifelse(x<2,0,sum(lambda_vals[1:(x-1)]*D_delta^((x-1):1))) ))
# 
# if (max(L_FD)>max(L_DD)) {
#   plot(L_FD,type = "b",col="blue",ylim=c(0,1.01*max(L_FD))); lines(L_DD,col="red",type="b")
# } else {
#   plot(L_DD,col="red",type="b",ylim=c(0,1.01*max(L_DD))); lines(L_FD,type="b",col="blue")
# }
# 
# # the prob here is that we don't have history beyond new immigr vs already in country
# # for this we need an ODE where we have both absolute age and time since immigr
# #
