### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
source("fcns/main_fcns.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# British colonies in Sub-Sah Africa
# library(wpp2019); data(pop)
pop %>% select(name,`2020`) %>% 
  filter(grepl("Sierra|Ghana|Nigeria|Cameroon|Gambia|Sudan|Somalia|
               Uganda|Kenya|Tanzania|Zambia|Zimbabwe|Botswana|Eswatini|
               Lesotho|Mauritius|Seychelles",name)) %>% 
  mutate(value=round(`2020`/1e3,2))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# compare to ETS data
# -> India
ETS_aggr <- read_csv("data/ETS files/ETS_total_TB_cases.csv") %>%
  filter(grepl("India",ethgrp) & ukborn %in% "non_uk_born") %>%
  group_by(age_grp5) %>%
  summarise(value=sum(n)) %>%
  mutate(age_max=as.numeric(gsub(".*,","",gsub(")","",age_grp5))),
         age_max=ifelse(age_max>80,80,age_max),
         age_grp5=ifelse(age_max>=80,"80+",age_grp5)) %>%
  group_by(age_max,age_grp5) %>%
  summarise(value=sum(value)) %>%
  mutate(age_grp5=reorder(age_grp5,age_max),
         age=factor(gsub(",","-",age_grp5)))
# plot
ETS_aggr %>%
  ggplot(aes(x=age_grp5,y=value,group=1)) + 
  geom_point() + geom_line() +
  theme_bw() + standard_theme + ggtitle("ETS cases 2006-2020: foreign-born Indians")
ggsave("output/ODEs/time_since_immigr/ETS_cumul_cases_age.png",
       width=44,height=22,units="cm")

# by time since entry
ETS_time_since_entry_aggr <- read_csv("data/ETS files/ETS_time_since_entry.csv") %>%
  filter(!is.na(timesinceent) & !is.na(age) & 
           grepl("Indian|Bangl|Black_Afr|Pakist",ethgrp)) %>% # 
  mutate(age_grp5_num=floor(age/5),
         age_grp5=paste0("[",age_grp5_num*5,"-",(age_grp5_num+1)*5,")"),
         age_grp5=ifelse(age_grp5_num>15,"80+",age_grp5),
         age_grp5=reorder(age_grp5,age_grp5_num),
         yr_since_imm=floor(timesinceent/5)*5+5,
         yr_since_imm=ifelse(yr_since_imm>60,60,yr_since_imm),
         age_at_immigr=(floor(age/5)-floor(timesinceent/5))*5,
         age_at_immigr=ifelse(age_at_immigr>80,80,age_at_immigr))

# plot by yrs since immigr on x axis
sel_var <- c("n","n_norm")[1]
ETS_time_since_entry_aggr %>%
  group_by(age_grp5,yr_since_imm,ethgrp) %>%
  summarise(n=sum(n)) %>%
  group_by(age_grp5,ethgrp) %>%
  mutate(n_norm=n/sum(n),
         n_sum=ifelse(yr_since_imm==max(yr_since_imm),sum(n),NA)) %>%
  group_by(age_grp5) %>% mutate(n_max=max(n_norm)) %>%
  ggplot(aes(x=yr_since_imm,y=get(sel_var),fill=ethgrp,color=ethgrp,group=ethgrp)) + 
  geom_line() + geom_point() +
  geom_point(data=ETS_time_since_entry_aggr %>% filter(yr_since_imm==max(yr_since_imm)) %>%
               mutate(n_norm=0.3,n=100),color=NA) +
  facet_wrap(~age_grp5,scales="free_y") +
  scale_y_continuous(limits=c(0,NA)) + xlab("years since entry") + ylab(sel_var) +
  theme_bw() + standard_theme + theme(legend.position="top")
# ETS time since entry
ggsave(paste0("output/ODEs/time_since_immigr/ETS_cumul_cases_yr_since_imm_allethn_",sel_var,".png"),
       width=44,height=22,units="cm")

# plot by age AT immigr on x axis
sel_var <- c("n","n_norm")[1]
ETS_time_since_entry_aggr %>%
  filter(age_grp5_num>0) %>%
  mutate(age_grp5_num=ifelse(age_grp5_num>16,16,age_grp5_num)) %>%
  group_by(age_grp5,age_grp5_num,age_at_immigr,ethgrp) %>% # ,
  summarise(n=sum(n)) %>% 
  group_by(age_grp5,ethgrp) %>%
  mutate(n_norm=n/sum(n), n_sum=ifelse(age_at_immigr==max(age_at_immigr),sum(n),NA)) %>%
  group_by(age_grp5) %>% mutate(n_max=max(n_norm)) %>%
  ggplot(aes(x=age_at_immigr,y=get(sel_var),fill=ethgrp,color=ethgrp,group=ethgrp)) + 
  geom_line() + geom_point() +
  geom_point(data=ETS_time_since_entry_aggr %>% filter(yr_since_imm==max(yr_since_imm)) %>%
               mutate(n_norm=0.3,n=100),color=NA) +
  geom_vline(aes(xintercept=age_grp5_num*age_resol)) +
  facet_wrap(~age_grp5,scales="free_y") +
  scale_y_continuous(limits=c(0,NA)) + xlab("age at immigr") + ylab(sel_var) +
  theme_bw() + standard_theme + theme(legend.position="top")
# ETS time since entry
ggsave(paste0("output/ODEs/time_since_immigr/ETS_cumul_cases_age_at_imm_allethn_",sel_var,".png"),
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE system with age AND time since immigr

folder_path <- "output/ODEs/time_since_immigr/"

# create matrices for ageing and disease progression
fcn_create_matrix <- function(max_age,max_t_fromimmigr,age_bracket_size,
                              tot_imm,sigma_vect,emigr_rate,
                              death_rates,decay_coeff,
                              preval_uniform,preval_max,preval_age_coeff) {

  n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
  n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=age_bracket_size))-1
  n_dim <- n_age_compartm*n_timefromimmigr_compartm
  delta_vect <- rep(1/age_bracket_size,n_dim)
  K_age = matrix(0,n_dim,n_dim); K_progr=K_age; K_emigr=K_age; K_death=K_age
  for (k_age_targ in 2:n_age_compartm) {
    for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
      linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
      linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
      K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
    }
  }
  diag(K_age) = (-delta_vect)
  diag(K_progr) <- -rep(sigma_vect,n_timefromimmigr_compartm)
  # emigration rates: a slow rate applying to everyone staying >5yrs
  # a FAST rate applying for ppl <5yr in the country
  diag(K_emigr) = -rep(emigr_rate$slow,n_timefromimmigr_compartm) # rep(emigr_rate$slow,n_dim)
  diag(K_emigr)[1:n_age_compartm] = -emigr_rate$fast
  diag(K_death) = -rep(death_rates,n_timefromimmigr_compartm)
  
  # prevalence by age
  if (preval_uniform) { 
    preval_by_age = preval_max } else {
    ff <- function() { # preval_max <- 1/2
      cumul_attack_rate <- 1 - exp(-(0:(max_agelim/age_resol-1))/preval_age_coeff)
      preval_by_age <- (cumul_attack_rate/max(cumul_attack_rate))*preval_max 
      return(preval_by_age)
    }
    preval_by_age <- ff()
    }
  # age_dist <- unlist(lapply(1:(max_agelim/age_resol), function(x) fcn_dyn_agedistrib[[x]](1)))
  lambda_vect <- tot_imm*preval_by_age # age_dist=age_distr,tot_imm=tot_immigr
  
  params <- list(inflow_vect=matrix(c(lambda_vect,rep(0,n_dim-n_age_compartm)),ncol=1),
                 K_age=K_age,K_progr=K_progr,K_emigr=K_emigr,K_death=K_death,
                 max_t=max_t_fromimmigr,decay_coeff=decay_coeff,
                 preval_by_age=preval_by_age)
  return(params)
}

### ### ### ### ### ### ### ### ### ### ### ### 
# ODE system
linear_age_timefromimmigr_ODE <- function(time, state_vars, params, 
                                          forcing_immigr) {
  with(as.list(c(state_vars,params)),{
    
    if (dyn_age_dist) {
    inflow_vect[1:length(preval_by_age)] <- unlist(
        lapply(1:length(preval_by_age), 
          function(x) forcing_age_distr[[x]](time)))*inflow_vect[1:length(preval_by_age)]
    }
    
    # output derivatives
    dx_dt <- inflow_vect*forcing_immigr(time)*exp(-decay_coeff*time/max_t) + 
                (K_progr+K_age+K_emigr+K_death) %*% state_vars
    return(list(dx_dt))
  })
}

# model parameters (dimensions)
max_agelim <- 90; age_resol <- 5

# immigr age distrib
immigr_flows_agedistrib <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India",Country) & EntryYear<2020)
immigr_agedistrib_aggr <- immigr_flows_agedistrib %>%
  # filter(grepl("India",Country) & EntryYear<2020) %>% 
  group_by(agegroup) %>% 
  summarise(lt=sum(longterm_imm,na.rm=T),
            st=sum(shortterm_imm,na.rm=T),
            total=st+lt,
            lt_prop=lt/total)


tot_immigr <- sum(unique((read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>% 
                            filter(grepl("India",Country) & EntryYear==2019))$I0)) 
# age distrib of immigrants
stat_age_distr=F # 
if (stat_age_distr) {
age_distr <- unlist(lapply(1:nrow(immigr_agedistrib_aggr), function(x)
   rep( immigr_agedistrib_aggr$total[x]/(sum(immigr_agedistrib_aggr$total)),
       c(3,rep(2,6),3)[x])/c(3,rep(2,6),3)[x] ) )
}

# plot time trend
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
  xlab("") + theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"age_distrib_dynamics.png"),
       width=44,height=22,units="cm")

# longterm emigration rates
baseline_emigr_aggr <- (read_csv(
  "output/demogr_migration_data_plots/IBM/baseline_emigr_aggr.csv") %>% 
  filter(grepl("India",Ethnicity) & grepl("Non",ROB) & Year<2020) %>%
  group_by(age_grp) %>% summarise(value=mean(value_trunc)))$value

# death rates
# for age groups: 
uk_death_rate_byage <- read_csv("data/demogr_migration_data/uk_death_rate_byage.csv")
deathrates_by1000pop_by_age <- uk_death_rate_byage$deaths_per_1000pop
names(deathrates_by1000pop_by_age) <- uk_death_rate_byage$Age

# latent -> disease progression rate coeff (per year)
sigma_val <- 1/10
LT_emigr <- 1 # if set to 2 -> no LT emigration
flag_preval_decay <- T
# define parameters
params <- fcn_create_matrix(max_age=max_agelim,max_t_fromimmigr=70,age_bracket_size=5, 
              tot_imm=tot_immigr, # age_dist=age_distr,
        sigma_vect=rep(1/10,max_agelim/age_resol),
        emigr_rate=list(
                      slow=list(unlist(lapply(1:length(baseline_emigr_aggr), function(x)
                                    rep(baseline_emigr_aggr[x],c(3,rep(2,6),3)[x]))),
                                    rep(0,max_agelim/age_resol))[[LT_emigr]],
                      fast=unlist(lapply(1:length(baseline_emigr_aggr), function(x)
                        rep((-log(immigr_agedistrib_aggr$lt_prop)/5)[x],c(3,rep(2,6),3)[x]))) ),
        death_rates=c(sum(uk_death_rate_byage$deaths_per_person[1:2]*c(1/5,4/5)),
                      uk_death_rate_byage$deaths_per_person[3:(nrow(uk_death_rate_byage)-1)], 0.06, 0.18),
        decay_coeff=ifelse(flag_preval_decay,2.75,0), preval_uniform=F, 
        preval_max=1,preval_age_coeff=8)
params$last_yr <- 2019

# forcing fcn for age distrib
flag_dyn_agestruct <- T
if (!exists("dyn_age_distrib") & flag_dyn_agestruct) {
dyn_age_distrib <- lapply(unique(immigr_flows_agedistrib$EntryYear), 
                          function(yy) data.frame(year=yy,age_group=1:(max_agelim/age_resol),
                age_share=unlist(lapply(1:length(unique(immigr_agedistrib_aggr$agegroup)), 
                          function(n_age) 
                rep( 
                  (immigr_flows_agedistrib %>% mutate(value=I0*age_share) %>%
                       group_by(EntryYear,agegroup) %>% 
                       summarise(value=sum(value)) %>%
                       # mutate(tot=longterm_imm+shortterm_imm) %>%
                       group_by(EntryYear) %>% mutate(age_share=value/sum(value)) %>%
                       # filter(!is.na(age_share) & EntryYear < 2015) %>% 
                       filter(EntryYear %in% yy)
                   )$age_share[n_age], 
                c(3,rep(2,6),3)[n_age])/c(3,rep(2,6),3)[n_age]))) ) %>% 
  bind_rows()
}
plot_flag=F
if (plot_flag) {
  dyn_age_distrib %>%
ggplot(aes(x=year,y=age_share*100)) + geom_line() + # ,color=factor(age_group),group=age_group
    facet_wrap(~age_group,scales="free_y") + 
    theme_bw() + standard_theme # scale_y_log10() + 
  # 
#   immigr_flows_agedistrib %>% 
# ggplot(aes(x=EntryYear,y=age_share,color=Visa,group=Visa)) +
#     geom_line() + facet_wrap(~agegroup,scales = "free_y") + 
#     theme_bw() + standard_theme
  
}

# forcing function
fcn_dyn_agedistrib <- lapply(unique(dyn_age_distrib$age_group), 
                             function(x) approxfun(
              x=dyn_age_distrib$year[dyn_age_distrib$age_group %in% x]-(params$last_yr-params$max_t),
              y=dyn_age_distrib$age_share[dyn_age_distrib$age_group %in% x], rule=2) )
# include in parameters
params$dyn_age_dist <- T
params$forcing_age_distr <- fcn_dyn_agedistrib

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# time trend of total immigration volume
south_asian_immigr_1975_2015 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/south_asian_immigr_1975_2015.csv") %>%
  filter(agegroup %in% "All" & type %in% "inflow") %>%
  mutate(year=min(year,na.rm=T):max(year,na.rm=T),
         mean=as.numeric(mean)*1e3)
# plot(south_asian_immigr_1975_2015$year,south_asian_immigr_1975_2015$mean,type="b")

# Migrant Journey data
migrant_journey_totals <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India|Pakis|Bangl",Country) & EntryYear<2020) %>%
  group_by(EntryYear,Visa,Country) %>%
  summarise(value=unique(I0)) %>%
  group_by(EntryYear,Country) %>%
  summarise(value=sum(value))
# migrant journey all South Asia

# totals from Intern Pass T
India_immigration_1975_2000 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/India_immigration_1975_2000.csv")
# plot
if (plot_flag) {
  sel_var <- c("value","norm_val")[1]
all_immigr_sources <- bind_rows(
      south_asian_immigr_1975_2015 %>% 
                select(year,mean) %>% rename(value=mean) %>% mutate(name="South_Asia_IPS"),
      migrant_journey_totals %>% filter(Country %in% "India") %>% select(!Country) %>%
        rename(year=EntryYear) %>% mutate(name="India_MigrantJ"),
      migrant_journey_totals %>% group_by(EntryYear) %>% summarise(value=sum(value)) %>%
        rename(year=EntryYear) %>% mutate(name="South_Asia_MigrantJ"),
      immigration_1964_to_2019 %>% select(year,Non_EU) %>% 
        mutate(value=Non_EU*1e3) %>% select(!Non_EU) %>% mutate(name="Non-EU"),
  India_immigration_1975_2000 %>% mutate(value=value*1e3) %>% mutate(name="India_IPS")) %>%
  filter(!is.na(value)) %>%
  group_by(name) %>%
  mutate(norm_val=value/value[year==max(year)]) %>%
  filter(!grepl("Non",name)) 
all_immigr_sources %>%
ggplot(aes(x=year,y=get(sel_var)/ifelse(grepl("norm",sel_var),1,1e3),color=name)) + 
  geom_line() + geom_point() +
  xlab("") + ylab(ifelse(grepl("norm",sel_var),"normalised value","thousand ppl")) +
  scale_x_continuous(breaks=1964+c(0:11)*5,expand=expansion(0.01,0.01)) +
  theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"immigr_data_sources_absval.png"),
       width=44,height=22,units="cm")
}

immigration_1964_to_2019 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/immigration_1964_to_2019.csv")
# analyse EU/non-EU immigr
plot_flag = F
if (plot_flag) {
immigration_1964_to_2019 %>%
  pivot_longer(!year) %>%
  group_by(name) %>%
  mutate(norm_val=value/tail(value,1)) %>%
  filter(grepl("Non",name)) %>%
ggplot(aes(x=year,y=norm_val,color=name)) + geom_line() + 
  xlab("") + ylab("normalised value") +
  scale_x_continuous(breaks=1964+c(0:11)*5,expand=expansion(0.01,0.01)) +
  theme_bw() + standard_theme
# save
ggsave(paste0(folder_path,"immigr_trend_by_origin.png"),
       width=44,height=22,units="cm")
}

# trend of total immigration numbers
params$data_start_year <- 1975
# min(which(!is.na(immigration_1964_to_2019$Non_EU))) + min(immigration_1964_to_2019$year)
# normalised values
ratio_MigrJ_IPS <- (all_immigr_sources %>% select(!norm_val) %>% pivot_wider() %>% 
  filter(!is.na(South_Asia_MigrantJ) & !is.na(South_Asia_IPS)) %>% 
  summarise(MJ=sum(South_Asia_MigrantJ),IPS=sum(South_Asia_IPS),ratio=MJ/IPS))$ratio
fudge_factor_pre1980 <- c(rep(5,length(1975:1980)),rep(1,length(1981:2000)))
india_total_immigr <- c(
  India_immigration_1975_2000$value*1e3*ratio_MigrJ_IPS*fudge_factor_pre1980/
        migrant_journey_totals$value[migrant_journey_totals$Country %in% "India" & 
                            migrant_journey_totals$EntryYear==2019],
                        rep(NA,length(2001:2003)),
                        migrant_journey_totals$value[migrant_journey_totals$Country %in% "India"]/
                          migrant_journey_totals$value[migrant_journey_totals$EntryYear==2019 & 
                                                         migrant_journey_totals$Country %in% "India"])
india_total_immigr[is.na(india_total_immigr)] <- approx(
  x=which(!is.na(india_total_immigr)), 
  y=india_total_immigr[!is.na(india_total_immigr)],
  xout=seq_along(india_total_immigr))$y[is.na(india_total_immigr)]

use_first_val <- T
if (use_first_val){
    params$immigr_start_val <- india_total_immigr[1]
      # c(immigration_1964_to_2019$Non_EU[
  # min(which(!is.na(immigration_1964_to_2019$Non_EU)))]/tail(immigration_1964_to_2019$Non_EU,1))
    } else {
    params$immigr_start_val <- 0
}

immigr_trend <- approxfun(
  x=0:params$max_t,
  y=c( # before 1975
  rep(params$immigr_start_val,length.out=length((params$last_yr-params$max_t):(params$data_start_year-1))),
  india_total_immigr), rule=2)
# immigration_1964_to_2019$Non_EU[!is.na(immigration_1964_to_2019$Non_EU)]/tail(
#   immigration_1964_to_2019$Non_EU,1)
# plot
plot_flag=F
if (plot_flag) {
plot(1949:2019,immigr_trend(0:70),
     xlab="",ylab="immigration level (as prop. of 2019 value)",type="b")
}
# SOLVE ODE SYSTEM
solution_age_tfrom_imm <- ode(y=rep(0,nrow(params$inflow_vect)), times=0:params$max_t, 
                              func=linear_age_timefromimmigr_ODE, parms=params,
                              forcing_immigr=immigr_trend)

# cumulative case numbers
solution_age_tfrom_imm_aggr <- solution_age_tfrom_imm %>% data.frame() %>% 
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age=paste0("[",(agegroup-1)*age_resol,"-",agegroup*age_resol,")"),
         agegroup=ifelse(agegroup>16,17,agegroup),
         age=ifelse(agegroup>16,"80+",age)) %>%
  filter(time>=(params$max_t-12)) %>%
  group_by(n_t_imm,age,agegroup) %>%
  # INCIDENT cases: # [ppl in age/t-since group] x [progression rate]
  summarise(value=sum(value)*sigma_val) %>%
  ungroup() %>% arrange(n_t_imm,agegroup) %>%
  mutate(age=factor(age,levels=unique(age))) # filter(n_t_imm<10) %>%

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
  facet_wrap(~age_grp5,scales="free_y") +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("age AT immigr") + theme_bw() + 
  standard_theme + theme(legend.position="top")
# save
ggsave(paste0(folder_path,"cumul_cases_age_at_imm",
              ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),
              max(fudge_factor_pre1980),".png"),
       width=44,height=22,units="cm")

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
              max(fudge_factor_pre1980),".png"), width=44,height=22,units="cm")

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
# plot sums by age only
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
