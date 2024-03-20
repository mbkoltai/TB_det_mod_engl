### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Domestic prevalence model for source countries
#
# For immigration inflows we need to have proportion of 
# latent cases in the slow vs fast (latent; Ls and Lf) compartments.
# For this, we need a model of Ls/Lf prevalence
# in the country of origin (here India). 
# 
# below is a model of popul dynamics that can match age structure
# from 1950 we have estimates for: births + deaths-by-age-group + age-structure,
# so we use all these and could matcht the estimatee age struct
# before 1950 we don't have age-struct and age-stratified deaths,
# so I used the death rates needed to have the 1950 age distrib and
# the total population size is approx correct
#
# with these birth and death rates we then have 
# a S -> Ls/LF -> I -> 0
# fully dynamic model, to generate case rates

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
source("fcns/main_fcns.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source ETS/ONS data
source("ODEs/inflow_progr_immigr/ets_data_ons_denoms.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# load functions
source("ODEs/inflow_progr_immigr/create_functions.R")
# mortality calculation
source("ODEs/inflow_progr_immigr/mortality_calc.R")
(death_rate_per_yr %>% filter(year==2020 & age<90) %>% ungroup() %>% 
    select(year,age_group,rate_per_yr_aggr) %>% unique())$rate_per_yr_aggr

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("ODEs/inflow_progr_immigr/load_immigr_data.R")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6) # *5
# latent -> disease progression rate coeff (per year)
sigma_F_val <- 1/2
# years after immigration when fast emigration occurs
fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
source("ODEs/inflow_progr_immigr/construc_param_list.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# contact matrix
# UK_contact_matrix_sum <- readRDS("data/UK_contact_matrix_sum.RDS")
# library(socialmixr)
# contact_matrix(survey = ,countries = "India")
source("ODEs/inflow_progr_immigr/contact_matrix.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# pop dynamics

if (F) {
# popul structure 1950-2020 in India, Pakistan, Bangladesh, Sub-Sah Afr
pop_agestruct_since1950_4ethn_grps <- bind_rows(
  popF %>% select(!country_code) %>% filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
    pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="F"),
  popM %>% select(!country_code) %>% filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
    pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="M")) %>%
  group_by(name,age,year) %>%
  summarise(value=sum(value)) %>% rowwise() %>%
  mutate(year=as.numeric(year),
         age_dec=floor(as.numeric(strsplit(split = "-|\\+",age)[[1]][1])/10),
         age_intra_cat=ceiling((as.numeric(strsplit(split = "-|\\+",age)[[1]][1]) %% 10)/10)+1,
         age_dec=ifelse(age_dec<8,paste0(age_dec*10,"-",(age_dec+1)*10),"80+")) %>%
  group_by(name,year) %>% mutate(prop_total=value/sum(value)) 
# plot
pop_agestruct_since1950_4ethn_grps %>%
ggplot(aes(x=year,y=100*prop_total,group=age,color=factor(age_intra_cat))) + 
  geom_line() + facet_grid(name~age_dec,scales="free_y") + 
  labs(color="5-yr age group within bracket") + # scale_y_log10() +
  xlab("") + ylab("% total") + theme_bw() + 
  standard_theme + theme(legend.position="top")
# save
ggsave("output/ODEs/time_since_immigr/pop_dynamics_4groups.png",
                width=33,height=22,units="cm")
}

# popul before 1950
# birth rate before 1950: per 1000 pop rate
india_crude_birth_rate_hist <- read_csv(
  "data/demogr_migration_data/india_crude_birth_rate_historical.csv")
# hist popul
india_historical_popul <- "data/demogr_migration_data/india_historical_popul.csv" %>% 
  read_csv() %>% filter(year >= min(india_crude_birth_rate_hist$year) & year<1950) %>%
  mutate(pop_n=popul_million*1e6)
births_approx <- approx(x=india_crude_birth_rate_hist$year,
                        y=india_crude_birth_rate_hist$births_per_1000pop/1e3,
       xout=min(india_crude_birth_rate_hist$year):max(india_crude_birth_rate_hist$year))

# plot
if (F) {
plot(india_crude_birth_rate_hist$year,
     india_crude_birth_rate_hist$births_per_1000pop/1e3,
     type="b",ylab="births per person")
lines(births_approx$x,births_approx$y,col="red",type="b")
}

# what would be stationary distrib at 1950 birth+death rate?
# ageing matrix
K_age <- matrix(0,cntr_orig_params$n_age,cntr_orig_params$n_age)
diag(K_age) <- (-1/cntr_orig_params$d_age); diag(K_age)[cntr_orig_params$n_age] <- 0
for (k in 1:cntr_orig_params$n_age) {K_age[k,k-1] <- 1/cntr_orig_params$d_age}
# birth vector (from 1950)
cntr_orig_params$ann_births <- births_approx$y[births_approx$x>=1950]*(
  1e3*rowSums(cntr_orig_params$m_india_agestruct))
# infer death rates to get stationary age structure
v_death_stat <- (c(cntr_orig_params$ann_births[1],rep(0,cntr_orig_params$n_age-1)) + 
  K_age %*% (cntr_orig_params$m_india_agestruct[1,]*1e3) )/(
    cntr_orig_params$m_india_agestruct[1,]*1e3)
# is this the right age distr?
# (solve(K_age - diag(c(v_death_stat))) %*% (
# -c(cntr_orig_params$ann_births[1],rep(0,cntr_orig_params$n_age-1)))) 
#

# lets try having the same age struct as %s but starting from 1980 absolute value
if (F) {
back_calc_pop = matrix(0,nrow=length(1880:1949), ncol=cntr_orig_params$n_age)
back_calc_pop[1,] = india_historical_popul$pop_n[1]*(cntr_orig_params$m_india_agestruct[1,]/
                                   sum(cntr_orig_params$m_india_agestruct[1,]))
for (k_yr in ((1882:1950)-1880)) {
  birth_scale <- ifelse(k_yr<50,1.1,ifelse(k_yr<63,1.2,1.33))
  dx_dt <- (K_age-diag(c(v_death_stat))) %*% back_calc_pop[k_yr-1,]  + 
    c((india_historical_popul$pop_n*births_approx$y[
      births_approx$x %in% 1881:1950])[k_yr]*birth_scale,rep(0,cntr_orig_params$n_age-1) )
  back_calc_pop[k_yr,] = back_calc_pop[k_yr-1,] + dx_dt
}
# comparison total pop
plot(1881:1950,rowSums(back_calc_pop)/1e6,
     xlab="year",ylab="million ppl",ylim=c(0,380),type="b")
lines(1881:1949,india_historical_popul$popul_million[
  india_historical_popul$year %in% 1881:1949],col="red")
points(1950,sum(cntr_orig_params$m_india_agestruct[1,])/1e3,col="blue")
# pop size
ggsave("output/ODEs/time_since_immigr/India_pop_size_pre1950.png",
       width=33,height=22,units="cm")

# age distrib dynamics
if (F) {
data.frame(time=1880:1949,back_calc_pop/1e6) %>% # /rowSums(back_calc_pop)
  pivot_longer(!time) %>% mutate(name=as.numeric(gsub("X","",name))*2.5) %>%
ggplot(aes(x=time,y=value)) + facet_wrap(~name,scales="free_y") +
    geom_line() + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),
          value=cntr_orig_params$m_india_agestruct[1,]/1e3)) + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),value=1),color=NA) +
    ylab("million ppl") + scale_y_continuous(limits=c(0,NA)) + theme_bw() 
# ggsave("output/ODEs/time_since_immigr/india_domestic/pre1950_back_calc_pop.png",
#         width=33,height=16,units="cm")
}

# comparison of age struct (millions) to 1950 data
plot((1:36)*2.5,cntr_orig_params$m_india_agestruct[1,]/1e3,
     xlab="age",ylab="million ppl",ylim=c(0,38),type="b")
lines((1:36)*2.5,c(tail(back_calc_pop,1))/1e6,type="b",col="red",cex=1/2)
# this ~ gives us 1950 age struct and the total popul size too
}

# before 1950 we have no death rates, 
# we use the rates to result in 1950
cntr_orig_params$sim_start_yr <- 1881
cntr_orig_params$agestr_data_start_yr <- 1950
cntr_orig_params$n_switch_yr <- cntr_orig_params$agestr_data_start_yr - 
                                  cntr_orig_params$sim_start_yr
cntr_orig_params$death_rate_1950 <- c(v_death_stat)
cntr_orig_params$birth_rate_pre1950 <- india_historical_popul$pop_n*births_approx$y[
                                          births_approx$x %in% 1881:1950]
# popul dynamics
# simul
pop_dyn <- matrix(0,nrow=length(1881:2020),ncol=cntr_orig_params$n_age) 
pop_dyn[1,] <- india_historical_popul$pop_n[india_historical_popul$year %in% 1881]*(
  cntr_orig_params$m_india_agestruct[1,]/sum(cntr_orig_params$m_india_agestruct[1,]))
for (t_k in 2:nrow(pop_dyn)) {
  pop_dyn[t_k,] <- pop_dyn[t_k-1,] + deriv_pop_struct(time=t_k,
                        state_vars=pop_dyn[t_k-1,], pop_params=cntr_orig_params)
}

# plot
if (F) {
bind_rows(data.frame(
  cntr_orig_params$m_india_agestruct/1e3,
            year=1949+(1:nrow(cntr_orig_params$m_india_agestruct)),type="data"),
          data.frame(pop_dyn/1e6,year=1880+(1:nrow(pop_dyn)),type="model")) %>%
  pivot_longer(!c(year,type),names_to = "agegroup") %>%
  mutate(agegroup=2.5*as.numeric(gsub("X","",agegroup))) %>%
ggplot(aes(x=year,y=value,color=type,group=type)) +
  geom_point(aes(size=ifelse(type %in% "data",1/30,NA)),shape=21,show.legend = F) +  
  geom_line(aes(linewidth=ifelse(type %in% "data",NA,1/30)),show.legend = F) + 
  scale_size_continuous(range = c(0,1)) + scale_linewidth_continuous(range = c(0,1)) +
  facet_wrap(~agegroup,scales="free_y") + xlab("") + ylab("million") +
  theme_bw() + standard_theme + theme(strip.text=element_text(size=9),
    axis.text.x=element_text(size=12),axis.text.y=element_text(size=10))
# save
ggsave("output/ODEs/time_since_immigr/india_domestic/age_struct_model_data.png",
       width=33,height=16,units="cm") 
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# prevalence in CoB

# plot: changing death rates
if (F) {
cntr_orig_params$m_india_deaths_by_age %>%
  as.data.frame() %>% mutate(time=row_number()+1949) %>%
  pivot_longer(!time,names_to="agegroup") %>%
  mutate(agegroup=2.5*as.numeric(gsub("V","",agegroup))) %>%
ggplot(aes(x=time,y=value)) + facet_wrap(~agegroup,scales="free_y") +
  xlab("") + ylab("per capita annual death rate") +
  scale_y_continuous(limits=c(0,NA)) + geom_line() + theme_bw()
}

# with contact structure
time_step <- 1/12
t_max <- nrow(pop_dyn)*(1/time_step)
# order of state variables: S, Ls, Lf, I
cntr_orig_params$model_type <- c("ode","dde")[2]
cntr_orig_params$m_pop_dyn <- pop_dyn
init_dde_sol <- matrix(0,nrow=t_max,ncol=cntr_orig_params$n_age*4)
# initial condition
for (k in 1:(1/time_step)) {
  init_dde_sol[k,1:cntr_orig_params$n_age] <- round(pop_dyn[1,])
  init_dde_sol[k,(1:cntr_orig_params$n_age)+3*cntr_orig_params$n_age] <- 1e3   }
# SIMUL
tic()
for (t_k in ((1/time_step)+1):t_max ) {
  t_val <- floor(t_k/(1/time_step))
  init_dde_sol[t_k,] <- init_dde_sol[t_k-1,] + time_step*deriv_fast_slow_latent_contacts_extFoI(
    time=t_val,state_vars=init_dde_sol[t_k-1,],
    pop_params=cntr_orig_params,C_M=cont_matr) }
toc()

# popul norm
cntr_orig_latents_pop_norm <- left_join(
  init_dde_sol %>% as.data.frame() %>% filter(row_number() %% 12==1) %>%
    mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),
           var_name=c("S","L_s","L_f","I")[ceiling(agegroup/cntr_orig_params$n_age)],
           agegroup=agegroup-(ceiling(agegroup/cntr_orig_params$n_age)-1)*cntr_orig_params$n_age),
  cntr_orig_params$m_pop_dyn %>% 
    as.data.frame() %>% mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup",values_to="pop") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),pop=pop) ) %>%
  mutate(perc_pop=value/pop,perc_pop=ifelse(perc_pop>1,NA,perc_pop))

# prevalence dynamics
if (F) {
  # in abs numbers
cntr_orig_latents_pop_norm %>%
  ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) + 
    geom_line() + facet_wrap(~var_name,scales="free_y") + xlab("") + ylab("million") +
    theme_bw() + standard_theme
  # save
  ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dynamics_dde.png",
         width=33,height=16,units="cm") 
  
# as % of popul
cntr_orig_latents_pop_norm %>%
ggplot(aes(x=time,y=perc_pop,group=agegroup,color=agegroup)) + geom_line() +
  facet_wrap(~var_name,scales="free_y") + theme_bw()
# save
ggsave("output/ODEs/time_since_immigr/india_domestic/prevalence_dde_test.png",
       width=33,height=16,units="cm") 
}

# plot prevalences at given time point
if (F) {
png(paste0(
  "output/ODEs/time_since_immigr/india_domestic/contact_matrix/Ls_Lf_prevalence_",
           1880+t_sel,".png"),width=22,height=16,res=120,units="cm")
t_sel=nrow(init_dde_sol)
# variable order: c("S","Ls","Lf","I")
ll <- lapply(1:3, function(x) 100*init_dde_sol[t_sel,(1:cntr_orig_params$n_age)+
              x*cntr_orig_params$n_age]/cntr_orig_params$m_pop_dyn[t_sel/12,])
y_max <- lapply(ll, max)
par(mfrow=c(1,2))
plot((1:36)*2.5, ll[[1]], xlab="Age",ylab="% Ls",type="b",
     ylim=c(0,lapply(ll,max)[[1]]*1.05))
plot((1:36)*2.5,ll[[2]],col="blue",type="b",ylab="% L_f (blue), I",
     ylim=c(0,lapply(ll, max)[[2]]*1.05),xlab="age")
# lines((1:36)*2.5,ll[[3]], col="red",type="b")
abline(v=25, col="black", lty = 2, lwd = 2)
title(paste0("prevalences in ",1880+t_sel/12," (India)"),
      outer=TRUE,line=(-3),cex.main=1.2)
dev.off()
}

# sol_latent_fast_slow_decl_foi <- cntr_orig_latents_pop_norm %>%
#   filter(time>1970 & var_name %in% c("L_s","L_f")) %>%
#   rename(year=time,age_num=agegroup,L_type=var_name,rate_per_cap=perc_pop) %>%
#   mutate(time=year-1970,age=paste0("[",(age_num-1)*cntr_orig_params$d_age,",",
#                 age_num*cntr_orig_params$d_age,")")) %>%
#   relocate(year,.after=time) %>% relocate(c(age_num,L_type,value),.after = age) %>%
#   relocate(c(pop,rate_per_cap),.after = last_col())
# 
# print(paste0("sol_latent_fast_slow_decl_foi: ",
#              paste0(dim(sol_latent_fast_slow_decl_foi),collapse = " ")))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# joint model of cntr of origin AND immigration

# create matrix for results
time_step <- 1/4
t_max <- nrow(pop_dyn)*(1/time_step)
joint_dde_sol <- matrix(0,ncol=cntr_orig_params$n_age*4+params$n_dim*2,nrow=t_max)
# init cond
for (k in 1:(1/time_step)) {
  joint_dde_sol[k,1:cntr_orig_params$n_age] <- round(pop_dyn[1,])
  joint_dde_sol[k,(1:cntr_orig_params$n_age)+3*cntr_orig_params$n_age] <- 1e3 
}

tic()
for (t_k in ((1/time_step)+1):t_max ) {
  t_val <- floor(t_k/(1/time_step))
  joint_dde_sol[t_k,] <- joint_dde_sol[t_k-1,] + 
    time_step*deriv_fast_slow_joint_CoB_domestic(
      time=t_val,state_vars=joint_dde_sol[t_k-1,],
      pop_params=c(cntr_orig_params,
                   list(t_step=time_step,n_dim=params$n_dim,
                        data_start_year=params$data_start_year,
                        K_progr_slow=params$K_progr_slow,
                        K_progr_fast=params$K_progr_fast,
                        K_age=params$K_age,K_emigr=params$K_emigr,
                        K_death=params$K_death,
                        fcn_inflow_total_volumes=params$fcn_inflow_total_volumes)),
      C_M=cont_matr)
}
toc()

# check country of origin prevalence
t_sel <- nrow(joint_dde_sol)
ll <- lapply(1:3, function(x) 100*joint_dde_sol[t_sel,(1:cntr_orig_params$n_age)+
            x*cntr_orig_params$n_age]/cntr_orig_params$m_pop_dyn[t_sel/(1/time_step),])
y_max <- lapply(ll, max)
par(mfrow=c(1,2))
plot((1:36)*2.5, ll[[1]], xlab="Age",ylab="% Ls",type="b",
     ylim=c(0,lapply(ll,max)[[1]]*1.05))
plot((1:36)*2.5,ll[[2]],col="blue",type="b",ylab="% L_f (blue), I",
     ylim=c(0,lapply(ll, max)[[2]]*1.05),xlab="age")

# check country-of-origin dynamics
left_join(
  joint_dde_sol[,1:(4*cntr_orig_params$n_age)] %>% 
    as.data.frame() %>% filter(row_number() %% (1/time_step)==1) %>%
    mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),
           var_name=c("S","L_s","L_f","I")[ceiling(agegroup/cntr_orig_params$n_age)],
           agegroup=agegroup-(
             ceiling(agegroup/cntr_orig_params$n_age)-1)*cntr_orig_params$n_age),
  cntr_orig_params$m_pop_dyn %>% 
    as.data.frame() %>% mutate(time=1881+row_number()) %>%
    pivot_longer(!time,names_to="agegroup",values_to="pop") %>% 
    mutate(agegroup=as.numeric(gsub("V","",agegroup)),pop=pop) ) %>%
  mutate(perc_pop=value/pop,
         perc_pop=ifelse(perc_pop>1,NA,perc_pop)) %>%
ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) + 
    geom_line() + facet_wrap(~var_name,scales="free_y") + xlab("") + ylab("million") +
    theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dynamics in England
incid_age_tfrom_imm <- joint_dde_sol[,-(1:(4*cntr_orig_params$n_age))] %>% # 
  data.frame() %>% mutate(time=row_number()*time_step,
                          year=time+cntr_orig_params$sim_start_yr) %>%
  filter(year>=1975 & time %% 1 == 0) %>%
  pivot_longer(!c(time,year)) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)) - 
           ifelse(as.numeric(gsub("X","",name))<=params$n_dim,0,1)*params$n_dim,
         n_t_imm=ceiling(var_num/(params$n_age))*age_resol,
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5),
         L_type=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,"L_s","L_f"),
         # convert prevalence to incidence - consider time steps too!!
         value=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,
                      value*cntr_orig_params$sigma_S[agegroup],
                      value*cntr_orig_params$sigma_F)) %>%
  relocate(value,.after=last_col() ) %>%
  group_by(time,year,n_t_5yr,age_5yr,L_type) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=ifelse(age_5yr>=max_agelim/5,"85+",age),
         age=factor(age,levels=unique(age))) %>%
  relocate(age,.after=age_5yr) %>% relocate(year,.after=time)

# plot by age AND t-since-imm
if (F) {
  xx_ets <- ETS_time_since_entry_aggr %>% select(!age) %>%
    filter(grepl("India",ethgrp)) %>% 
    rename(age=age_grp5,n_t_5yr=yr_since_imm) %>%
    mutate(age=as.character(age),age=gsub("-",",",age),
           age=ifelse(age_grp5_num+1<=3,"<15",age),
           age=ifelse(age_grp5_num+1>15,"75+",age)) %>%
    group_by(year,age,n_t_5yr) %>% 
    summarise(value=sum(n)) 
  
# only by t-since-entry
bind_rows(incid_age_tfrom_imm %>%
              group_by(n_t_5yr,year) %>%
              summarise(value=sum(value),type="model"),
            xx_ets %>% group_by(n_t_5yr,year) %>%
              summarise(value=sum(value),type="ETS") ) %>%
    filter(year %in% c(2006:2018)) %>%
ggplot(aes(x=n_t_5yr,y=value,color=type)) +
    facet_wrap(~year,scales = "free") + # 
    geom_line(aes(linewidth=type)) + geom_point(aes(size=type),alpha=1/2) + 
    scale_linewidth_manual(values=c(0,2/3)) + scale_size_manual(values=c(2,0)) +  
    scale_color_manual(values=c("red","black")) + scale_y_log10() +
    xlab("yrs since entry") + ylab("n cases") + labs(color="",linewidth="",size="") +
    theme_bw() + standard_theme
  # save
  # ggsave(paste0(folder_path,"annualcases_by_tsinceimm.png"), 
  #        width=44,height=22,units="cm")
}

df_modelled_rates <- left_join(
  incid_age_tfrom_imm %>% 
    mutate(time=time-min(incid_age_tfrom_imm$time),
           year=time+params$data_start_year,
           pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
    filter(year %in% c(2011,2018)),
  pop_age_tfrom_imm %>% rename(pop=value) %>%
    mutate(year=time+params$data_start_year) %>%
    filter(year %in% c(2011,2021)) %>%
    mutate(pop_data=ifelse(year<=2012,"ONS2011","ONS2021")),
  by=c("pop_data","n_t_5yr","age_5yr","age")) %>%
  # filter(age_5yr>2) %>%  # rate=1e5*value/pop
  # relocate(year,.before=time)  %>%
  group_by(age,pop_data) %>%
  summarise(value=sum(value),population=sum(pop[L_type %in% "L_s"])) %>%
  mutate(rate_per_pop=1e5*value/population,source="model") 

# absolute numbers
df_modelled_rates %>% 
ggplot(aes(x=age,y=value,color=source,group=1)) + # ,color=factor(year)
  facet_wrap(~pop_data) +
  geom_line() + geom_point(shape=21,size=2) +
  geom_line(aes(group=year),data=ets_input %>% filter(grepl("number",vartype)),
            alpha=1/3,linetype="dashed") + 
  geom_point(data=ets_input %>% filter(grepl("number",vartype)),size=3,alpha=2/3) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(0.02,0.01)) + # scale_y_log10() + # 
  ggtitle("foreign-born Indians: number of cases in 2011 and 2018") +
  scale_color_manual(values = c("red","black")) +
  xlab("") + ylab("") + labs(color="",linetype="") + 
  theme_bw() + standard_theme # + theme(legend.position="top")
# save
if (F) {
ggsave(paste0(folder_path,"annual_cases_agedep_progr_model_data.png"),
       width=44,height=30,units="cm")
}

# abs numbers, pop, case rate per capit
df_modelled_rates %>%
  rename(`rate/100k`=rate_per_pop,`number of cases`=value) %>%
  pivot_longer(c(`rate/100k`,`number of cases`,population),names_to="vartype") %>%
  mutate(vartype=factor(vartype,levels=c("rate/100k","number of cases","population")),
         plot_name=paste0(vartype," (",pop_data,")")) %>%
  ggplot(aes(x=age,y=value,color=source,group=1)) + # ,color=factor(year)
  # facet_grid(vartype~pop_data,scales="free_y") + # L_type
  facet_wrap(~plot_name,nrow=3,scales = "free_y") +
  geom_line() + geom_point(shape=21,size=2) +
  geom_line(aes(group=year),data=ets_input,alpha=1/3) + 
  geom_point(data=ets_input,size=3,alpha=2/3) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(0.02,0.01)) + # scale_y_log10() + # 
  ggtitle("India TB case rates: ETS data vs model, 2011 & 2018/19") +
  scale_color_manual(values = c("red","black")) +
  xlab("") + ylab("") + labs(color="",linetype="") + 
  theme_bw() + standard_theme # + theme(legend.position="top")
# ggsave
if (F) {
  ggsave(paste0(folder_path,"annual_cases_rates_agedep_progr_model_data.png"),
         width=44,height=30,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# process output, calculate rates per pop
# sol_latent_fast_slow_decl_foi <- left_join(
#   dde_sol_Ls_Lf %>% data.frame() %>% mutate(time=0:70) %>% pivot_longer(!time) %>%
#             mutate(
#               age_num=as.numeric(gsub("X","",name)) %% cntr_orig_params$n_age,
#               age_num=ifelse(age_num==0,cntr_orig_params$n_age,age_num),
#               L_type=ifelse(ceiling(as.numeric(
#                 gsub("X","",name))/cntr_orig_params$n_age)==1,"L_s","L_f"),
#               age=paste0("[",(age_num-1)*cntr_orig_params$d_age,",",
#                          age_num*cntr_orig_params$d_age,")")) %>%
#             mutate(age=factor(age,levels=unique(age)),year=time+1950) %>%
#             relocate(year,.after=time) %>% relocate(c(L_type,value),.after = age),
#   data.frame(year=1950:2020,matr_india_agestruct) %>%
#     pivot_longer(!year,values_to = "pop") %>%
#     mutate(age_num=as.numeric(gsub("X","",name))) %>% select(!name) )  %>%
#   mutate(rate_per_cap=value/pop)

# # n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
# # inspect
# if (F) {
# View(sol_latent_fast_slow_decl_foi %>% 
#           select(!c(name,age_num,pop,value,time)) %>% 
#           pivot_wider(names_from=L_type,values_from=rate_per_cap) )    }
# 
# # plot L_s and L_f rates (% pop), by age groups
# # x:time, y: rates, connected by age groups (across years)
# if (F){
# sol_latent_fast_slow_decl_foi %>%
# ggplot(aes(x=year,y=100*rate_per_cap,group=L_type,color=L_type)) + 
#   facet_wrap(~age) + geom_line() + 
#   xlab("") + ylab("% of pop latent") +
#   scale_y_log10(limits=c(NA,100)) + 
#   theme_bw() + standard_theme
# # save
# ggsave(paste0(dom_folder,"Ls_Lf_rates_1950_2020_age_distrib.png"),
#        width=33,height=22,units="cm")
# }
# 
# if (F) {
#   # x:time, y: rates, connected by YEARS (across agegroups), facets: L_type
# sol_latent_fast_slow_decl_foi %>%
#   filter(year %in% c(1950+(0:3)*20,2019)) %>% # mutate(age_year=paste0(age,"_",year)) %>%
# ggplot(aes(x=age,y=100*rate_per_cap,color=factor(year),group=year)) + 
#   facet_wrap(~L_type,scales="free_y") + 
#   geom_point() + geom_line() +
#   # geom_point(data=data.frame(year=1950,L_type=c("L_s","L_f"),
#   #                            rate_per_cap=0,age="[0,5)"),color=NA) +
#   scale_color_manual(values=colorRampPalette(colors=c("blue","red"))(
#     length(c(1950+(0:3)*20,2019)))) +
#   xlab("") + ylab("% of pop latent") + # scale_y_log10() + 
#   theme_bw() + standard_theme #  + theme(legend.position="top")
# # save
# ggsave(paste0(dom_folder,"Ls_Lf_preval_rates_age_distrib_byyears.png"),
#          width=33,height=22,units="cm")
# }
# 
# if (F) {
#   # ALL LATENTS 
# sel_var <- c("rate_per_cap","incid_per_100k")[2]
# # x:time, y: rates, connected by YEARS (across agegroups), facets: L_type
# sol_latent_fast_slow_decl_foi %>% 
#   filter(year %in% c(seq.default(1950,2010,by=10),2019)) %>% rowwise() %>% 
#   mutate(incid_per_100k=1e5*rate_per_cap*ifelse(L_type %in% "L_s",
#                 cntr_orig_params$sigma_S[age_num],cntr_orig_params$sigma_F)) %>%
# ggplot(aes(x=age,y=ifelse(grepl("rate",sel_var),100,1)*get(sel_var),
#            fill=factor(L_type),group=L_type)) + 
#   facet_wrap(~year) + # ,scales="free_y"
#   geom_area(position = "stack") +
#   xlab("") + ylab(ifelse(grepl("rate",sel_var),"% of pop latent","cases per 100k pop")) + 
#   scale_x_discrete(expand=expansion(0.01,0),breaks=show_every_nth(n=3)) + 
#   theme_bw() + standard_theme
#   # save
#   ggsave(paste0(dom_folder,"Ls_Lf_",sel_var,"_age_distrib_byyears.png"),
#          width=33,height=22,units="cm")
#   
# # L_t incid
# sol_latent_fast_slow_decl_foi %>%
#   filter(year %in% c(seq.default(1950,2010,by=20),2019) ) %>% 
#   rowwise() %>%
#   mutate(incid_cases=value*ifelse(
#            L_type %in% "L_s",cntr_orig_params$sigma_S[age_num],cntr_orig_params$sigma_F)) %>%
#   group_by(age,year) %>%
#   summarise(incid_per_100k=1e5*sum(incid_cases)/unique(pop)) %>%
# ggplot(aes(x=age,y=incid_per_100k,color=factor(year),group=year)) + 
#     geom_line() + geom_point() +
#     scale_color_manual(values=colorRampPalette(colors=c("blue","red"))(
#       length(c(seq.default(1950,2010,by=20),2019)))) +
#     xlab("") + ylab(ifelse(grepl("rate",sel_var),"% of pop latent","cases per 100k pop")) + 
#     scale_x_discrete(expand=expansion(0.01,0)) + theme_bw() + standard_theme
# # save
# ggsave(paste0(dom_folder,"Lt_incid_age_distrib_byyears.png"),
#        width=33,height=22,units="cm")
# }
# 
# if (F) {
# # age distrib changing in time (x:age groups, y: rates, color: time, facets: Ls/Lf)
# sol_latent_fast_slow_decl_foi %>%
#   filter(year %% 10 == 0) %>% # mutate(age_year=paste0(age,"_",year)) %>%
# ggplot(aes(x=age,y=100*rate_per_cap,color=year,group=year)) + 
#   facet_wrap(~L_type,scales="free_y",nrow=2) + 
#   geom_point(position=position_dodge(width=0.8),alpha=1/2) + 
#   geom_line(aes(x=as.numeric(age)-0.4+(year-1950)/(70/0.8),group=age)) +
#   xlab("") + ylab("% of pop latent") + # scale_y_log10() + 
#   theme_bw() + standard_theme #  + theme(legend.position="top")
# # save
# ggsave(paste0(dom_folder,"Ls_Lf_rates_1950_2020_age_distrib_shift.png"),
#        width=33,height=22,units="cm")
# }
# 
# # # plot L_s/L_f ratio, by age groups
# if (F){
# sol_latent_fast_slow_decl_foi %>% select(!c(name,pop,rate_per_cap)) %>% 
#   pivot_wider(names_from=L_type) %>% mutate(ratio_Ls_Lf=L_s/L_f) %>%
# ggplot(aes(x=year,y=ratio_Ls_Lf,group=age,color=age_num)) +
#   geom_line() + xlab("") + ylab("L_s/L_f ratio") + 
#   scale_y_log10(breaks=round(10^seq.default(0,2,length.out=10))) + 
#   theme_bw() + standard_theme #
# # save
# ggsave(paste0(dom_folder,"Ls_Lf_ratio_1950_2020_age_distrib.png"),
#        width=33,height=22,units="cm")
# }

### ### ### ### ### ### 
# Model below is a catalytic model with declining FoI,
# and susceptible population modelled as ~
# [total population per age group] x exp(-alpha_age*i_age_group)*exp(-foi)
# rate of infections ~ susceptibles*foi.
# progression from latents to disease is constant by age for fast,
# and (can be set to) higher for age groups above 60
#
# ODE system with two latent classes, 
# time-dependent FoI, pop sizes as external input


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# with time-varying FoI
# rate of decline for FoI (FoI(t) = exp(-(cntr_orig_params$alpha_time)*t/70) )
# cntr_orig_params$alpha_time=1/3
# as init value we use the equil distrib from previous simul (`init_equil`)
# dde_sol_Ls_Lf <- matrix(0,nrow=71,ncol=cntr_orig_params$n_age*2)
# dde_sol_Ls_Lf[1,] <- init_dde_sol[nrow(init_dde_sol),]
# tic()
# for (t_k in 2:71) {
#   dde_sol_Ls_Lf[t_k,] <- dde_sol_Ls_Lf[t_k-1,] + deriv_fast_slow_latent_ext_FoI(
#     time=t_k,state_vars=dde_sol_Ls_Lf[t_k-1,], pop_params=cntr_orig_params)  }
# toc()
# # tic(); ode_sol_Ls_Lf <- ode(y=(init_equil %>% filter(time==max(time)))$value, 
# #                      times=0:cntr_orig_params$t_max,
# #                      func=ode_fast_slow_latent_exp_FoI, parms=cntr_orig_params); toc()


# convert to datafr, add pop sizes
# init_equil <- left_join(
#   init_dde_sol[,1:(2*cntr_orig_params$n_age)] %>% data.frame() %>% 
#     mutate(time=0:(nrow(init_dde_sol)-1)) %>% pivot_longer(!time) %>% 
#     mutate(age_num=as.numeric(gsub("X","",name)) %% cntr_orig_params$n_age,
#            age_num=ifelse(age_num==0,cntr_orig_params$n_age,age_num),
#            L_type=ifelse(ceiling(as.numeric(gsub("X","",name))/
#                                    cntr_orig_params$n_age)==1,"L_s","L_f"),
#            age=paste0("[",(age_num-1)*cntr_orig_params$d_age,",",
#                       age_num*cntr_orig_params$d_age,")"),
#            age=factor(age,levels=unique(age)),year=time+1950) %>%
#     relocate(year,.after=time) %>% relocate(c(L_type,value),.after=age),
#   data.frame(age_num=rep(1:cntr_orig_params$n_age,2),
#              pop=rep(matr_india_agestruct[1,],2),
#              L_type=unlist(lapply(c("L_s","L_f"), 
#                                   function(x) rep(x,cntr_orig_params$n_age))) ),
#   by=c("age_num","L_type")) %>%
#   mutate(rate_per_cap=value/pop)
# 
# # plot L_s, L_f dynamics
# # plot_flag=F
# if (F){
#   # dynamics of rates
#   init_equil %>% filter(time>1) %>%
#     ggplot(aes(x=year,y=rate_per_cap*100,group=L_type,color=L_type)) + 
#     geom_line() + # geom_point() + 
#     facet_wrap(~age) + 
#     xlab("") + ylab("% latent (of pop. group)") + scale_y_log10(limits=c(NA,1e2)) + 
#     theme_bw() + standard_theme
#   
#   # plot final distrib
#   init_equil %>% filter(time==max(time,na.rm=T)) %>%
#     group_by(age) %>% 
#     mutate(ratio_slow_fast=ifelse(L_type %in% "L_s",
#                                   value[L_type %in% "L_s"]/value[L_type %in% "L_f"],NA)) %>%
#     select(age,L_type,rate_per_cap,ratio_slow_fast) %>% 
#     rename(`percentage latent`=rate_per_cap) %>%
#     pivot_longer(c(`percentage latent`,ratio_slow_fast)) %>%
#     ggplot(aes(x=age,y=value*ifelse(grepl("percentage",name),100,1),group=L_type,color=L_type)) + 
#     geom_line() + geom_point() + facet_wrap(~name,scales="free_y") + 
#     xlab("") + ylab("") + scale_y_log10(breaks=round(10^((0:4)/2),1)) + # limits=c(NA,1)
#     theme_bw() + standard_theme
#   # save
#   if (F) {
#     # pF0.3_FoI0.01_sigmaS0.01
#     dom_folder <- paste0("output/ODEs/time_since_immigr/india_domestic/pF_",
#                          cntr_orig_params$p_F,"_FoIinit",
#                          cntr_orig_params$foi_init,"_sigmaS",cntr_orig_params$sigma_S_val,"/")
#     ggsave(paste0(dom_folder,"Ls_Lf_ratio_fixed_age_distrib_1950.png"),
#            width=33,height=16,units="cm") 
#   }
#
#
  # # plot L_s, L_f ratio dynamics
  # init_equil %>% select(!c(rate_per_cap,pop,name)) %>% filter(time>0) %>%
  #   pivot_wider(names_from = L_type,values_from = value) %>%
  #   mutate(ratio=L_s/L_f) %>%
  #   ggplot(aes(x=year,y=ratio,group=age,color=age_num)) + geom_line() + # facet_wrap(~age) + 
  #   xlab("") + ylab("prop. latent") + scale_y_continuous(limits=c(0,NA),breaks=(0:15)*10) + 
  #   theme_bw() + standard_theme
  #     }
# 
# 
# n_birth <- read_csv("data/crude-birth-rate.csv") %>% 
#   filter(Entity %in% "India" & Year<2021) %>% select(!Code) %>%
#   rename(rate_per_1000=`Birth rate - Sex: all - Age: all - Variant: estimates`) %>%
#   mutate(pop_in_1000s=rowSums(cntr_orig_params$m_india_agestruct),
#          n_birth=rate_per_1000*pop_in_1000s)  
# # number births
# plot(n_birth$n_birth,ylim = c(0,2.9e7))
# # births/1000 pop
# # india_crude_birth_rate_historical <- read_csv(
# #         "data/demogr_migration_data/india_crude_birth_rate_historical.csv")
# # plot(india_crude_birth_rate_historical$year,
# #      india_crude_birth_rate_historical$births_per_1000pop,col="red")
# lines(1950:2020,n_birth$rate_per_1000)

# # popul age structure
# (cntr_orig_params$m_india_agestruct/rowSums(cntr_orig_params$m_india_agestruct)) %>%
#   as.data.frame() %>% mutate(time=row_number()+1949) %>%
#   pivot_longer(!time,names_to = "agegroup") %>%
#   mutate(agegroup=as.numeric(gsub("V","",agegroup))) %>%
# ggplot(aes(x=time,y=value*100)) + facet_wrap(~agegroup,scales="free_y") +
#   geom_line() + scale_y_continuous(limits=c(0,NA)) + theme_bw()

# deSOLVE
# cntr_orig_params$model_type="ode"
# tic(); 
# xx <- ode(y=init_dde_sol[1,],times=1:71,func=deriv_fast_slow_latent_contacts_extFoI,
#     parms=cntr_orig_params); toc()
# 
# xx %>% as.data.frame() %>% pivot_longer(!time,names_to = "agegroup") %>%
#   mutate(var_name=c("S","Ls","Lf","I")[ceiling(as.numeric(agegroup)/36)]) %>%
# ggplot(aes(x=time,y=value/1e6,group=agegroup,color=as.numeric(agegroup))) + 
#   geom_line() + facet_wrap(~var_name,scales="free_y") + xlab("") + ylab("million") +
#   theme_bw() + standard_theme

# calculating popul backwards (this doesnt work bc of instability)
# x(t) = inverse(I + K_age - K_death(t))*(x(t+1) - birth(t))
# if (F) {
# xx <- solve(diag(cntr_orig_params$n_age)+K_age-
#             diag(cntr_orig_params$m_india_deaths_by_age[1,])) %*% (
#   matrix(pop_dyn[2,]-c(n_birth$n_birth[1],rep(0,cntr_orig_params$n_age-1)) ,ncol=1) )
# # compare
# rbind(t(xx),pop_dyn[2,])
# plot(xx,type="b",ylim=c(0,max(xx)*1.1)); lines(pop_dyn[2,],type="b",col="red")
# }


# flag_preval_decay <- T
# decay coeff estimate:
# https://www.thelancet.com/journals/laninf/article/PIIS1473-3099(18)30625-X/fulltext
# estimates -1.7%/yr for 1990-2006, -1.8%/yr decay for 2006-2016
# prod(c(rep((100-1.7)/100,16), rep((100-1.8)/100,10))) -> 63.38% of init value
# -(params$max_t/26)*log(0.6338276) -> coeff=1.227634
# sigma_S_vect


# FORCE OF INFECTION
# source("ODEs/inflow_progr_immigr/foi_estimates.R")
# v_foi <- list(ARI_dodd2016,pred_nls/pred_nls[1])[[1]]
# if (any(is.na(v_foi))) {
#   # from https://ourworldindata.org/grapher/incidence-of-tuberculosis-sdgs
#   v_foi[is.na(v_foi)] <- tail(v_foi[!is.na(v_foi)],1)*c(217,208,202,197)/225
# }

# ODE system
# ode_fast_slow_latent_exp_FoI <- function(time, state_vars, cntr_orig_params) {
#   with(as.list(c(state_vars,cntr_orig_params)),{
#     # time-dep population size and agedistr
#     if (pop_time_var) {
#       pop_vect <- unlist(lapply(1:n_age, function(x) pop_forcing[[x]](time))) 
#     } else {
#       pop_vect <- unlist(lapply(1:n_age, function(x) pop_forcing[[x]](0)))
#     }
#     # time-dep FoI
#     if (foi_time_var) {
#       # if (time>41) {decay_acc <- 2} else {decay_acc <- 1} # decay_acc*
#       lambda <- foi_init*forcing_foi(time) } else { lambda <- foi_init }
#     # exp(-alpha_time*(time/t_max))
#     # time-dep mortality
#     if (deaths_time_var) {
#       death_rates <- unlist(lapply(1:n_age, function(x) death_forcing[[x]](time))) } else { 
#         death_rates <- unlist(lapply(1:n_age, function(x) death_forcing[[x]](0))) 
#       }
#     
#     # susceptible pop by age groups
#     suscept_vect <- pop_vect*exp(-(alpha_age*((1:n_age)-1))*lambda )
#     # output derivatives
#     dLs_dt <- lambda*(1-p_F)*suscept_vect + (1/(d_age))*c(0,state_vars[1:(n_age-1)]) - 
#       ((1/(d_age)) + death_rates)*state_vars[1:n_age] - sigma_S*state_vars[1:n_age]
#     dLf_dt <- lambda*p_F*suscept_vect + (1/(d_age))*c(0,state_vars[(1:(n_age-1))+n_age]) - 
#       (sigma_F + (1/(d_age)) + death_rates)*state_vars[(1:n_age)+n_age]
#     return(list(c(dLs_dt,dLf_dt)))
#   })
# }
#
# cntr_orig_params$foi_time_var=F; cntr_orig_params$pop_time_var=F; cntr_orig_params$deaths_time_var=F
# # run ODE
# init_ode_sol <- ode(y=rep(0,cntr_orig_params$n_age*2), times=0:200,
#                     func=ode_fast_slow_latent_exp_FoI, parms=cntr_orig_params) 

### ### ### ### ### ### ### ### 
# ARI estimates
# Houben_Dodd_2016_S1_Results <- read_csv("data/Houben_Dodd_2016/S1 Results.CSV",skip = 1) %>%
#   filter(iso3 %in% "IND") # %>% arrange(year)
#
# Houben_Dodd_2016_S2_Data <- read_csv("data/Houben_Dodd_2016/S2 Data.CSV") %>%
#   filter(iso3 %in% "IND") %>% arrange(year)
# Houben_Dodd_2016_S3_Data <- read_csv("data/Houben_Dodd_2016/S3 Data.CSV") %>%
#   filter(iso3 %in% "IND") %>% arrange(year)
# plot(c(Houben_Dodd_2016_S2_Data$year,Houben_Dodd_2016_S3_Data$year),
#      c(Houben_Dodd_2016_S2_Data$ARI,Houben_Dodd_2016_S3_Data$ARI),type="b")
# from https://github.com/petedodd/LTBIest/
# load("data/Houben_Dodd_2016/All_3.Rdata")
# All %>% filter(iso3 %in% "IND") %>%
# ggplot(aes(x=year,y=ari*100,color=type)) + geom_line() + geom_point() +
#   ylab("annual risk of infection (%)") + theme_bw() + standard_theme

# compare to WHO data
# read_csv("data/WHO/TB_burden_age_sex_2024-01-30.csv") %>%
#   filter(country %in% "India" & !(age_group %in% c("15plus","18plus","all")))
# read_csv("data/WHO/TB_notifications_2024-01-30.csv")
# 
# load("data/WHO/pdodd/global_incidence_disaggregated_age_sex.Rdata")
# TB_burden_age_sex_2024 <- read_csv("data/WHO/")
# # prevalence estim
# houben_dodd_prevalence_estim <- read_csv("data/Houben_Dodd_2016/S1 Data.CSV")
# has data of prevalence 1990-2014 (no age structure)
# who_incid <- read_csv("data/WHO/incidence-of-tuberculosis-sdgs.csv") 
# plot
# bind_rows(
# houben_dodd_prevalence_estim %>% filter(grepl("IND",iso3)) %>%
#   mutate(value_norm=e_prev_100k/e_prev_100k[year==2000],source="preval_dodd"),
# who_incid %>% filter(Entity %in% "India") %>% 
#   rename(incid_100k=`Estimated incidence of all forms of tuberculosis`,year=Year) %>%
#   mutate(value_norm=incid_100k/incid_100k[year==2000],source="incid_who")) %>%
# ggplot(aes(x=year,y=value_norm,color=source)) + 
#   geom_line() + geom_point() + theme_bw()
# # preval/incid ratio - is it ~constant?
# plot(1990:2014,(left_join(
#   houben_dodd_prevalence_estim %>% filter(grepl("IND",iso3)),
#   who_incid %>% filter(Entity %in% "India") %>% 
#     rename(incid_100k=`Estimated incidence of all forms of tuberculosis`,year=Year)) %>%
#   mutate(r=e_prev_100k/incid_100k))$r,type="b",ylab="preval/incid",ylim=c(0,1.4))
#
#