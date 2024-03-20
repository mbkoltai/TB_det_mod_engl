### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source("fcns/main_fcns.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load functions
source("ODEs/inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
source("ODEs/inflow_progr_immigr/functions/ets_data_ons_denoms.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality calculation
source("ODEs/inflow_progr_immigr/functions/mortality_calc.R")
# mort rate / year / person
(death_rate_per_yr %>% filter(year==2020 & age<90) %>% ungroup() %>% 
  select(year,age_group,rate_per_yr_aggr) %>% unique())$rate_per_yr_aggr
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("ODEs/inflow_progr_immigr/functions/load_immigr_data.R")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6) # *5
# fast latent -> disease progression rate coeff (per year)
sigma_F_val <- 1/10
# years after immigration during which there is fast emigration
fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
source("ODEs/inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=70,
                         alpha_age=1/3, # alpha_time=1/6,
                         p_F=1/3,sigma_F=sigma_F_val,sigma_S_val=1/100,
                         m_india_agestruct=matr_india_agestruct,
                         m_india_deaths_by_age=matr_india_deaths_by_age, # 
                         vect_foi=v_foi/v_foi[1],foi_init=1/50,
                         # age dependency of slow progression: start and steepness
                         prograte_turnpoint=60/2.5,prograte_exp=20/100,
                         k_recov=1/3,k_TB_death=1/4)
source("ODEs/inflow_progr_immigr/functions/construc_param_list.R")

folder_path <- paste0("output/ODEs/time_since_immigr/model_data_comp/",
                      ifelse(LT_emigr==1,"LTemig",""),
                      "_ageres",joint_CoB_UK_params$age_resol,"yr_pF",
                      round(cntr_orig_params$p_F,2),"_sigmaS",0.01,
                      "_initFoI",round(cntr_orig_params$foi_init,2),"/")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# INCLUDE forcing functions in `params` list
source("ODEs/inflow_progr_immigr/source_country.R")
source("ODEs/inflow_progr_immigr/params_forcing_functions.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SOLVE EQUATIONS

# for whole population
# solve as DIFFERENCE EQUATION
pop_dyn_domestic <- matrix(0,ncol=params$n_dim,nrow=params$max_t+1)
# RUN (~0.2s)
tic()
for (n_t in 2:nrow(pop_dyn_domestic)) {
    pop_dyn_domestic[n_t,] <- pop_dyn_domestic[n_t-1,] + pop_linear_age_timefromimmigr_deriv(
      time=n_t,state_vars=pop_dyn_domestic[n_t-1,],parms=params) } 
toc()
# adjust init values
flag_initcond_adj <- T
source("ODEs/inflow_progr_immigr/corr_init_val.R")

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=pop_dyn_domestic,
                                              pop_dom_pars=params,age_max=90)

# PLOT (aggregate ONLY by age, not time since immigr)
pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
  group_by(age,time) %>% summarise(value=sum(value)) %>%
  mutate(year=time+params$data_start_year,
         col_val=ifelse(year %in% c(2011,2021),1/4,NA)) %>% # ungroup() %>%
  rowwise() %>% mutate(row_max=c(55,155,90,35)[ceiling(as.numeric(age)/5)]) %>%
  filter(year<2022) %>% #  & year>1980
ggplot(aes(x=year,y=value/1e3)) + 
  facet_wrap(~age,scales = "free_y") + 
  geom_line() + geom_point(aes(size=col_val),color="darkgrey",show.legend=F) +
  geom_point(aes(y=row_max),color=NA,show.legend=F) + 
  geom_point(data=bind_rows( ons_2011_ethn_age_ROB %>% mutate(year=2011),
                             ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
      filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
      mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]),
      color="red",size=3,alpha=2/3) +
  scale_size_continuous(limits=c(0,3)) + ggtitle("foreign-born Indians") +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousands") + theme_bw() + standard_theme
# save
if (F) {
  paste0(folder_path,"pop_dyn_domesticamics_byage_ONS",ifelse(sum(pop_dyn_domestic[1,])>0,
         "_initcondcorr",""),".png") %>% ggsave(width=44,height=22,units="cm")
}

# plot distrib (in 2011 and 2021)
left_join( pop_age_tfrom_imm %>%
            select(!c(age_5yr)) %>% group_by(age,time) %>%
            summarise(value=sum(value)) %>%
            mutate(year=time+params$data_start_year) %>%
            filter(year %in% c(2011,2021)) %>% rename(simul=value),
           bind_rows( ons_2011_ethn_age_ROB %>% mutate(year=2011),
              ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
              filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
              mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
              rename(ONS=value) ) %>% 
  pivot_longer(c(simul,ONS)) %>% 
  mutate(age=factor(gsub(",","-\n",age),levels=unique(gsub(",","-\n",age)))) %>%
ggplot(aes(x=age,y=value/1e3,color=name,group=name)) + # ,fill=name
  facet_wrap(~year,nrow=2,scales="free_y") +
  # geom_bar(stat="identity",position="dodge",color="black",linewidth=1/3,alpha=1/2) +
  geom_line() + geom_point(aes(size=name,shape=name,fill=name),show.legend=F) + 
  scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(1/5,4))) +
  labs(fill="",color="") + xlab("") + ylab("thousands") + 
  scale_color_manual(values = c("red","black")) + scale_fill_manual(values=c("red","grey")) +
  scale_size_manual(values=c("ONS"=5,"simul"=2)) + 
  scale_shape_manual(values=c("ONS"=19,"simul"=21)) +
  theme_bw() + standard_theme + 
  theme(legend.position="top",legend.text=element_text(size=19),
        strip.text.x=element_text(size=20),
        axis.text.x=element_text(angle=0,size=18),
        axis.text.y=element_text(size=18))
# save
if (F) {
  ggsave(paste0(folder_path,"pop_distrib_simul_ONS_2011_2021",
                ifelse(sum(pop_dyn_domestic[1,])>0,"_initcondcorr",""),".png"), 
         width=36,height=30,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dynamics for latents/incident cases
# first L_s, then L_f in any row

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# source params
source("ODEs/inflow_progr_immigr/construc_param_list.R")
# source Ls/LF prevalence rates in country of origin
# source("ODEs/inflow_progr_immigr/source_country.R")
# data in `sol_latent_fast_slow_decl_foi`
# plot()
# source forcing functions to have correct latent inflows
source("ODEs/inflow_progr_immigr/params_forcing_functions.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# COUNTRY of ORIGIN

# age structure
if (F) {
  # popul structure 1950-2020 in India, Pakistan, Bangladesh, Sub-Sah Afr
  pop_agestruct_since1950_4ethn_grps <- bind_rows(
    popF %>% select(!country_code) %>% 
      filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
      pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="F"),
    popM %>% select(!country_code) %>% 
      filter(grepl("India|Pakist|Bangl|Sub-Saharan",name)) %>%
      pivot_longer(!c(name,age),names_to="year") %>% mutate(sex="M")) %>%
    group_by(name,age,year) %>%
    summarise(value=sum(value)) %>% rowwise() %>%
    mutate(year=as.numeric(year),
           age_dec=floor(as.numeric(strsplit(split = "-|\\+",age)[[1]][1])/10),
           age_intra_cat=ceiling((as.numeric(strsplit(
             split = "-|\\+",age)[[1]][1]) %% 10)/10)+1,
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
data.frame(time=1880:1949,back_calc_pop/1e6) %>% # /rowSums(back_calc_pop)
    pivot_longer(!time) %>% mutate(name=as.numeric(gsub("X","",name))*2.5) %>%
    ggplot(aes(x=time,y=value)) + facet_wrap(~name,scales="free_y") +
    geom_line() + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),
                               value=cntr_orig_params$m_india_agestruct[1,]/1e3)) + 
    geom_point(data=data.frame(time=1950,name=2.5*(1:36),value=1),color=NA) +
    ylab("million ppl") + scale_y_continuous(limits=c(0,NA)) + theme_bw()  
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # SOLVE system
# # ncol = n_age*n_t_since_imm
# solution_age_tfrom_imm <- matrix(0,ncol=params$n_dim*2,nrow=params$max_t)
# # set initial condition
# # we (initially) assume that in starting yr (1975) 
# # prevalence of L_s, L_f same as in cntr of orig
# if (F) {
# solution_age_tfrom_imm[1,c(1:params$n_age,1:params$n_age+params$n_dim)] <- unlist(
#   lapply(c("L_s","L_f"), function(x) pop_dyn_domestic[1,1:params$n_age]*(
#     sol_latent_fast_slow_decl_foi %>% filter(year==1975 & L_type %in% x))$rate_per_cap/20 ))
# }
# # barplot(solution_age_tfrom_imm[1,c(1:params$n_age,1:params$n_age+params$n_dim)])
# # ~0.5 sec
# tic()
# for (t_val in 2:params$max_t) {
# solution_age_tfrom_imm[t_val,] <- solution_age_tfrom_imm[t_val-1,] + 
#   latents_age_timefromimmigr_deriv(time=t_val,state_vars=solution_age_tfrom_imm[t_val-1,],
#                                    parms=params)
# }
# toc()
# 
# # dataframe of prevalence dynamics
# incid_age_tfrom_imm <- solution_age_tfrom_imm %>% # 
#   data.frame() %>% mutate(time=0:(nrow(solution_age_tfrom_imm)-1)) %>%
#   pivot_longer(!time) %>% 
#   mutate(var_num=as.numeric(gsub("X","",name)) - 
#            ifelse(as.numeric(gsub("X","",name))<=params$n_dim,0,1)*params$n_dim,
#          n_t_imm=ceiling(var_num/(params$n_age))*age_resol,
#          agegroup=var_num %% (max_agelim/age_resol),
#          agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
#          age_val=agegroup*age_resol,
#          n_t_5yr=ceiling(n_t_imm/5)*5,
#          age_5yr=ceiling(age_val/5),
#          L_type=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,"L_s","L_f"),
#          # convert prevalence to incidence!!
#          value=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,
#                       value*cntr_orig_params$sigma_S[agegroup],
#                       value*cntr_orig_params$sigma_F)) %>%
#     relocate(value,.after=last_col() ) %>%
#     group_by(time,n_t_5yr,age_5yr,L_type) %>%
#     summarise(value=sum(value)) %>%
#     mutate(year=time+params$data_start_year,
#            age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
#          age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
#          age=ifelse(age_5yr>=max_agelim/5,"85+",age),
#          age=factor(age,levels=unique(age))) %>%
#   relocate(age,.after=age_5yr) %>% relocate(year,.after=time)
# # inspect
# # incid_age_tfrom_imm %>% select(!c(agegroup,name,var_num)) %>% pivot_wider(names_from=age)
# 
# 
# # plot by age AND t-since-imm
# if (F) {
#   xx_ets <- ETS_time_since_entry_aggr %>% select(!age) %>%
#     filter(grepl("India",ethgrp)) %>% 
#     rename(age=age_grp5,n_t_5yr=yr_since_imm) %>%
#     mutate(age=as.character(age),age=gsub("-",",",age),
#            age=ifelse(age_grp5_num+1<=3,"<15",age),
#            age=ifelse(age_grp5_num+1>15,"75+",age)) %>%
#     group_by(year,age,n_t_5yr) %>% 
#     summarise(value=sum(n)) 
#   
# incid_age_tfrom_imm %>%
#   filter(year %in% c(2011,2018)) %>%
#   mutate(age=as.character(age),
#     age=ifelse(age_5yr<=3,"<15",age),
#          age=ifelse(age_5yr>15,"75+",age)) %>%
#   group_by(year,n_t_5yr,age) %>%
#   summarise(value=sum(value)) %>%
# ggplot(aes(x=n_t_5yr,group=year,color=factor(year),y=value)) + 
#   geom_line() + facet_wrap(~age,scales = "free") + # 
#   geom_point(data=xx_ets %>% filter(year %in% c(2011,2018)) ) + 
#     geom_line(data=xx_ets %>% filter(year %in% c(2011,2018)),
#               linetype="dashed",alpha=1/3) +
#   xlab("yrs since entry") + ylab("n cases") + labs(color="") +
#   theme_bw() + standard_theme
# # save
# ggsave(paste0(folder_path,"annualcases_by_age_tsinceimm.png"),
#        width=44,height=22,units="cm")
# 
# # only by t-since-entry
# bind_rows(incid_age_tfrom_imm %>%
#   group_by(n_t_5yr,year) %>%
#   summarise(value=sum(value),type="model"),
# xx_ets %>% group_by(n_t_5yr,year) %>%
#   summarise(value=sum(value),type="ETS") ) %>%
#   filter(year %in% c(2006:2018)) %>%
# ggplot(aes(x=n_t_5yr,y=value,color=type)) +
#   facet_wrap(~year,scales = "free") + # 
#   geom_line(aes(linewidth=type)) + geom_point(aes(size=type),alpha=1/2) + 
#   scale_linewidth_manual(values=c(0,2/3)) + scale_size_manual(values=c(2,0)) +  
#   scale_color_manual(values=c("red","black")) + scale_y_log10() +
#   xlab("yrs since entry") + ylab("n cases") + labs(color="",linewidth="",size="") +
#   theme_bw() + standard_theme
# # save
# ggsave(paste0(folder_path,"annualcases_by_tsinceimm.png"),
#        width=44,height=22,units="cm")
# 
# }
# 
# # modelled per capita incidence
# if (F) {
# left_join(incid_age_tfrom_imm,
#           pop_age_tfrom_imm %>% rename(pop=value)) %>%
#   relocate(year,.after=time) %>%
#   filter(year %in% c(2010:2012,2017:2018)) %>%
#   pivot_wider(names_from=L_type) %>% # rate=1e5*value/pop
#   relocate(year,.after=time) %>%
#   mutate(L_t=L_s+L_f) %>% 
#   pivot_longer(cols=c(L_s,L_f,L_t),names_to="L_type") %>%
#   group_by(age,year,L_type) %>%
#   summarise(value=sum(value),pop=sum(pop)) %>%
#   mutate(rate_per_pop=1e5*value/pop,
#          pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
# ggplot(aes(x=age,y=rate_per_pop,group=interaction(year,L_type),color=factor(L_type))) + 
#   facet_grid(~pop_data) + # L_type
#   geom_line() + geom_point(shape=21) + 
#   # scale_y_log10() + # scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + 
#   scale_color_manual(values = c("blue","red","black")) +
#   ggtitle("India TB case rates: modelled, 2011 & 2018/19") +
#   xlab("") + ylab("cases per 100k pop") + labs(color="",linetype="") + 
#   theme_bw() + standard_theme + theme(legend.position="top")
# # save
# ggsave(paste0(folder_path,"annualcases_byage_agedep_progr_model.png"),
#        width=44,height=22,units="cm")
# }
# 
# # per capita rates (modelled)
# df_modelled_rates <- left_join(
#   incid_age_tfrom_imm %>% 
#     mutate(year=time+params$data_start_year,
#            pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
#     filter(year %in% c(2011,2018)),
#   pop_age_tfrom_imm %>% rename(pop=value) %>%
#     mutate(year=time+params$data_start_year) %>%
#     filter(year %in% c(2011,2021)) %>%
#     mutate(pop_data=ifelse(year<=2012,"ONS2011","ONS2021")),
#   by=c("pop_data","n_t_5yr","age_5yr","age")) %>%
#   # filter(age_5yr>2) %>%  # rate=1e5*value/pop
#   # relocate(year,.before=time)  %>%
#   group_by(age,pop_data) %>%
#   summarise(value=sum(value),population=sum(pop[L_type %in% "L_s"])) %>%
#   mutate(rate_per_pop=1e5*value/population,source="model") 
# 
# # absolute numbers
# df_modelled_rates %>% 
# ggplot(aes(x=age,y=value,color=source,group=1)) + # ,color=factor(year)
#   facet_wrap(~pop_data) +
#   geom_line() + geom_point(shape=21,size=2) +
#   geom_line(aes(group=year),data=ets_input %>% filter(grepl("number",vartype)),
#             alpha=1/3,linetype="dashed") + 
#   geom_point(data=ets_input %>% filter(grepl("number",vartype)),size=3,alpha=2/3) +
#   scale_y_continuous(limits=c(0,NA),expand=expansion(0.02,0.01)) + # scale_y_log10() + # 
#   ggtitle("foreign-born Indians: number of cases in 2011 and 2018") +
#   scale_color_manual(values = c("red","black")) +
#   xlab("") + ylab("") + labs(color="",linetype="") + 
#   theme_bw() + standard_theme # + theme(legend.position="top")
# # save
# ggsave(paste0(folder_path,"annual_cases_agedep_progr_model_data.png"),
#        width=44,height=30,units="cm")
# 
# # abs numbers, pop, case rate per capit
# df_modelled_rates %>%
#   rename(`rate/100k`=rate_per_pop,`number of cases`=value) %>%
#   pivot_longer(c(`rate/100k`,`number of cases`,population),names_to="vartype") %>%
#   mutate(vartype=factor(vartype,levels=c("rate/100k","number of cases","population")),
#          plot_name=paste0(vartype," (",pop_data,")")) %>%
# ggplot(aes(x=age,y=value,color=source,group=1)) + # ,color=factor(year)
#   # facet_grid(vartype~pop_data,scales="free_y") + # L_type
#   facet_wrap(~plot_name,nrow=3,scales = "free_y") +
#   geom_line() + geom_point(shape=21,size=2) +
#   geom_line(aes(group=year),data=ets_input,alpha=1/3) + 
#   geom_point(data=ets_input,size=3,alpha=2/3) +
#   scale_y_continuous(limits=c(0,NA),expand=expansion(0.02,0.01)) + # scale_y_log10() + # 
#   ggtitle("India TB case rates: ETS data vs model, 2011 & 2018/19") +
#   scale_color_manual(values = c("red","black")) +
#   xlab("") + ylab("") + labs(color="",linetype="") + 
#   theme_bw() + standard_theme # + theme(legend.position="top")
# # ggsave
# if (F) {
# ggsave(paste0(folder_path,"annual_cases_rates_agedep_progr_model_data.png"),
#        width=44,height=30,units="cm")
# }
# 
# # % fast-latent in incoming immigrants  (prevalence per capita)
# if (F) {
# bind_rows(
#   lapply(1:params$n_age, function(x) params$fcn_latent_inflow_forcing$L_s[[x]](0:70)) %>% 
#     bind_cols() %>% mutate(type="L_s"),
#   lapply(1:params$n_age, function(x) params$fcn_latent_inflow_forcing$L_f[[x]](0:70)) %>% 
#   bind_cols() %>% mutate(type="L_f")) %>% mutate(year=rep((0:70)+1949,2)) %>%
#   pivot_longer(cols=!c(year,type),names_to="agegroup") %>% 
#   rowwise() %>%
#   mutate(agegroup=as.numeric(gsub("...","",agegroup)),
#          agegroup=paste0("[",paste0(agegroup*5-c(5,0),collapse = "-"),")")) %>%
# #   filter(type %in% "L_f") %>%
# ggplot(aes(x=year,y=value*100,color=type,group=type)) + geom_line() +
#   facet_wrap(~agegroup) + # ,scales = "free_y" # 
#   scale_y_log10() + xlab("") + ylab("% latent (of yrly immigr pop)") +
#   theme_bw() + standard_theme
# # latent prevalence
# ggsave(paste0(folder_path,"prevalence_latent_inflow.png"), width=44,height=22,units="cm")
# }
# 
# # plot incidence dynamics (abs numbers)
# incid_age_tfrom_imm %>%
#   group_by(time,age) %>% 
#   summarise(value=sum(value)) %>%
# ggplot(aes(x=time,y=value)) + # ,color=n_t_imm,group=n_t_imm
#   geom_line() + facet_wrap(~age,scales = "free_y") +
#   theme_bw() + standard_theme
# 
# # # plot popul dynamics
# # pop_age_tfrom_imm %>%
# #   group_by(time,age) %>% 
# #   summarise(value=sum(value)) %>%
# #   ggplot(aes(x=time+(params$last_yr-params$max_t),y=value/1e3)) + # ,color=n_t_imm,group=n_t_imm
# #   geom_line() + facet_wrap(~age,scales = "free_y") + 
# #   xlab("") + ylab("thousand ppl") + theme_bw() + standard_theme
# 
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # compare ETS data with model output
# 
# # panels: age brackets, x-axis: age at immigration
# df_model_ETS_comb <- bind_rows(
# solution_age_tfrom_imm_aggr %>%
#   mutate(age_at_immigr=agegroup*age_resol-n_t_imm) %>%
#   filter(age_at_immigr>=0 & agegroup>1) %>%
#   rename(age_grp5=age,n=value) %>% mutate(type="simul") %>%
#   select(!agegroup),
# ETS_time_since_entry_aggr %>% filter(age_grp5_num>0 & grepl("India",ethgrp)) %>%
#   mutate(age_grp5_num=ifelse(age_grp5_num>16,16,age_grp5_num)) %>%
#   rename(n_t_imm=yr_since_imm) %>%
#   group_by(age_grp5,age_grp5_num,age_at_immigr,ethgrp,n_t_imm) %>% # ,
#   summarise(n=sum(n)) %>% group_by(age_grp5,ethgrp) %>%
#   mutate(n_norm=n/sum(n),type="data") ) %>%
#   group_by(age_grp5,type) %>%
#   mutate(n_sum=sum(n)) %>%
#   group_by(age_grp5) %>%
#   mutate(n_max=max(n)) 
# 
# ###
# # plot AGE AT ENTRY on X-AXIS
# text_subtitle <- paste0("fudgefactor=",max(fudge_factor_pre1980),
#                         ifelse(flag_dyn_agestruct,", dyn_agestr=T",""),
#                         ifelse(flag_preval_decay,paste0(", preval_decay=",params$decay_coeff),""))
# 
# df_model_ETS_comb %>%
#   group_by(age_grp5,type) %>%
#   mutate(n_max=ifelse(age_at_immigr==max(age_at_immigr),n_max,NA),
#          n_sum=ifelse(age_at_immigr==max(age_at_immigr),n_sum,NA)) %>%
#   group_by(age_grp5,age_at_immigr,type) %>%
#   summarise(n=sum(n),n_sum=unique(n_sum),
#             n_max=unique(n_max),age_grp5_num=unique(age_grp5_num)) %>%
# ggplot(aes(x=age_at_immigr,y=n,color=type)) + 
#   geom_line() + geom_point() +
#   geom_text(aes(x=75,y=ifelse(grepl("data",type),0.8,0.95)*n_max,label=round(n_sum)),
#             show.legend=FALSE) +
#   # geom_vline(aes(xintercept=age_grp5_num*age_resol),linetype="dashed") +
#   ggtitle(label="",subtitle=text_subtitle) +
#   facet_wrap(~age_grp5,scales="free_y") +
#   scale_y_continuous(limits = c(0,NA)) +
#   xlab("age AT immigr") + theme_bw() + 
#   standard_theme + theme(
#     legend.position="top",plot.subtitle=element_text(margin=margin(-20,0,-20,0)))
# # save
# ggsave(paste0(folder_path,"cumul_cases_age_at_imm",
#               ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),
#               max(fudge_factor_pre1980),".png"),
#        width=44,height=22,units="cm")
# 
# # normalise by ONS pop denominators
# ons_denoms <- bind_rows(
#   ons_2011_ethn_age_ROB %>% filter(grepl("foreign",ROB)) %>% mutate(year=2011),
#   ons_2021_ethn_age_ROB %>% filter(grepl("foreign",ROB)) %>% mutate(year=2021) ) %>%
#   arrange(Ethnicity,agegroup,year) %>% select(!ROB) %>%
#   pivot_wider(names_from=year,names_prefix="pop_") %>% 
#   mutate(age_grp5_num=as.numeric(agegroup)-1 ) %>%
#   filter(grepl("India",Ethnicity) )
# 
# # 
# sol_last_yr <- solution_age_tfrom_imm %>% data.frame() %>% 
#   pivot_longer(!time) %>% 
#   mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
#          age_grp5_num=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
#          age_grp5_num=ifelse(age_grp5_num==0,max_agelim/age_resol,age_grp5_num),
#          age=paste0("[",(age_grp5_num-1)*age_resol,",",age_grp5_num*age_resol,")"),
#          age_grp5_num=age_grp5_num-1,
#          age_grp5_num=ifelse(age_grp5_num>=17,17,age_grp5_num),
#          age=ifelse(age_grp5_num>=17,"85+",age)) %>%
#   filter(time==(params$max_t)) %>%
#   group_by(n_t_imm,age,age_grp5_num) %>%
#   # INCIDENT cases: # [ppl in age/t-since group] x [progression rate]
#   summarise(value=sum(value)*sigma_val) %>%
#   ungroup() %>% arrange(n_t_imm,age_grp5_num) %>%
#   mutate(age_grp5=factor(age,levels=unique(age))) # filter(n_t_imm<10) %>%
# # plot
# left_join(sol_last_yr %>% group_by(age_grp5,age_grp5_num) %>% 
#             summarise(value=sum(value)),
#           ons_denoms %>% ungroup %>% select(age_grp5_num,pop_2021)) %>%
#   mutate(rate_per_pop=1e3*value/pop_2021) %>%
# ggplot(aes(x=age_grp5,y=rate_per_pop,group=1)) + 
#   geom_line() + geom_point() +
#   geom_line(data=ETS_rates %>% filter(grepl("India",ethgrp) & year==2018),color="red") +
#   geom_point(data=ETS_rates %>% filter(grepl("India",ethgrp) & year==2018),color="red") +
#   theme_bw() + standard_theme
# # save
# ggsave(paste0(folder_path,"ETS_model_rates",
#               ifelse(all(fudge_factor_pre1980==1),"",paste0("_fudgef",max(fudge_factor_pre1980))),
#               ".png"), width=44,height=22,units="cm")
# 
# ### ### ### ### ### ### ### ###
# # plot YRS SINCE ENTRY on X-AXIS
# 
# df_model_ETS_comb %>%
#   mutate(n_t_imm=ifelse(n_t_imm>60,60,n_t_imm)) %>%
#   group_by(age_grp5,type) %>%
#   mutate(n_max=ifelse(n_t_imm==max(n_t_imm),n_max,NA),
#          n_sum=ifelse(n_t_imm==max(n_t_imm),n_sum,NA)) %>%
#   group_by(age_grp5,n_t_imm,type) %>%
#   summarise(n=sum(n),n_sum=unique(n_sum),
#             n_max=unique(n_max),age_grp5_num=unique(age_grp5_num)) %>%
# ggplot(aes(x=n_t_imm,y=n,color=type)) +
#   geom_line() + geom_point() +
#   geom_text(aes(x=50,y=ifelse(grepl("data",type),0.8,0.95)*n_max,label=round(n_sum)),
#             show.legend=FALSE) +
#   # geom_vline(aes(xintercept=age_grp5_num*age_resol),linetype="dashed") +
#   facet_wrap(~age_grp5,scales="free_y") +
#   scale_x_continuous(breaks=(0:6)*10) + scale_y_continuous(limits=c(0,NA)) +
#   xlab("yrs since entry") + theme_bw() + labs(color="") +
#   ggtitle(label="",subtitle=text_subtitle) +
#   standard_theme + theme(legend.position="top",
#     plot.subtitle=element_text(margin=margin(-20,0,-20,0)))
# # save
# ggsave(paste0(folder_path,"cumul_cases_yrs_since_imm",
#               ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),
#               max(fudge_factor_pre1980),".png"),
#        width=44,height=22,units="cm")
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # plot sums by age only
# df_model_ETS_comb %>% group_by(type,age_grp5) %>%
#   summarise(n_sum=sum(n)) %>%
# ggplot(aes(x=age_grp5,fill=type,y=n_sum)) + 
#   geom_bar(stat="identity",position="dodge") +
#   ggtitle(label="",subtitle=paste0("fudgefactor=",max(fudge_factor_pre1980))) +
#   xlab("") + theme_bw() + standard_theme + theme(
#     plot.title = element_text(margin=margin(0,0,-10,0)))
# # save
# ggsave(paste0(folder_path,"cumul_cases_age_preval_exp_decay_agedistr_dyn",
#               ifelse(all(fudge_factor_pre1980==1),"","_fudgef"),max(fudge_factor_pre1980),".png"),
#        width=44,height=22,units="cm")
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # plot sums by yrs since immigr only
# 
# df_model_ETS_comb %>% rowwise() %>%
#   group_by(type,n_t_imm) %>%
#   summarise(n_sum=sum(n)) %>%
# ggplot(aes(x=n_t_imm,fill=type,y=n_sum)) + 
#   geom_bar(stat="identity",position="dodge") +
#   xlab("years since entry") + ylab("# cases 2006-2019") +
#   scale_x_continuous(breaks=(0:16)*5) + 
#   scale_y_continuous(expand=expansion(0.01,0.01)) +
#   ggtitle(label = "",subtitle=paste0("fudgefactor=",max(fudge_factor_pre1980))) +
#   theme_bw() + standard_theme
# # save
# ggsave(paste0(folder_path,"cumul_cases_yrsinceimm_preval_exp_decay_agedistr_dyn",
#               ifelse(all(fudge_factor_pre1980==1),"","_fudge_factor_pre1980"),".png"),
#        width=44,height=22,units="cm")
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # plot transient behaviour
# 
# solution_age_tfrom_imm %>% data.frame() %>%
#   pivot_longer(!time) %>% 
#   mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/(max_agelim/age_resol))*age_resol,
#          # t_imm=paste0((n_t_imm-1)*age_resol,"-",n_t_imm*age_resol),
#          agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
#          agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
#          age=paste0((agegroup-1)*age_resol,"-",agegroup*age_resol),
#          age=factor(age,levels=unique(age))) %>%
#   ggplot(aes(x=time,y=value*sigma_val,group=n_t_imm,color=n_t_imm)) + 
#   geom_line() + # *prop_LT
#   facet_wrap(~age,scales="free_y") + ylab("# cases") + theme_bw()
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # CUMULATIVE plots (last 12 yrs)
# 
# # plot: PANELS are age groups, X-AXIS time yrs entry
# solution_age_tfrom_imm_aggr %>%
#   filter(agegroup>1) %>%
#   ggplot(aes(x=n_t_imm,y=value)) + # *prop_LT
#   geom_line() + geom_point(size=2) +
#   facet_wrap(~age,scales="free_y") + scale_y_continuous(limits=c(0,NA)) +
#   xlab("yrs since immigr") + ylab("Σ cases in last 10 yrs") + 
#   theme_bw() + standard_theme
# # save
# ggsave("output/ODEs/time_since_immigr/cumul_cases_age_tfromimmigr.png",
#        width=44,height=22,units="cm")
# 
# # plot: PANELS are age groups, X-AXIS age AT entry
# solution_age_tfrom_imm_aggr %>%
#   mutate(age_at_immig=agegroup*age_resol-n_t_imm) %>%
#   filter(age_at_immig>=0 & agegroup>1) %>%
#   ggplot(aes(x=age_at_immig,y=value)) + # *prop_LT
#   geom_line() + geom_point(shape=21) +
#   geom_vline(aes(xintercept=(agegroup-1)*age_resol),linetype="dashed") +
#   facet_wrap(~age,scales="free_y") + scale_y_continuous(limits=c(0,NA)) +
#   xlab("age at immigr") + ylab("Σ cases in last 10 yrs") + 
#   theme_bw() + standard_theme
# # save
# ggsave("output/ODEs/time_since_immigr/cumul_cases_age_ageAtImmigr.png",
#        width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# retired code (dustbin of history)

# # dataframe of INCIDENT cases
# incid_age_tfrom_imm <- solution_age_tfrom_imm[,
#                    (2*nrow(params$K_progr_slow)+1):ncol(solution_age_tfrom_imm)] %>% 
#   data.frame() %>% mutate(time=0:(nrow(solution_age_tfrom_imm)-1)) %>%
#   pivot_longer(!time) %>% 
#   mutate(var_num=as.numeric(gsub("X","",name)),
#          L_type=ifelse(var_num<=params$n_dim,"L_s","L_f"),
#          var_num=var_num - ifelse(var_num<=params$n_dim,0,1)*params$n_dim,
#          n_t_imm=ceiling(var_num/params$n_age)*age_resol,
#          agegroup=var_num %% (max_agelim/age_resol),
#          agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
#          age_val=agegroup*age_resol,
#          n_t_5yr=ceiling(n_t_imm/5)*5,
#          age_5yr=ceiling(age_val/5) ) %>% 
#   relocate(value,.after=last_col() ) %>%
#   group_by(time,n_t_5yr,age_5yr,L_type) %>%
#   summarise(value=sum(value)) %>%
#   mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
#          age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
#          age=factor(ifelse(age_5yr>=max_agelim/5,"85+",age))) %>%
#   group_by(L_type,n_t_5yr,age,age_5yr) %>% 
#   mutate(value=value-lag(value,n=1L)) %>%
#   relocate(c(value),.after=age)
#
#
# correction of initial values
# lapply(ceiling(corr_age_inds/2)*2,function(x) prod(exp(-diag(params$K_death)[x:(n_corr_steps+x)])) )
# we don't want the fast emigr in 1975-80
# K_emigr_no_fast <- params$K_emigr
# diag(K_emigr_no_fast)[1:(params$n_age*params$fast_emigr_dur/params$age_resol)] <- diag(params$K_emigr)[
#   (1:(params$n_age*params$fast_emigr_dur/params$age_resol)) +
#     params$n_age*params$fast_emigr_dur/params$age_resol]
#
#
# as ODE
# tic()
# solution_age_tfrom_imm <- ode(y=rep(0,nrow(params$K_age)*4),
#                               times=0:params$max_t, 
#                               func=linear_age_timefromimmigr_ODE, parms=params)
# toc()
#
# linear_age_timefromimmigr_ODE <- function(time, state_vars, params) {
#   with(as.list(c(state_vars,params)),{
#     x_t <- state_vars[1:(n_dim*2)]
#     
#     if (dyn_age_dist) {
#       inflow_vect <- matrix(0,nrow = 2*n_dim,ncol=1)
#       inflow_vect[c(1:n_age,(1:n_age)+n_dim),] <- matrix(
#         c(unlist( lapply(1:n_age, function(x) 
#           forcing_age_distr[[x]](time)*fcn_latent_inflow_forcing$L_s[[x]](time)) )*tot_imm,
#           unlist( lapply(1:n_age, function(x) 
#             forcing_age_distr[[x]](time)*fcn_latent_inflow_forcing$L_f[[x]](time)) )*tot_imm  ) )
#     }
#     if (dyn_prop_LT) {
#       n_fast <- fast_emigr_dur/age_resol
#       diag(K_emigr)[1:(n_fast*n_age)] <- rep(log(sapply(1:n_age, 
#               function(x) forcing_LT_prop[[x]](time)))/fast_emigr_dur,n_fast)
#     }
#     
#     # output derivatives
#     dx_dt <- inflow_vect*forcing_immigr_tot_prop_lastval(time) + 
#       rbind( (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim],
#              (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
#     incid_progr <- - rbind(K_progr_slow %*% x_t[1:n_dim], K_progr_fast %*% x_t[(1:n_dim)+n_dim])
#     # output derivatives
#     return(list(rbind(dx_dt,incid_progr)))
#   })
# }
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# solve as ODE
# init_forborn_pop <- rep(0,nrow(params$K_age))
# # init_forborn_pop[1:20+(4*max_agelim/age_resol)] <- 10e3
# tic(); pop_dyn_domestic <- ode(y=init_forborn_pop,
#                       times=seq.default(0,params$max_t+2,by=1),
#                       func=pop_linear_age_timefromimmigr_deriv,
#                       parms=params); toc()
### ### ### ### ### ### ### ### ### ### ### ### 
# fcn_params_list_create <- function(max_age,max_t_fromimmigr,age_bracket_size,
#                                    tot_imm,emigr_rate,fast_rate_dur,death_rates,
#                                    sigma_S_vect,sigma_F,last_yr) {
#   n_rep <- 5/age_bracket_size
#   # dimensions
#   n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
#   n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=age_bracket_size))-1
#   n_dim <- n_age_compartm*n_timefromimmigr_compartm
#   delta_vect <- rep( c(rep(1/age_bracket_size,n_age_compartm-1),0),n_timefromimmigr_compartm)
#   
#   K_age = matrix(0,n_dim,n_dim); K_progr_slow=K_age; K_progr_fast=K_age
#   K_emigr=K_age; K_death=K_age
#   for (k_age_targ in 2:n_age_compartm) {
#     for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
#       linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
#       linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
#       K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
#     }
#   }
#   diag(K_age) = (-delta_vect)
#   # print(K_age)
#   diag(K_progr_slow) <- -rep(sigma_S_vect,n_timefromimmigr_compartm)
#   diag(K_progr_fast) <- -rep(rep(sigma_F,n_age_compartm),n_timefromimmigr_compartm)
#   # emigration rates: a slow rate applying to everyone staying >5yrs
#   diag(K_emigr) = -rep(emigr_rate$slow,n_timefromimmigr_compartm)
#   # FAST rate applying for ppl <5 OR 10 yrs in the country
#   inds_fast_emigr <- 1:(n_age_compartm*ifelse(fast_rate_dur<=5,1*n_rep,2*n_rep))
#   diag(K_emigr)[inds_fast_emigr] = -rep(emigr_rate$fast,ifelse(fast_rate_dur<=5,1*n_rep,2*n_rep))
#   diag(K_death) = -rep(death_rates,n_timefromimmigr_compartm)
#   # inflow_vect=matrix(0,nrow = n_dim,ncol=1),
#   # preval_by_age=preval_by_age,
#   return(list(K_age=K_age,
#               K_progr_slow=K_progr_slow,K_progr_fast=K_progr_fast,
#               K_emigr=K_emigr,K_death=K_death,
#               max_t=max_t_fromimmigr, 
#               tot_imm=tot_imm,
#               n_age=n_age_compartm,
#               n_dim=n_dim,
#               last_yr=last_yr) )
# }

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
