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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# load functions
load("ODEs/inflow_progr_immigr/create_functions.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# INPUTS 

# long-term emigration rates
baseline_emigr_aggr <- (read_csv(
  "output/demogr_migration_data_plots/IBM/baseline_emigr_aggr.csv") %>% 
  filter(grepl("India",Ethnicity) & grepl("Non",ROB) & Year<2020) %>%
  group_by(age_grp) %>% summarise(value=mean(value_trunc)))$value
# death rates (by age groups)
# uk_death_rate_byage <- read_csv("data/demogr_migration_data/uk_death_rate_byage.csv")
source("ODEs/inflow_progr_immigr/mortality_calc.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("ODEs/inflow_progr_immigr/load_immigr_data.R")

# latent -> disease progression rate coeff (per year)
sigma_val <- 1/10

# dimensions
max_agelim <- 90; age_resol <- 2.5
age_rep_struct <- c(3,rep(2,6),3)*5

fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
# define list of parameters
params <- fcn_params_list_create(
  max_age=max_agelim,
  max_t_fromimmigr=50,
  age_bracket_size=age_resol,
  tot_imm=tot_immigr_india_2019, # age_dist=age_distr,
  sigma_S_vect=unlist(lapply(pop_params$sigma_S, rep, 2)),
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
  death_rates=unlist(lapply(
    c(sum(uk_death_rate_byage$deaths_per_person[1:2]*c(1/5,4/5)),
      uk_death_rate_byage$deaths_per_person[3:(nrow(uk_death_rate_byage)-1)], 
      0.06, 0.15),rep, 5/age_resol)),
  last_yr=2019,
  emigr_data_startyear=min(immigr_flows_agedistrib$EntryYear),
  imm_data_start_year=1975)

folder_path <- paste0("output/ODEs/time_since_immigr/model_data_comp/",
                      ifelse(LT_emigr==1,"LTemig",""),
                      "_ageres",params$age_resol,"yr_pF",pop_params$p_F,"_sigmaS",0.01,
                      "_FoI",round(pop_params$alpha_time,2))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# INCLUDE forcing functions in `params` list
source("ODEs/inflow_progr_immigr/params_forcing_functions.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SOLVE EQUATIONS

# for whole population
# solve as DIFFERENCE EQUATION
pop_dyn <- matrix(0,ncol=params$n_dim,nrow=params$max_t+1)
# adjust init values
flag_initcond_adj <- T
if (flag_initcond_adj) {
  # we want to add longterms immigrs in t_since_imm>params$fast_emigr_dur groups
l_corr_vals <- list()
for (k_corr_yr in 1:2) {
    corr_yr <- c(2011,2021)[k_corr_yr]
  off_vals <- unlist(lapply( (demogr_mismatch %>% filter(year==corr_yr))$diff_ons_sim, function(x) 
    rep(ifelse(x>0,x,0),params$fast_emigr_dur/params$age_resol) ) )/(params$fast_emigr_dur/params$age_resol)
  age_corr_shift <- round((corr_yr-params$data_start_year)/params$age_resol)
  corr_age_inds <- (which(off_vals>0)-age_corr_shift)[(which(off_vals>0)-age_corr_shift)>0]
  # correct for fast emigration (5 years) and deaths
  n_corr_steps <- round((corr_yr-params$data_start_year)/params$age_resol)
  corr_deaths <- unlist(lapply(ceiling(corr_age_inds/2)*2, function(x) 
    1/prod((1+diag(params$K_death)[x:(n_corr_steps+x)])) ))
  # up to 2004 only slow emigration, so only need to correct for that (by then all groups are t_since_imm>5)
  corr_emigr <- unlist(lapply(ceiling(corr_age_inds/2)*2,
                              function(x) 1/prod(1+diag(params$K_emigr)[
                                (x:(n_corr_steps+x))+(0:n_corr_steps)*params$n_age]) ))
  # prod(exp(-diag(params$K_emigr)[(x:(n_corr_steps+x))+(0:n_corr_steps)*params$n_age]))
  l_corr_vals[[k_corr_yr]] <- list("corr_age_inds"=corr_age_inds,
                                "corr_vals"=off_vals[age_corr_shift+corr_age_inds]*corr_emigr*corr_deaths)
  }
  # combined mismatches wrt 2011 and 2021
  corr_vals <- unlist(lapply(1:max(sapply(1:2, function(x) length(l_corr_vals[[x]]$corr_age_inds))), 
                      function(x) max(c(l_corr_vals[[1]]$corr_vals[x],
                                        l_corr_vals[[2]]$corr_vals[x]),na.rm=T)))
  pop_dyn[1,unique(c(l_corr_vals[[1]]$corr_age_inds,l_corr_vals[[2]]$corr_age_inds))] <- corr_vals
  barplot(pop_dyn[1,1:params$n_age],xlim=c(0,28),xlab="age",ylab="value in 1975",
          ylim=c(0,ceiling(max(pop_dyn[1,corr_age_inds])/1e4)*1e4)) 
  axis(side=1,at=(0:28),labels = (0:28)*2.5)
}


# RUN (0.2 - 1s)
tic()
for (n_t in 2:nrow(pop_dyn)) {
    pop_dyn[n_t,] <- pop_dyn[n_t-1,] + pop_linear_age_timefromimmigr_deriv(
      time=n_t,state_vars=pop_dyn[n_t-1,],parms=params) } 
toc()

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- pop_dyn %>% data.frame() %>%
  mutate(time=0:(nrow(pop_dyn)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/params$n_age)*age_resol,
         agegroup=as.numeric(gsub("X","",name)) %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5)) %>%
  group_by(time,n_t_5yr,age_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=factor(ifelse(age_5yr>=max_agelim/5,"85+",age))) %>%
  ungroup() %>% arrange(n_t_5yr,age_5yr) %>%
  mutate(age=factor(age,levels=unique(age))) %>%
  relocate(value,.after = last_col())

# look into datafr
# View(pop_age_tfrom_imm %>% select(!c(name,agegroup)) %>% 
#   group_by(age,time) %>% summarise(value=round(sum(value)/1e3,2)) %>% 
#   filter(time %in% c(62,72)) %>% pivot_wider(names_from=age))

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
      mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]),color="red",size=3,alpha=2/3) +
  scale_size_continuous(limits=c(0,3)) + ggtitle("foreign-born Indians") +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousands") + theme_bw() + standard_theme
# save
if (F) {
  paste0(folder_path,"pop_dynamics_byage_ONS",
         ifelse(sum(pop_dyn[1,])>0,"_initcondcorr",""),".png") %>%
    ggsave(width=44,height=22,units="cm")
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
ggplot(aes(x=age,y=value/1e3,color=name,group=name)) + # ,fill=name
  facet_wrap(~year,nrow=2,scales="free_y") +
  # geom_bar(stat="identity",position="dodge",color="black",linewidth=1/3,alpha=1/2) +
  geom_line() + geom_point(aes(size=name), shape=21,show.legend = F) + 
  scale_size_manual(values = c("ONS"=4,"simul"=1)) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(1/5,4))) +
  labs(fill="",color="") + xlab("") + ylab("thousands") + 
  scale_color_manual(values = c("black","red")) + # scale_fill_manual(values = c("black","red")) +
  theme_bw() + standard_theme + 
  theme(legend.position="top",axis.text.x=element_text(angle=0,size=14),
          axis.text.y=element_text(size=16),legend.text=element_text(size=19))
# save
if (F) {
  ggsave(paste0(folder_path,"pop_distrib_simul_ONS_2011_2021",
                ifelse(sum(pop_dyn[1,])>0,"_initcondcorr",""),".png"), 
         width=36,height=30,units="cm")
}

## mismatch in 2011
demogr_mismatch <- left_join(
bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
  ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>% 
    filter(grepl("India",Ethnicity) & grepl("foreign",ROB)) %>%
    mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
  rename(value_ons=value),
pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
  group_by(age,time) %>% summarise(value=sum(value)) %>%
  mutate(year=time+params$data_start_year)) %>%
  filter(year %in% c(2011,2021)) %>% 
  mutate(diff_ons_sim=value_ons-value) 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# for latents and incident cases

# SOLVE system
solution_age_tfrom_imm <- matrix(0,ncol=params$n_dim*4,nrow=params$max_t)
# ~0.5 sec
tic()
for (t_val in 2:params$max_t) {
solution_age_tfrom_imm[t_val,] <- solution_age_tfrom_imm[t_val-1,] + 
  latents_age_timefromimmigr_deriv(time=t_val,state_vars=solution_age_tfrom_imm[t_val-1,],
                                   parms=params)
}
toc() 

# dataframe of prevalence dynamics
preval_age_tfrom_imm <- solution_age_tfrom_imm[,1:(2*ncol(params$K_progr_slow))] %>% 
  data.frame() %>% mutate(time=0:(nrow(solution_age_tfrom_imm)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)) - 
           ifelse(as.numeric(gsub("X","",name))<=params$n_dim,0,1)*params$n_dim,
         n_t_imm=ceiling(var_num/(params$n_age))*age_resol,
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5),
         L_type=ifelse(as.numeric(gsub("X","",name))<=params$n_dim,"L_s","L_f") ) %>% 
    relocate(value,.after=last_col() ) %>%
    group_by(time,n_t_5yr,age_5yr,L_type) %>%
    summarise(value=sum(value)) %>%
    mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=ifelse(age_5yr>max_agelim/5,"85+",age)) 
# inspect
# preval_age_tfrom_imm %>% select(!c(agegroup,name,var_num)) %>% pivot_wider(names_from=age)

# dataframe of INCIDENT cases
incid_age_tfrom_imm <- solution_age_tfrom_imm[,
                   (2*nrow(params$K_progr_slow)+1):ncol(solution_age_tfrom_imm)] %>% 
  data.frame() %>% mutate(time=0:(nrow(solution_age_tfrom_imm)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(var_num=as.numeric(gsub("X","",name)),
         L_type=ifelse(var_num<=params$n_dim,"L_s","L_f"),
         var_num=var_num - ifelse(var_num<=params$n_dim,0,1)*params$n_dim,
         n_t_imm=ceiling(var_num/params$n_age)*age_resol,
         agegroup=var_num %% (max_agelim/age_resol),
         agegroup=ifelse(agegroup==0,max_agelim/age_resol,agegroup),
         age_val=agegroup*age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5) ) %>% 
  relocate(value,.after=last_col() ) %>%
  group_by(time,n_t_5yr,age_5yr,L_type) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(max_agelim/5-1),max_agelim/5,age_5yr),
         age=factor(ifelse(age_5yr>=max_agelim/5,"85+",age))) %>%
  group_by(L_type,n_t_5yr,age,age_5yr) %>% 
  mutate(value=value-lag(value,n=1L)) %>%
  relocate(c(value),.after=age)

# modelled rates per latent type
# per capita incident rates, modelled
if (F) {
left_join(incid_age_tfrom_imm,
          pop_age_tfrom_imm %>% rename(pop=value)) %>%
  mutate(year=time+params$data_start_year) %>% # rate=1e5*value/pop
  relocate(year,.after=time) %>%
  filter(year %in% c(2010:2012,2017:2018)) %>%
  pivot_wider(names_from=L_type) %>% # rate=1e5*value/pop
  relocate(year,.after=time) %>%
  mutate(L_t=L_s+L_f) %>% 
  pivot_longer(cols=c(L_s,L_f,L_t),names_to="L_type") %>%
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
# View(pop_age_tfrom_imm)

# join ETS with popul estimates to calc rates
ets_india_per_cap <- ETS_rates_per_pop %>%
  filter(year %in% c(2010:2012,2017:2018) & 
           grepl("India",ethgrp) & grepl("non",ukborn)) %>%
  mutate(source="ETS",pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>% 
  rename(age=age_grp5,`number of cases`=n,`rate per 100k pop`=rate_per_pop)

# per capita rates (modelled)
df_modelled_rates <- left_join(incid_age_tfrom_imm,
          pop_age_tfrom_imm %>% rename(pop=value)) %>%
  filter(age_5yr>2) %>%
  mutate(year=time+params$data_start_year) %>% # rate=1e5*value/pop
  relocate(year,.before=time) %>%
  filter(year %in% c(2011,2018)) %>%
  group_by(age,year) %>%
  summarise(value=sum(value),population=sum(pop[L_type %in% "L_s"])) %>%
  mutate(rate_per_pop=1e5*value/population,source="model",
         pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) 
# ets input
ets_input <- bind_rows(
ets_india_per_cap %>% 
  filter(age_grp5_num>=2) %>% 
  select(!c(ukborn,age_grp5_num,prop_per_yr,year_tot,pop_2011,pop_2021,year_groups)) %>% 
  pivot_longer(c(`rate per 100k pop`,`number of cases`),
               names_to="vartype"),
ets_india_per_cap %>% filter(age_grp5_num>=2 & year %in% c(2011,2018)) %>% 
  select(year,age,pop_2011,pop_2021) %>% 
  pivot_longer(c(pop_2011,pop_2021)) %>% 
  mutate(vartype="population",yearname=as.numeric(gsub("pop_","",name)),
         yearname=ifelse(yearname>2011,2018,yearname)) %>%
  filter(yearname==year) %>% select(!c(yearname)) %>%
  mutate(pop_data=gsub("pop_","ONS",name),source="ETS") %>% select(!name)
)

# generate plot (modelled vs data)
df_modelled_rates %>%
  rename(`rate per 100k pop`=rate_per_pop,`number of cases`=value) %>%
  pivot_longer(c(`rate per 100k pop`,`number of cases`,population),names_to="vartype") %>%
  mutate(vartype=factor(vartype,levels=c("rate per 100k pop","number of cases","population"))) %>%
ggplot(aes(x=age,y=value,group=year,color=source)) + # ,color=factor(year)
  facet_grid(vartype~pop_data,scales="free_y") + # L_type
  geom_line() + geom_point(size=2) + 
  geom_line(data=ets_input,alpha=1/3) + geom_point(data=ets_input,shape=21,size=3) +
  scale_y_log10() + # scale_y_continuous(limits=c(0,NA),expand=expansion(0.01,0)) + # 
  ggtitle("India TB case rates: ETS data vs model, 2011 & 2018/19") +
  scale_color_manual(values = c("black","red")) +
  xlab("") + ylab("") + labs(color="",linetype="") + 
  theme_bw() + standard_theme + theme(legend.position="top")
# if (F) {
#   p <- p + geom_text(
#     data=ets_india_per_cap %>% filter(age_grp5_num>=2 & year %in% c(2011,2018)),
#     aes(y=rate_per_pop*1.2,label=paste0(n,"\n(",round(1e2*n/rate_per_pop),"k)")),show.legend=F) +
#      geom_text(data=df_modelled_rates  %>% filter(year %in% c(2011,2018)),
#         aes(y=rate_per_pop*0.8,label=paste0(round(value),"\n(",round(1e2*value/rate_per_pop),"k)")),
#               show.legend=F) } # color="black",
# 
# ggsave
if (F) {
ggsave(paste0(folder_path,"annual_cases_rates_agedep_progr_model_data.png"), # _textvals
       width=44,height=30,units="cm")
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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# retired code (dustbin of history)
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
# tic(); pop_dyn <- ode(y=init_forborn_pop,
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
