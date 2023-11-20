# age-structured TB model
# rm(list=ls())
# load libraries
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs","socialmixr","httr"), 
       library, character.only=T)
# load bespoke functions
source("fcns/main_fcns.R")

# state variables
varnames_all <- c("S","L_f","L_s",
                  "preP","preEP",
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ONS census 2011/2021 data --------------
# demographic data (population sizes in 2011 and 2021)

# select ethnic group
sel_ethn_group <- "India"
# number of subgroups PER age group (UKborn, nonUK-longterm, nonUK-shortterm)
n_subgrp <- 3

# load data
source("fcns/load_ONS_data.R")
# loads:
# ons_2011_ethn_age_ROB, ons_2021_ethn_age_ROB, prop_ukborn_ons2011, starting_pop_2011_L_6c

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### non-UK-born immigration data --------------

# non-UK-born immigration data
# source("fcns/load_nonukborn_immigr_data.R")

source("fcns/immigr_forcing_fcn.R")
# loads:
# "age_distrib_visatype","EmmSurvModelParams_3v6c_ForIBM","imm_LT_Visa_EntryYear","immigr_flows_agedistrib",
# "prop_imm_LT_EntryYear","prop_uk_nonukborn_LT_ST_ons2011"
# interpolation functions
# functions created: fcn_interp_immigr_num_visa, fcn_interp_immigr_p_LT_visa

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### emigration rates --------------

# fitting emigration rates of SHORT-TERM immigrants
fit_type <- c("joint_fit","sep_yr")[1]
# emigration rates for UK-born people and long-term immigrants
time_dep <- F # : are emigration rates for UKborn and longterm immigr time dependent?
sel_year_emigr <- 2011 # : if not time-dependent, selected year for emigr rate
flag_age_trunc <- T # : truncate emigration rates data, cutting off values above 72y (implausibly high)
# LOAD rates
source("fcns/load_emigr_rates.R")
# check: `emig_rates_ukborn_nonukbLT_nonukb_ST`

# loads:
# joint_estimates_cntr_visacat -> `emig_rates_ukborn_nonukbLT_nonukb_ST`

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### mortality rates (per year per capita) --------------

source("fcns/load_mort_rates.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### birth rates --------------

uniform_birth <- F
# if uniform (annual births = fixed (age-indenpendent) % of total population [balancing deaths])
source("fcns/births_forcing_fcn.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### Contact matrix --------------
# (`cont_matr_eth`)

source("fcns/create_contact_matrix.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
###  INDICES (for state variables) --------------
# state_var_inds, list_uk_nonuk_inds 

source("fcns/create_state_var_inds.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### load parameters --------------
# parameter file uses some global parameters, check this
lapply(c("ODEs/TB_agestruct_ROB_ODE.R","ODEs/params_TB_agestruct_ROB_ODE.R"), source) 

# test ODE function (single time point)
tic()
matrix(unlist(TB_agestruct_ROB_ODE(time=1,param_vals=params_TB_agestruct_ROB_ODE, 
                     state_vars=rep(1,n_age*n_subgrp*length(varnames_all)),
                     forcing_immigr_num=fcn_interp_immigr_num_visa,
                     forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                     forcing_births=fcn_interp_births)),nrow = n_age*n_subgrp)
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### initial conditions --------------

### ### 

# proportions of ukborn/LT/ST immigrants per age group prop_uk_nonukborn_LT_ST_ons2011
# source("fcns/load_nonukborn_immigr_data.R")
round(t(matrix(unlist(prop_uk_nonukborn_LT_ST_ons2011),nrow=n_age)),3)

#  setting shortterm % to ~0
rescale_prop_immigr_ST <- F
if (rescale_prop_immigr_ST){
  prop_imm_ST_manual <- 0
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_ST <- rep(prop_imm_ST_manual,n_age); 
names(prop_uk_nonukborn_LT_ST_ons2011$nonukborn_ST) <- names(prop_uk_nonukborn_LT_ST_ons2011$nonukborn_LT)
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_LT <- 1 - (prop_uk_nonukborn_LT_ST_ons2011$ukborn+prop_imm_ST_manual)
}
### ###  

init_inf <- 10
initial_state <- c( array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, # susceptibles
                        function(x) (sum(ethn_demogr)*ethn_demogr/sum(ethn_demogr)-init_inf)*x))),
                    rep(10,n_age*n_subgrp), # initial latents
                    rep(0,n_age*length(varnames_all)*n_subgrp-2*n_subgrp*n_age) )
# check totals by age and demogr
fcn_reshape_vect_age_demogr_df(agegrp_vect=unique(ons_2011_ethn_age_ROB$agegroup),
                                  N_age=n_age,N_subgrp=n_subgrp,input_vector=initial_state) 
# compare with:
ons_2011_ethn_age_ROB %>% filter(grepl("India",Ethnicity)) %>% 
  pivot_wider(names_from=ROB) %>% select(agegroup,UK,`Non-UK`)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### run ODE system --------------
# lapply(c("ODEs/TB_agestruct_ROB_ODE.R","ODEs/params_TB_agestruct_ROB_ODE.R"),source)

tic()
sol <- ode(y=initial_state,times=seq(0,10,by=1/12), 
           func=TB_agestruct_ROB_ODE, parms=params_TB_agestruct_ROB_ODE,
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births)
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### reshape ODE output --------------
#  (~0.5 sec)

solution_TB_agestruct_ODE <- sol %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(comp=factor(varnames_all[floor((as.numeric(name)-1)/(n_age*n_subgrp))+1],
                     levels=varnames_all),
         agegrp=((as.numeric(name)-1) %% n_age)+1,
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
                  floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1])

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### inspect/plot ODE output --------------
# ratio final/initial state
sum( (solution_TB_agestruct_ODE %>% filter(time == max(time)))$value)/
  sum( (solution_TB_agestruct_ODE %>% filter(time == min(time)))$value)

# compare age distrib and UK/nonUK 
simul_age_distr_2021 <- fcn_reshape_vect_age_demogr_df(
      agegrp_vect=unique(ons_2011_ethn_age_ROB$agegroup),
      N_age=n_age,N_subgrp=n_subgrp,
      input_vector=(solution_TB_agestruct_ODE %>% filter(time == 10))$value) %>%
  mutate(`foreign-born`=nonukborn_LT+nonukborn_ST) %>% 
  select(!c(nonukborn_LT,nonukborn_ST))


# age structure comparison: ONS 2021 vs simulation
bind_rows(
  ons_2021_ethn_age_ROB %>% 
            filter(grepl("India",Ethnicity)) %>% mutate(source="ONS 2021 DATA"),
  simul_age_distr_2021 %>% 
            pivot_longer(contains("born"),names_to="ROB") %>% 
    mutate(source="simulation")) %>%
ggplot(aes(x=agegroup,y=value/1e3,color=source,fill=source,group=source)) + 
  facet_wrap(~ROB,scales="free_y") + # geom_line(linewidth=1.2) + geom_point() + 
  geom_bar(stat="identity",position="dodge") +
  xlab("") + ylab("thousand ppl") + labs(fill="",color="") +
  scale_y_continuous(expand=expansion(mult=c(5e-3,0.02))) + # scale_y_log10() + # 
  theme_bw() + standard_theme + ggtitle(sel_ethn_group) + 
  theme(legend.position="top",legend.text=element_text(size=15))
# save
ggsave(paste0("output/ODEs/age_distrib2021_comparison_",sel_ethn_group,".png"),
       width=36,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
###  PLOT dynamics --------------

# plot age group sizes (not showing compartments)
ons_data_2011_2021 <- bind_rows(
  ons_2011_ethn_age_ROB %>% mutate(ROB=ifelse(grepl("Non-UK",ROB),"foreign-born","UK-born"),time=0),
  ons_2021_ethn_age_ROB %>% mutate(time=10)) %>% 
    filter(Ethnicity %in% sel_ethn_group) %>% 
    mutate(demogr=ifelse(grepl("foreign|Non-UK",ROB),"nonukborn","ukborn"),
           ROB_agegroup=paste0(agegroup," (",ifelse(grepl("foreign",ROB),"nonukb","ukb"),")"),
           ROB_agegroup=factor(ROB_agegroup,levels=unique(ROB_agegroup)))
# PLOT
scaling_f <- c(1,1/1e3)[1]
solution_TB_agestruct_ODE %>%
  mutate(agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% 
  group_by(time,demogr,agegroup) %>% summarise(value=sum(value)) %>%
  mutate(ROB=ifelse(grepl("nonUK",demogr),"foreign-born","UK-born")) %>% 
  pivot_wider(names_from = demogr) %>% mutate(nonukborn=nonUK_LT+nonUK_ST) %>%
  pivot_longer(!c(time,agegroup,ROB),names_to="demogr") %>% 
  filter(!is.na(value) & time<=10) %>% 
  mutate(ROB_agegroup=paste0(agegroup," (",ifelse(grepl("foreign",ROB),"nonukb","ukb"),")"),
         ROB_agegroup=factor(ROB_agegroup,levels=unique(ROB_agegroup))) %>%
ggplot(aes(x=time,y=value*scaling_f,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=3/4) + # scale_linewidth_continuous(limits=c(0.5,1.2)) +
  geom_point(data=ons_data_2011_2021,color="black",size=2.5,show.legend=F,alpha=2/3) +
  facet_wrap(~ROB_agegroup,scales="free_y") + # scale_y_log10() + 
  scale_color_manual(values=c("darkgreen","red","black","black")) +
  labs(color="") + xlab("") + ylab(paste0(ifelse(scaling_f==1,"","thousand "),"individuals")) + 
  scale_y_log10() + # scale_y_continuous(limits=c(0,NA)) + # 
  theme_bw() + standard_theme + theme(strip.text=element_text(size=13)) + ggtitle(sel_ethn_group)
## save
ggsave(paste0("output/ODEs/simul_test_by_age_dem_",sel_ethn_group,".png"),
       width=44,height=22,units="cm")

# init comp
(ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>% pivot_wider(names_from=ROB))[,c("UK","Non-UK")]
round(matrix(initial_state[1:(n_subgrp*n_age)],nrow=n_age))

# comp~agegrp + demogr by color
solution_TB_agestruct_ODE %>% filter(time %% 1==0) %>%
  mutate(value=ifelse(value>1e-3,value,NA),
         agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=1.1) + facet_grid(comp~agegrp,scales="free_y") + 
  labs(color="") + xlab("") + ylab("# individuals") + scale_y_log10() + 
  theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=8),legend.position="top")
## save
ggsave(paste0("output/ODEs/simul_test_ylog.png"), width=44,height=22,units="cm")

# plot compartments (not showing AGE)
solution_TB_agestruct_ODE %>% # filter(time %% 1==0) %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% #
  group_by(time,demogr,comp) %>% summarise(value=sum(value)) %>%
  mutate(value=ifelse(value<1/100,NA,value)) %>% 
  filter(time<20 & grepl("S|L_|pre|P_u",comp)) %>%
  mutate(RoB=ifelse(grepl("nonUK",demogr),"nonUK","UK")) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=1.2) + facet_grid(RoB~comp,scales="free_y") + scale_y_log10() + 
  labs(color="") + xlab("") + ylab("no. of individuals") + # scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + standard_theme + theme(legend.position="top")
## save
ggsave(paste0("output/ODEs/simul_test_by_comp_dem_",sel_ethn_group,".png"),
       width=44,height=22,units="cm")

# inspect output
View(  solution_TB_agestruct_ODE %>% filter(demogr %in% "nonUK_LT") %>% 
         mutate(comp_age=paste0(comp,"_",agegrp),value=round(value,1)) %>% 
         select(!c(comp,agegrp,name)) %>% 
         pivot_wider(names_from = comp_age))
View(  solution_TB_agestruct_ODE %>% filter(demogr %in% "ukborn") %>% 
         mutate(comp_age=paste0(comp,"_",agegrp),value=round(value,1)) %>% 
         select(!c(comp,agegrp,name)) %>% 
         pivot_wider(names_from = comp_age))

solution_TB_agestruct_ODE %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% #
  # group_by(time,demogr,comp) %>% summarise(value=sum(value)) %>%
  filter(time<24 & value > 1e-1 & grepl("S|L_|P_u",comp)) %>% #  & (time %% 1 ==0) & !comp %in% "S"
ggplot(aes(x=time,y=value,group=interaction(agegrp,demogr),color=factor(demogr))) + 
  geom_line() + geom_point(size=1/3) + 
  facet_wrap(~comp,scales="free_y") + scale_y_log10() + 
  labs(color="") + xlab("") + ylab("no. of individuals") + # scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + standard_theme + theme(legend.position="top")

### ### ### ### ### ### ### ### ### 
# RUN ODE system
lapply(paste0("ODEs/",c("TB_agestruct_ROB_ODE.R","params_TB_agestruct_ROB_ODE.R")),source)
params_TB_agestruct_ROB_ODE$beta <- unlist(lapply(c(1,8,8), function(x) rep(x,n_age)*10))
tic(); xx <- ode(y=list(initial_state,as.numeric(sol[nrow(sol),-1]))[[2]],
                 times=seq(0,50,by=1/12), 
          func=TB_agestruct_ROB_ODE, parms=params_TB_agestruct_ROB_ODE,
          forcing_immigr_num=fcn_interp_immigr_num_visa,
          forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
          forcing_births=fcn_interp_births ); toc()

xx %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(comp=factor(varnames_all[floor((as.numeric(name)-1)/(n_age*n_subgrp))+1],
                     levels=varnames_all),
         agegrp=((as.numeric(name)-1) %% n_age)+1,
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
           floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1],
         demogr=factor(demogr,levels=c("ukborn","nonUK_LT","nonUK_ST")))  %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>%
  group_by(time,comp,demogr) %>% summarise(value=sum(value)) %>%
  # filter(value > 1e-1) %>% #  time<24 &  & grepl("L_|preP|preEP",comp)
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + # interaction(agegrp,demogr)
  geom_line(linewidth=1.1) + # geom_point(size=1/3) + 
  facet_wrap(~comp,scales="free_y") + scale_y_log10() + # scale_y_continuous(limits=c(0,NA)) +
  labs(color="") + xlab("") + ylab("no. of individuals") + 
  theme_bw() + standard_theme + theme(legend.position="top")
# save
ggsave(paste0("output/ODEs/simul_test_by_comp_dem_age.png"), width=44,height=22,units="cm")
