# wrapper file 
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs","socialmixr","httr"), 
       library, character.only=T)
# load bespoke functions
source("fcns/main_fcns.R")

# model specif
n_subgrp <- 3
sel_ethn_group <- "India"
varnames_all <- c("S","L_f","L_s",
                  "preP","preEP",
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")
# LOAD INPUTs
# ONS DATA
source("fcns/load_ONS_data.R")
# (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>%
#   group_by(agegroup) %>% summarise(value=sum(value)))$value
# IMMIGR
source("fcns/immigr_forcing_fcn.R")
# EMIGR
fit_type <- c("joint_fit","sep_yr")[2]
# emigration rates for UK-born people and long-term immigrants
time_dep <- F # : are emigration rates for UKborn and longterm immigr time dependent?
sel_year_emigr <- 2011 # : if not time-dependent, selected year for emigr rate
flag_age_trunc <- T # : truncate emigration rates data, cut off values >72y (implausibly high)
source("fcns/load_emigr_rates.R")
# mortality
source("fcns/load_mort_rates.R")
# BIRTH
uniform_birth <- F
# if uniform (annual births = fixed (age-indenpendent) % of total population [balancing deaths])
source("fcns/births_forcing_fcn.R")
# indices
# source("fcns/create_state_var_inds.R")

# load ODE
source("ODEs/demogr_agestruct_ROB_ODE.R")
# load params
source("ODEs/params_demogr_agestruct_ROB_ODE.R")
# params_demogr_agestruct_ROB_ODE$emigr_coeffs[(n_age*2+1):(n_age*3)] <- 0

# set proportion of short-term migrants to 0 for init state
ll_prop <- prop_uk_nonukborn_LT_ST_ons2011
ll_prop$nonukborn_LT <- ll_prop$nonukborn_ST+ll_prop$nonukborn_LT
ll_prop$nonukborn_ST <- ll_prop$nonukborn_ST*0

# init condition
init_pop_demogr <- array(unlist(lapply(ll_prop, function(x) 
  (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>% 
     group_by(agegroup) %>% summarise(value=sum(value)))$value*x)))

# test ODE
# derivatives
round(t(matrix(unlist(demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr, 
                         param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=1), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births) ),nrow=n_age)))
# processes separately
round( cbind(init=init_pop_demogr,
             demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr,
                         param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=2), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births) %>% data.frame())  %>%
         mutate(change=birth+immigr-death-emigr-age_out+age_in), 1)  %>% View()
# init state
round(t(matrix(init_pop_demogr,nrow=8)))

# RUN ODE system
tic()
matr_sol_dem <- ode(y=init_pop_demogr,times=seq(0,20,by=1/12), 
           func=demogr_agestruct_ROB_ODE,
           parms=c(params_demogr_agestruct_ROB_ODE,n_out=1),
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births)
toc()

# to dataframe
sol_demogr <- matr_sol_dem %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(agegrp=((as.numeric(name)-1) %% n_age)+1,
         agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp],
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
           floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1],
         ROB=ifelse(grepl("non",demogr),"foreign-born","UK-born") ) %>%
  select(!c(agegrp,name)) %>% pivot_wider(names_from = demogr) %>% 
  mutate(nonukborn=nonUK_LT+nonUK_ST) %>% 
  pivot_longer(!c(time,agegroup,ROB),names_to="demogr") %>%
  filter(!is.na(value)) %>%
  group_by(agegroup,ROB,demogr) %>%
  mutate(value_norm=value/value[time==0],value_norm_log2=log2(value_norm))
# ONS age group sizes (not showing compartments)
ons_data_2011_2021 <- bind_rows(
  ons_2011_ethn_age_ROB %>% mutate(time=0),
  ons_2021_ethn_age_ROB %>% mutate(time=10)) %>% 
  filter(Ethnicity %in% sel_ethn_group) %>% 
  mutate(demogr=ifelse(grepl("foreign|Non-UK",ROB),"nonukborn","ukborn"),
         ROB_agegroup=paste0(agegroup," (",ifelse(grepl("foreign",ROB),"nonukb","ukb"),")"),
         ROB_agegroup=factor(ROB_agegroup,levels=unique(ROB_agegroup)))

# plot
sel_var <- c("value","value_norm","value_norm_log2")[1]
sol_demogr %>% filter(time<=11) %>%
ggplot(aes(x=time,y=get(sel_var)/ifelse(sel_var %in% "value",1e3,1),color=demogr)) + # /1e3
  facet_grid(ROB~agegroup,scales="free_y") +
  geom_line() + 
  geom_point(data=ons_data_2011_2021 %>% group_by(agegroup,ROB) %>% 
               mutate(value_norm=value/value[time==0],value_norm_log2=log2(value_norm)),
             color="black",size=2,alpha=1/2) +
  xlab("") + ylab(sel_var) + 
  # scale_y_log10() + # scale_y_continuous(limits = c(0,NA),expand = expansion(0.01,0)) +
  scale_color_manual(values=c("darkgreen","red","black","black")) +
  theme_bw() + standard_theme + theme(legend.position="top")
