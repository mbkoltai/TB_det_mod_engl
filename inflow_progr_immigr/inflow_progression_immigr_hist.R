### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load functions
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality calculation
source("inflow_progr_immigr/functions/mortality_calc.R")
# mort rate / year / person
(death_rate_per_yr %>% filter(year==2020 & age<90) %>% 
    ungroup() %>% select(year,age_group,rate_per_yr_aggr) %>% 
    unique())$rate_per_yr_aggr %>% plot(type="b")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("inflow_progr_immigr/functions/load_immigr_data.R")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6)
# fast latent -> disease progression rate coeff (per year)
# sigma_F_val <- 1/5
# years after immigration during which there is fast emigration
fast_emigr_dur <- 5
LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=70,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=60/2.5,slow_progr_expdep=3/10,
                         m_india_agestruct=matr_india_agestruct,
                         m_india_deaths_by_age=matr_india_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
source("inflow_progr_immigr/functions/construc_param_list.R")
# plot(cntr_orig_params$sigma_S,type="b",ylim=c(0,max(cntr_orig_params$sigma_S)*1.1))

folder_path <- paste0("output/inflow_progr_immigr/model_data_comp/",
                      ifelse(LT_emigr==1,"LTemig",""),
                      "_pF",round(cntr_orig_params$p_F,2),
                      "_sigmaS",cntr_orig_params$sigma_S_baseval,
                      "_sigmaSagedep",round(cntr_orig_params$slow_progr_expdep,2),
                      "_sigmaF",round(cntr_orig_params$sigma_F,2),
                      "_initFoI",round(cntr_orig_params$foi_init,2),"/")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# INCLUDE forcing functions in `params` list
source("inflow_progr_immigr/functions/params_forcing_functions.R")

# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# COUNTRY of ORIGIN (separate model, doesnt have to be run)

source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")
# source("inflow_progr_immigr/cntr_of_orig_inf_model.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# SOLVE EQUATIONS for population dynamics IN THE UK

# create matrix
m_pop_dyn_dom <- matrix(0,ncol=joint_CoB_UK_params$n_dim,
                        nrow=joint_CoB_UK_params$max_t+1)
# RUN (~0.2s)
tic()
for (n_t in 2:nrow(m_pop_dyn_dom)) {
  m_pop_dyn_dom[n_t,] <- m_pop_dyn_dom[n_t-1,] +
    pop_linear_age_timefromimmigr_deriv(time=n_t,
                                        state_vars=m_pop_dyn_dom[n_t-1,],
                                        parms=joint_CoB_UK_params) }
toc()
# adjust init values
flag_initcond_adj=T
source("inflow_progr_immigr/functions/corr_init_val.R")

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=m_pop_dyn_dom,
                           pop_dom_pars=joint_CoB_UK_params,age_max=90)

# PLOT (aggregate ONLY by age, not time since immigr)
source("inflow_progr_immigr/functions/dom_pop_dyn_plots.R")
pp_dom_pop_dyn
# save
if (F) {
  paste0(folder_path,"m_pop_dyn_dom_byage_ONS",
         ifelse(sum(m_pop_dyn_dom[1,])>0,"_initcondcorr",""),".png") %>% 
    ggsave(width=44,height=22,units="cm")
}

# plot distrib (in 2011 and 2021)
pp_dom_pop_distr
# save
if (F) {
  ggsave(paste0(folder_path,"pop_distrib_simul_ONS_2011_2021",
                ifelse(sum(m_pop_dyn_dom[1,])>0,"_initcondcorr",""),".png"),
         width=36,height=30,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step <- 1/2
t_max <- with(cntr_orig_params,length(sim_start_yr:sim_end_yr))*(1/joint_CoB_UK_params$time_step)
joint_dde_sol <- matrix(0,ncol=joint_CoB_UK_params$n_age*4+
                          joint_CoB_UK_params$n_dim*2,nrow=t_max)
# init cond
for (k in 1:(1/joint_CoB_UK_params$time_step)) {
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age) + 3*joint_CoB_UK_params$n_age] <- 1e3 
}

# RUN SIMULATION
tic()
source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT RESULTS in country of orig
# check country of origin prevalence
val_abline=20
source("inflow_progr_immigr/functions/CoB_prevalence_plot.R")

# check country-of-origin dynamics
source("inflow_progr_immigr/functions/CoB_perc_pop_plot.R"); pp

# CoB inf dynamics
pp_cob_inf

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Results in country of immigration (England)
# create dataframe of incident cases from `joint_dde_sol`
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=joint_dde_sol,
      joint_params=joint_CoB_UK_params,CoB_params=cntr_orig_params)

# ETS data
df_ets_plot <- ETS_time_since_entry_aggr %>% select(!age) %>%
  filter(grepl("India",ethgrp)) %>% 
  rename(age=age_grp5,n_t_5yr=yr_since_imm) %>%
  mutate(age=as.character(age),age=factor(gsub("-",",",age),
          levels=levels(incid_age_tfrom_imm$age)) ) %>%
  group_by(year,age,n_t_5yr) %>% summarise(value=sum(n)) 

# PLOT by time-since-entry (only)
bind_rows(incid_age_tfrom_imm %>%
            group_by(n_t_5yr,year) %>%
            summarise(value=sum(value),type="model"),
          df_ets_plot %>% group_by(n_t_5yr,year) %>%
            summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% c(2006:2018)) %>%
ggplot(aes(x=n_t_5yr,y=value,color=type)) +
  facet_wrap(~year,scales = "free_y") + # 
  geom_line(aes(linewidth=type)) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(0,2/3)) + 
  scale_size_manual(values=c(2,0)) +
  scale_color_manual(values=c("red","black")) +  #scale_y_log10() +
  xlab("yrs since entry") + ylab("n cases") + labs(color="",linewidth="",size="") +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9))
# save
if (F) {
  ggsave(paste0(folder_path,"annualcases_by_tsinceimm.png"),
         width=44,height=22,units="cm")
}

# plot by age (x: age, panels: year of case, y: number of cases)
bind_rows(
    incid_age_tfrom_imm %>%
      group_by(age,year) %>%
      summarise(value=sum(value),type="model"),
    df_ets_plot %>% group_by(age,year) %>%
      summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% c(2006:2018)) %>% 
ggplot(aes(x=age,y=value,color=type,group=type)) + facet_wrap(~year) +
  geom_line(aes(linewidth=type)) + geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(1/18,2/3)) + scale_size_manual(values=c(2,0)) +  
  scale_color_manual(values=c("red","black")) + 
  xlab("") + ylab("n cases") + labs(color="",linewidth="",size="") +
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
        legend.position="top")

# save
if (F) {
  ggsave(paste0(folder_path,"annual_cases_agedep_progr_model_data.png"),
         width=44,height=30,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### 
# abs numbers, pop, case rate per capit
df_modelled_rates <- left_join(
  incid_age_tfrom_imm %>% 
    mutate(time=time-min(incid_age_tfrom_imm$time),
           year=time+joint_CoB_UK_params$data_start_year,
           pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>%
    filter(year %in% c(2011,2018)),
  pop_age_tfrom_imm %>% rename(pop=value) %>%
    mutate(year=time+joint_CoB_UK_params$data_start_year) %>%
    filter(year %in% c(2011,2021)) %>%
    mutate(pop_data=ifelse(year<=2012,"ONS2011","ONS2021")),
  by=c("pop_data","n_t_5yr","age_5yr","age")) %>%
  # filter(age_5yr>2) %>%  # rate=1e5*value/pop
  # relocate(year,.before=time)  %>%
  group_by(age,pop_data) %>%
  summarise(value=sum(value),population=sum(pop[L_type %in% "L_s"])) %>%
  mutate(rate_per_pop=1e5*value/population,source="model") 

# PLOT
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# DUSTBIN of HISTORY
# source("fcns/main_fcns.R")