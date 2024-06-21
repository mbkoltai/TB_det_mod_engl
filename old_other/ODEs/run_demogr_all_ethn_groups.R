ll_ODE_demogr_census <- list()
# ST_adjust <- T
dyn_plot_flag <- T

for (k_sel_eth in 1:length(unique(ons_2011_ethn_age_ROB$Ethnicity)[-6])) {

sel_ethn_group <- (unique(ons_2011_ethn_age_ROB$Ethnicity)[-6])[k_sel_eth]
message(sel_ethn_group)

# LOAD INPUTs -----

# ONS DATA -----
source("fcns/load_ONS_data.R") # ons_2011_ethn_age_ROB
# IMMIGR data and functions
source("fcns/immigr_forcing_fcn.R")
# EMIGR
fit_type <- c("joint_fit","sep_yr")[2]
# emigration rates for UK-born people and long-term immigrants
time_dep <- F #: are emigration rates for UKborn and longterm immigr time dependent?
sel_year_emigr <- 2011 #: if not time-dependent, selected year for emigr rate
flag_age_trunc <- T #: truncate emigration rates data, cut off values >72y (implausibly high)
source("fcns/load_emigr_rates.R")
# mortality
source("fcns/load_mort_rates.R")
# BIRTH
uniform_birth <- F
# if uniform (annual births = fixed % of total population [balancing deaths])
source("fcns/births_forcing_fcn.R")

# load ODE
source("ODEs/demogr_agestruct_ROB_ODE.R")
# scale up immigr flows?
# immigr_scaleup_other_source_cntrs <- T
source("fcns/immigr_scaleup_other_cntrs.R")
# load params
source("ODEs/params_demogr_agestruct_ROB_ODE.R")
params_demogr_agestruct_ROB_ODE$init_year <- 2011

# totals per age group
agegroup_totals <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>% 
                      group_by(agegroup) %>% summarise(value=sum(value)))$value

# run the simulation 2004-2011 to get the numbers for ST immigrants
param_init <- params_demogr_agestruct_ROB_ODE; param_init$init_year <- 1850
tic()
matr_init_sim <- ode(y=rep(0,n_age*n_subgrp),times=seq(0,2011-param_init$init_year,by=1/12), 
                    func=demogr_agestruct_ROB_ODE, parms=c(param_init,n_out=1),
                    forcing_immigr_num=fcn_interp_immigr_num_visa,
                    forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                    forcing_births=fcn_interp_births,
                    forcing_reimm=fcn_reimmigr_per_yr,
                    forcing_imm_settle=fcn_immed_settle)
toc()

# plot
if (F) {
matr_init_sim %>% data.frame() %>% pivot_longer(!time) %>%
    mutate(time=time+param_init$init_year) %>%
    filter(time>1980) %>%
  mutate(comp_number=as.numeric(gsub("X","",name)),
         dem_group=ifelse(comp_number<=8,"ukborn",ifelse(comp_number<=16,"LT_immigr","ST_immigr")),
         ROB=ifelse(comp_number<=8,"UK-born","foreign-born"),
         agegroup=ifelse(comp_number %% 8 > 0,comp_number %% 8,8) ) %>%
    filter(grepl("foreign",ROB)) %>%
ggplot(aes(x=time,y=value/1e3,color=dem_group,group=dem_group)) + 
    geom_line() + # geom_point() +
    geom_hline(data=ons_2011_ethn_age_ROB %>% filter(grepl(sel_ethn_group,Ethnicity) & grepl("foreign",ROB)) %>% 
                 mutate(agegroup=as.numeric(agegroup)),aes(yintercept = value/1e3),) +
    facet_grid(ROB~agegroup,scales="free") + 
    xlab("") + ylab("thousand ppl") + theme_bw()
}

# fill in values at last time point to ST
t_end <- nrow(matr_init_sim)
ST_props <- array(matr_init_sim[t_end,1+(2*n_age+1):(3*n_age)] / 
  (matr_init_sim[t_end,1+(1*n_age+1):(2*n_age)] + matr_init_sim[t_end,1+(2*n_age+1):(3*n_age)]) )
if (no_initial_ST) {
  ST_props <- rep(0,n_age)
}
message(paste0(sel_ethn_group, ", % ST immigrants in 2011: ", paste0(round(100*ST_props,1),collapse="%, ")))
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_ST <- ST_props * (1-prop_uk_nonukborn_LT_ST_ons2011$ukborn)
# remainder of 2011 popul is LT immigrant
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_LT <- (1-ST_props) * (1-prop_uk_nonukborn_LT_ST_ons2011$ukborn)

# init condition
init_pop_demogr <- array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                       function(x) agegroup_totals*x)))

### RUN ODE system -----
tic()
matr_sol_dem <- ode(y=init_pop_demogr,times=seq(0,11,by=1/12), 
                    func=demogr_agestruct_ROB_ODE,
                    parms=c(params_demogr_agestruct_ROB_ODE,n_out=1),
                    forcing_immigr_num=fcn_interp_immigr_num_visa,
                    forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                    forcing_births=fcn_interp_births,
                    forcing_reimm=fcn_reimmigr_per_yr,
                    forcing_imm_settle=fcn_immed_settle)
toc()

# PLOT dynamics
if (dyn_plot_flag) {
xx <- matr_sol_dem %>% 
  as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(agegrp=((as.numeric(name)-1) %% n_age)+1,
         agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp],
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
           floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1],
         ROB=ifelse(grepl("non",demogr),"foreign-born","UK-born") ) %>%
  group_by(time,agegroup,ROB) %>% mutate(value_tot_forborn=sum(value)) 
# plot
xx %>%
ggplot(aes(x=time,y=value,group=demogr,color=demogr)) + 
  geom_line(linewidth=1) +
  geom_line(data=xx %>% filter(ROB %in% "foreign-born") %>% 
              mutate(demogr="all_non_UK",value=value_tot_forborn) %>% unique(),
            color="black") + 
  geom_point(data = ons_data_2011_2021 %>% filter(Ethnicity %in% sel_ethn_group),color="black") +
  facet_grid(ROB~agegroup,scales = "free_y") + ggtitle(sel_ethn_group) + # scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="top")
  # save
  ggsave(paste0("output/ODEs/demogr/country_dyn/",sel_ethn_group,".png"),
         width=44,height=22,units="cm")
}

ode_demogr_census <- matr_sol_dem %>% 
  as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(agegrp=((as.numeric(name)-1) %% n_age)+1,
         agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp],
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
           floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1],
         ROB=ifelse(grepl("non",demogr),"foreign-born","UK-born") ) %>%
  select(!c(agegrp,name)) %>% pivot_wider(names_from = demogr) %>% 
  mutate(nonukborn=nonUK_LT+nonUK_ST) %>% 
  pivot_longer(!c(time,agegroup,ROB),names_to="demogr") %>%
  filter(!is.na(value) & demogr %in% c("nonukborn","ukborn") & 
           time %in% (c(2011,2021)-params_demogr_agestruct_ROB_ODE$init_year) ) %>% 
  mutate(Year=time+params_demogr_agestruct_ROB_ODE$init_year) %>%
  select(Year,agegroup,ROB,value) %>% pivot_wider(names_from=Year,names_prefix = "value_") %>%
  mutate(abs_diff_2021_2011=value_2021-value_2011,
         pct_diff_2021_2011=100*abs_diff_2021_2011/value_2021,source="ODE",
         Ethnicity=sel_ethn_group)

ll_ODE_demogr_census[[k_sel_eth]] <- ode_demogr_census
}
