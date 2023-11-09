# age-structured TB model
# rm(list=ls())
# load libraries
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs","socialmixr","httr"), 
       library, character.only=T)
# load bespoke functions
source("fcns/fcns.R")

# state variables
varnames_all <- c("S","L_f","L_s",
                  "preP","preEP",
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# demographic data

# number of subgroups PER age group (UKborn, nonUK-longterm, nonUK-shortterm)
n_subgrp <- 3

# ONS 2021 data
ons_custom_filtered_2021 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-11-01T12 27 58Z.csv") 

# process to have same ethn grp names etc as IBM
# sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White")
# ons_2021_orig_ethn <- fcn_ons_census_agegr_ethn(
#     ons_custom_filtered_2021,
#     sel_ethn_grps_ins_code=c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White: ")) 
# # all White groups
# ons_custom_filtered_2021 %>% filter(grepl("White",`Ethnic group (20 categories)`)) %>% 
#   group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))
# # Africans
# ons_custom_filtered_2021 %>% filter(grepl("African",`Ethnic group (20 categories)`)) %>% 
#   group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))
# aggregate all white groups into one
ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(
  ons_custom_filtered_2021,
  sel_ethn_grps_ins_code=c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White: ")) %>%
    group_by(Ethnicity,ROB,agegroup) %>%
    summarise(value=sum(Observation))
# cut points for age brackets
age_cutpoints <- as.numeric(gsub(".*?([0-9]+).*", "\\1", 
                        unique(ons_2021_ethn_age_ROB$agegroup))[-1])
n_age <- length(unique(ons_2021_ethn_age_ROB$agegroup))

# ONS 2011 data (as read in by IBM)
# mapping for IBM input files
data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv")
# read in 2011 ONS data
starting_pop_2011_L_6c <- fcn_readin_or_downloadgithub(url_path = url_list[1],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="starting_pop_2011_L_6c.csv")
# aggregate
ons_2011_ethn_age_ROB <- left_join(
  starting_pop_2011_L_6c,
  data_col_dict %>% filter(name %in% "ROB") %>% 
            select(num_value,meaning) %>% rename(ROB=num_value)) %>% 
  select(!ROB) %>% rename(ROB=meaning) %>%
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F),
         agegroup=unique(ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(Ethnicity,ROB,agegroup) %>% summarise(value=sum(Value))
# totals (merging all age groups)
# ons_2011_total_pops <- ons_2011_ethn_age_ROB %>% group_by(Ethnicity,ROB) %>%
#     summarise(value=sum(value))

# select ethnicity
sel_ethn_group <- "India"

# proportion UK-born in 2011
prop_ukborn_ons2011 <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>%
                  group_by(agegroup) %>% summarise(prop_uk=value[ROB %in% "UK"]/sum(value)))$prop_uk
names(prop_ukborn_ons2011) <- unique(ons_2011_ethn_age_ROB$agegroup)
# proportion of short vs long term migrants
EmmSurvModelParams_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("EmmSurv",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="EmmSurvModelParams_3v6c_ForIBM.csv")
# proportion of long-term immigrants
prop_imm_LT_EntryYear <- EmmSurvModelParams_3v6c_ForIBM %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(EntryYear,Visa) %>% mutate(bad_fit=any(Value==(-1))) %>% filter(!bad_fit) %>%
  group_by(EntryYear,Visa) %>% 
  summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],longterm_imm=p*I0) %>%
  group_by(EntryYear) %>% summarise(prop_imm_LT=sum(longterm_imm)/sum(I0))
# list with all proportions
prop_uk_nonukborn_LT_ST_ons2011 <- list(ukborn=prop_ukborn_ons2011, 
           nonukborn_LT=(1-prop_ukborn_ons2011)*mean((prop_imm_LT_EntryYear %>% filter(EntryYear<2011))$prop_imm_LT), 
           nonukborn_ST=(1-prop_ukborn_ons2011)*(1-mean((prop_imm_LT_EntryYear %>% filter(EntryYear<2011))$prop_imm_LT)))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# immigration-emigration flows for non-UK-born with age distribution

# `EmmSurvModelParams_3v6c_ForIBM` does not have age distrib,
# so we need to combine it with `JointAgeSexDistr_3v6c_ForIBM`

if (file.exists(file = "data/demogr_migration_data/immigr_flows_agedistrib.csv")) {
  immigr_flows_agedistrib <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv")
} else {
  immigr_flows_agedistrib <- fcn_immigr_age_distrib(source_name="JointAgeSexDistr_3v6c_ForIBM",urllist=url_list,
                         folderpath="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
                         plot_flag=T,ons_dataframe=ons_2011_ethn_age_ROB)
} # note: the I0 column is the sum for ALL visa type for that age group, not just for the given subcateg

# we need 3 forcing functions: one per visa type, because this is changing y-o-y
# (age distrib for GIVEN VISA TYPE is not changing per year!)
age_distrib_visatype <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(agegroup,Visa) %>% summarise(age_share=unique(age_share)) %>%
  pivot_wider(names_from = Visa,values_from = age_share) # check: colSums(age_distrib_visatype[,2:4])
# time series of p values per Visa Type
imm_LT_Visa_EntryYear <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(Visa,EntryYear) %>% summarise(p=unique(p),total=unique(I0)) %>%
  group_by(Visa) %>% mutate(p_synth=na.locf(na.approx(p, na.rm=FALSE)))

# interpolation functions
source("fcns/immigr_forcing_fcn.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality rates (per year per capita)
mort_2011_2060_L_6c_Ext <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("mort_",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="mort_2011_2060_L_6c_Ext.csv")

# aggregate mortality
mort_percap_rate_2011 <- left_join(mort_2011_2060_L_6c_Ext %>% filter(Year==2011 & Age<101), 
                                   starting_pop_2011_L_6c %>% rename(pop_size=Value)) %>% 
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F),
         agegrp=unique(ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(agegrp,Ethnicity,ROB) %>% mutate(prop_tot_pop=pop_size/sum(pop_size)) %>%
  group_by(agegrp,Ethnicity,ROB) %>% summarise(value=sum(Value*prop_tot_pop)) %>%
  rowwise() %>% mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                                   data_col_dict$num_value==ROB])
# set mortality rates
mort_rates <- rep(unlist(
  lapply(c("UK","Non-UK","Non-UK"), function(x)
                (mort_percap_rate_2011 %>% filter(Ethnicity %in% sel_ethn_group & ROB %in% x))$value)),
  length(varnames_all))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# birth rates
uniform_birth <- F
# if uniform (births = fixed % of total population [balancing deaths])
source("fcns/births_forcing_fcn.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Contact matrix

contact_data <- contact_matrix( polymod, countries="United Kingdom",
                                age.limits = c(0,age_cutpoints), symmetric=TRUE )
# normalise by eigenval
cm_eig_norm <- (t(contact_data$matrix) / max(Re(eigen(t(contact_data$matrix))$values)))
# WHICH ETHNIC GROUP?
nat_demogr <- unlist(array((ons_2011_ethn_age_ROB %>% 
                              group_by(agegroup) %>% summarise(value=sum(value)))[,"value"]))
cm_per_contactee <- sweep(cm_eig_norm, 2, contact_data$demography$population, "/")
ethn_demogr <- unlist(array((ons_2011_ethn_age_ROB %>% filter(grepl(sel_ethn_group,Ethnicity)) %>% 
                               group_by(agegroup) %>% summarise(value=sum(value)))[,"value"]))
# contact matrix specific to ethnic group
cont_matr_eth <- sweep(cm_per_contactee, 2, ethn_demogr, "*")*(sum(contact_data$demography$population)/sum(ethn_demogr))
# make the matrix reciprocal
if ( all( round((cont_matr_eth[1:8,4]*ethn_demogr[1:8])/(cont_matr_eth[4,1:8]*ethn_demogr[4]),3) ==1) ) {
  cont_matr_eth <- fun_recipr_contmatr(C_m_full = cont_matr_eth,age_group_sizes = ethn_demogr)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# INDICES (for state variables)
state_var_inds <- lapply(1:length(varnames_all), function(x) (1:(n_subgrp*n_age))+(x-1)*(n_subgrp*n_age))
names(state_var_inds) <- paste0(varnames_all,"_index")
# indices by subgroups
list_uk_nonuk_inds <- split(1:(n_age*n_subgrp),rep(1:n_subgrp, each = n_age)); 
names(list_uk_nonuk_inds) <- c("ukb_inds","nonukb_LT_inds","nonukb_ST_inds")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# load parameters (parameter file uses some global parameters, check this)
source("ODEs/params_TB_agestruct_ROB_ODE.R")
# load ODE function
source("ODEs/TB_agestruct_ROB_ODE.R")

# testing ODE function
TB_agestruct_ROB_ODE(time=1,param_vals=params_TB_agestruct_ROB_ODE,
                     state_vars=rep(1,n_age*n_subgrp*length(varnames_all)),
                     forcing_immigr_num=fcn_interp_immigr_num_visa,
                     forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                     forcing_births=fcn_interp_births)
# tic(); x=TB_agestruct_ROB_ODE(time=0,param_vals=params_TB_agestruct_ROB_ODE,state_vars=initial_state); toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# initial conditions
init_inf <- 10
initial_state <- c( array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                        function(x) (sum(ethn_demogr)*ethn_demogr/sum(ethn_demogr)-init_inf)*x))), # susceptibles
                    rep(10,n_age*n_subgrp), # initial latents
                    rep(0,n_age*length(varnames_all)*n_subgrp-2*n_subgrp*n_age) )
# check totals by age and demogr
t(round(do.call(rbind, lapply(lapply((1:n_subgrp)-1, function(x) x*n_age+1:n_age), 
                             function(n_r) rowSums(matrix(initial_state,nrow=n_age*n_subgrp)[n_r,]) ))))
# compare with:
# ons_2011_ethn_age_ROB %>% filter(grepl("India",Ethnicity)) %>% pivot_wider(names_from = ROB)

# lapply(c("ODEs/TB_agestruct_ROB_ODE.R","ODEs/params_TB_agestruct_ROB_ODE.R"),source)
# run ODE system
tic()
sol <- ode(y=initial_state,times=seq(0,20,by=1/12), 
           func=TB_agestruct_ROB_ODE, parms=params_TB_agestruct_ROB_ODE,
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births)
toc()

# reshape to dataframe (~0.5 sec)
solution_TB_agestruct_ODE <- sol %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(comp=factor(varnames_all[floor((as.numeric(name)-1)/(n_age*n_subgrp))+1],
                     levels=varnames_all),
         agegrp=((as.numeric(name)-1) %% n_age)+1,
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[
                  floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1])
# inspect output
View(  solution_TB_agestruct_ODE %>% filter(demogr %in% "nonUK_LT") %>% 
         mutate(comp_age=paste0(comp,"_",agegrp)) %>% select(!c(comp,agegrp,name)) %>% 
         pivot_wider(names_from = comp_age))

# ratio final/initial state
sum((solution_TB_agestruct_ODE %>% filter(time == max(time)))$value)/
  sum((solution_TB_agestruct_ODE %>% filter(time == min(time)))$value)

# PLOT dynamics: comp~agegrp + demogr by color
solution_TB_agestruct_ODE %>% 
  filter(time %% 1==0) %>%
  mutate(value=ifelse(value>1e-3,value,NA),
         agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=1.1) + facet_grid(comp~agegrp,scales="free_y") + 
  labs(color="") + xlab("") + ylab("# individuals") + scale_y_log10() + 
  theme_bw() + standard_theme + theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=8))
## save
ggsave(paste0("output/ODEs/simul_test_ylog.png"), width=44,height=22,units="cm")

# plot age group sizes (not showing compartments)
solution_TB_agestruct_ODE %>% # filter(time %% 1==0) %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% # , value=ifelse(value<1e-2,NA,value)
  group_by(time,demogr,agegrp) %>% summarise(value=sum(value)) %>%
ggplot(aes(x=time,y=value/1e3,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=1.2) + facet_grid(demogr~agegrp,scales="free_y") + # scale_y_log10() + 
  labs(color="") + xlab("") + ylab("thousand individuals") + scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + standard_theme + theme(legend.position="top")
## save
ggsave(paste0("output/ODEs/simul_test_by_age_dem.png"), width=36,height=22,units="cm")

# plot compartments (not showing AGE)
solution_TB_agestruct_ODE %>% # filter(time %% 1==0) %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% #
  group_by(time,demogr,comp) %>% summarise(value=sum(value)) %>%
  mutate(value=ifelse(value<1/100,NA,value)) %>% filter(time<20 & grepl("S|L_|pre|P_u",comp)) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line(linewidth=1.2) + facet_grid(demogr~comp,scales="free_y") + scale_y_log10() + 
  labs(color="") + xlab("") + ylab("no. of individuals") + # scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + standard_theme + theme(legend.position="top")
## save
ggsave(paste0("output/ODEs/simul_test_by_comp_dem.png"), width=44,height=22,units="cm")

# inspect output
View(  solution_TB_agestruct_ODE %>% filter(demogr %in% "nonUK_LT") %>% 
         mutate(comp_age=paste0(comp,"_",agegrp),value=round(value,1)) %>% select(!c(comp,agegrp,name)) %>% 
         pivot_wider(names_from = comp_age))
View(  solution_TB_agestruct_ODE %>% filter(demogr %in% "ukborn") %>% 
         mutate(comp_age=paste0(comp,"_",agegrp),value=round(value,1)) %>% select(!c(comp,agegrp,name)) %>% 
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

# testing
lapply(c("ODEs/TB_agestruct_ROB_ODE.R","ODEs/params_TB_agestruct_ROB_ODE.R"),source)
params_TB_agestruct_ROB_ODE$beta <- unlist(lapply(c(1,8,8), function(x) rep(x,n_age)*10))
tic(); xx <- ode(y=list(initial_state,as.numeric(sol[nrow(sol),-1]))[[2]],times=seq(0,50,by=1/12), 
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
