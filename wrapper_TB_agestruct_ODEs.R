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

# demographic data

# ONS 2021 data
ons_custom_filtered_2021 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-11-01T12 27 58Z.csv") 
# process to have same ethn grp names etc as IBM
# sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White")
ons_2021_orig_ethn <- fcn_ons_census_agegr_ethn(
    ons_custom_filtered_2021,
    sel_ethn_grps_ins_code=c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White: ")) 
# all white groups
ons_custom_filtered_2021 %>% filter(grepl("White",`Ethnic group (20 categories)`)) %>% 
  group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))
# Africans
ons_custom_filtered_2021 %>% filter(grepl("African",`Ethnic group (20 categories)`)) %>% 
  group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))
# aggregate all white groups into one
ons_2021_ethn_age_ROB <- ons_2021_orig_ethn %>%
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
ons_2011_total_pops <- ons_2011_ethn_age_ROB %>% group_by(Ethnicity,ROB) %>%
    summarise(value=sum(value))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Contact matrix
contact_data <- contact_matrix( polymod, countries = "United Kingdom",
  age.limits = c(0,age_cutpoints), symmetric = TRUE )
# normalise by eigenval
cm <- (t(contact_data$matrix) / max(Re(eigen(t(contact_data$matrix))$values))) # 
# WHICH ETHNIC GROUP?
nat_demogr <- unlist(array((ons_2011_ethn_age_ROB %>% 
  group_by(agegroup) %>% summarise(value=sum(value)))[,"value"]))
cm_per_contactee <- sweep(cm, 2, nat_demogr, "/")
# select ethnicity
sel_ethn_group <- "India"
ethn_demogr <- unlist(array((ons_2011_ethn_age_ROB %>% filter(grepl(sel_ethn_group,Ethnicity)) %>% 
                 group_by(agegroup) %>% summarise(value=sum(value)))[,"value"]))
# contact matrix specific to ethnic group
cont_matr_eth <- sweep(cm_per_contactee, 2, ethn_demogr, "*") * (sum(nat_demogr)/sum(ethn_demogr))
tot_pop_size <- sum(ethn_demogr)

# proportion UK-born
prop_ukborn <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>%
  group_by(agegroup) %>% summarise(prop_uk=value[ROB %in% "UK"]/sum(value)))$prop_uk
names(prop_ukborn) <- unique(ons_2011_ethn_age_ROB$agegroup)
# proportion of short vs long term migrants
df_prop_imm_LT <- EmmSurvModelParams_3v6c_ForIBM %>% filter(Country %in% sel_ethn_group) %>%
  group_by(EntryYear,Visa) %>% mutate(bad_fit=any(Value==(-1))) %>% filter(!bad_fit) %>%
  group_by(EntryYear,Visa) %>% 
  summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],longterm_imm=p*I0) %>%
  group_by(EntryYear) %>% summarise(prop_imm_LT=sum(longterm_imm)/sum(I0))
# list with all proportions
prop_uk_nonukborn_LT_ST <- list(ukborn=prop_ukborn, 
                   nonukborn_LT=(1-prop_ukborn)*mean(df_prop_imm_LT$prop_imm_LT[df_prop_imm_LT$EntryYear<2011]), 
                   nonukborn_ST=(1-prop_ukborn)*(1-mean(df_prop_imm_LT$prop_imm_LT[df_prop_imm_LT$EntryYear<2011])))

# number of subgroups PER age group
n_subgrp <- 3

# birth rates
birth_rates <- t(t(rep(0,n_subgrp*n_age))); birth_rates[1] = 1e3

# variable numerical indices
state_var_inds <- lapply(1:length(varnames_all), function(x) (1:(n_subgrp*n_age))+(x-1)*(n_subgrp*n_age))
names(state_var_inds) <- paste0(varnames_all,"_index")
# indices by subgroups
list_uk_nonuk_inds <- split(1:(n_age*n_subgrp),rep(1:n_subgrp, each = n_age)); 
names(list_uk_nonuk_inds) <- c("ukb_inds","nonukb_LT_inds","nonukb_ST_inds")

# load parameters (parameter file uses some global parameters, check this)
source("ODEs/params_TB_agestruct_ROB_ODE.R")
# load ODE function
source("ODEs/TB_agestruct_ROB_ODE.R")

# testing ODE function
TB_agestruct_ROB_ODE(time=0,param_vals=params_TB_agestruct_ROB_ODE,state_vars=initial_state)

# initial conditions
init_inf <- 10
initial_state <- c( array(unlist(lapply(prop_uk_nonukborn_LT_ST, 
                        function(x) (tot_pop_size*ethn_demogr/sum(ethn_demogr)-init_inf)*x))), # susceptibles
                    rep(10,n_age*n_subgrp), # initial latents
                    rep(0,n_age*length(varnames_all)*n_subgrp-2*n_subgrp*n_age) )
# check totals by age and demogr
lapply(lapply((1:3)-1,function(x) x*8+1:8), function(n_r) rowSums(matrix(initial_state,nrow=24)[n_r,]) )
# ons_2011_ethn_age_ROB %>% filter(grepl("India",Ethnicity))

# run
start <- Sys.time(); 
sol <- ode(y=initial_state,times=seq(0,2e2,by=1/12), func=TB_agestruct_ROB_ODE, 
                           parms=params_TB_agestruct_ROB_ODE)
time_sim <- Sys.time()-start; print(time_sim)
# as dataframe
solution_TB_agestruct_ODE <- sol %>% as.data.frame() %>% pivot_longer(!time) %>% 
  mutate(comp=factor(varnames_all[floor((as.numeric(name)-1)/(n_age*n_subgrp))+1],
                     levels=varnames_all),
         agegrp=((as.numeric(name)-1) %% n_age)+1,
         demogr=c("ukborn","nonUK_LT","nonUK_ST")[floor( ( ((as.numeric(name))-1) %% (n_age*n_subgrp))/n_age)+1])

# PLOT compartm dynamics
solution_TB_agestruct_ODE %>% filter(time %% 1==0) %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line() + facet_grid(comp~agegrp,scales="free_y") + 
  labs(color="") + xlab("") + ylab("# individuals") + theme_bw() + standard_theme
# + scale_y_log10()
## save
ggsave(paste0("output/ODEs/simul_test.png"), width=33,height=22,units="cm")

# final state
sum((solution_TB_agestruct_ODE %>% filter(time %in% max(time)))$value)

# plot agegroup sizes (not showing compartments)
solution_TB_agestruct_ODE %>% filter(time %% 1==0) %>%
  mutate(agegrp=unique(ons_2011_ethn_age_ROB$agegroup)[agegrp]) %>% # , value=ifelse(value<1e-2,NA,value)
  group_by(time,demogr,agegrp) %>% summarise(value=sum(value)) %>%
ggplot(aes(x=time,y=value,group=demogr,color=factor(demogr))) + 
  geom_line() + facet_grid(demogr~agegrp,scales="free_y") + scale_y_log10() + 
  labs(color="") + xlab("") + ylab("# individuals") + 
  theme_bw() + standard_theme 
## save
ggsave(paste0("output/ODEs/simul_test_by_age_dem.png"), width=33,height=22,units="cm")
