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
# number of subgroups PER age group (UKborn, nonUK longterm, nonUK shortterm)
n_subgrp <- 3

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
EmmSurvModelParams_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
        url_path=url_list[grepl("EmmSurv",url_list)],
        folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
        filename="EmmSurvModelParams_3v6c_ForIBM.csv")
# proportion of long-term immigrants
df_prop_imm_LT <- EmmSurvModelParams_3v6c_ForIBM %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(EntryYear,Visa) %>% mutate(bad_fit=any(Value==(-1))) %>% filter(!bad_fit) %>%
  group_by(EntryYear,Visa) %>% 
  summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],longterm_imm=p*I0) %>%
  group_by(EntryYear) %>% summarise(prop_imm_LT=sum(longterm_imm)/sum(I0))
# list with all proportions
prop_uk_nonukborn_LT_ST <- list(ukborn=prop_ukborn, 
                   nonukborn_LT=(1-prop_ukborn)*mean(df_prop_imm_LT$prop_imm_LT[df_prop_imm_LT$EntryYear<2011]), 
                   nonukborn_ST=(1-prop_ukborn)*(1-mean(df_prop_imm_LT$prop_imm_LT[df_prop_imm_LT$EntryYear<2011])))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# immigration-emigration flows
immigr_flows_nonUKborn <- EmmSurvModelParams_3v6c_ForIBM %>% 
  filter(Country %in% sel_ethn_group) %>% 
  group_by(EntryYear) %>% summarise(value=sum(Value))

# interpolating fcns
fcn_interp_immigr_nonuk <- approxfun(data.frame(t=immigr_flows_nonUKborn$EntryYear, 
                     births=immigr_flows_nonUKborn$value ),rule=2)
fcn_interp_prop_imm_LT <- approxfun(data.frame(
                              t=df_prop_imm_LT$EntryYear[df_prop_imm_LT$EntryYear<2016], 
                              births=df_prop_imm_LT$prop_imm_LT[df_prop_imm_LT$EntryYear<2016]),rule=2)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# age distribution of short-term immigration flows
JointAgeSexDistr_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("JointAgeSexDistr_3v6c_ForIBM",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="JointAgeSexDistr_3v6c_ForIBM.csv")

# probabilities to be understood within visa categories (they sum to 1)
JointAgeSexDistr_3v6c_ForIBM %>% group_by(Country,Visa,AgeGroupIndex) %>%
  summarise(value=sum(Values)) %>% 
  mutate(agegrp=factor(paste0((0:19)*5,"-",(0:19)*5+4)[AgeGroupIndex+1],
                       levels=paste0((0:19)*5,"-",(0:19)*5+4))) %>%
ggplot(aes(x=agegrp,y=value)) + facet_grid(Visa~Country,scales="free") + 
  geom_bar(stat="identity") + xlab("") + scale_y_continuous(expand=expansion(mult=c(0,0.04))) +
  standard_theme + theme_bw() + theme(axis.text.x=element_text(angle=90))

# aggregate into our age groups
max_ageind_JointAgeSexDistr <- max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex)
JointAgeSexDistr <- JointAgeSexDistr_3v6c_ForIBM %>% group_by(Country,Visa,AgeGroupIndex) %>%
  summarise(value=sum(Values)) %>% 
  mutate(agegrp_orig=paste0((0:max_ageind_JointAgeSexDistr)*5,"-",
                                   (0:max_ageind_JointAgeSexDistr)*5+4)[AgeGroupIndex+1],
         agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[as.numeric(
           cut(AgeGroupIndex,breaks=c(0,2,seq.int(4,14,by=2),
                    max_ageind_JointAgeSexDistr),include.lowest=T))]) %>%
  group_by(Country,Visa,agegroup) %>% summarise(value=sum(value))

# add age columns
immigr_flows_agedistrib <- left_join(
      JointAgeSexDistr %>% filter(Country %in% sel_ethn_group) %>% rename(age_share=value),
      EmmSurvModelParams_3v6c_ForIBM %>% filter(Country %in% sel_ethn_group) %>%
          group_by(Country,EntryYear,Visa) %>% 
          mutate(Value=ifelse(Value==(-1),NA,Value),bad_fit=any(is.na(Value))) %>% # filter(!bad_fit) %>%
          group_by(Country,EntryYear,Visa) %>% 
          summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],
                  longterm_imm=p*I0,shortterm_imm=(1-p)*I0) %>% 
          bind_cols(setNames(rep(list(0),n_age), unique(ons_2011_ethn_age_ROB$agegroup) ) )  %>% 
          pivot_longer(c(`0-14`,`15-24`,`25-34`,`35-44`,
                       `45-54`,`55-64`,`65-74`,`75+`),names_to="agegroup") %>% 
        select(!value) ) %>%
  mutate(longterm_imm=age_share*longterm_imm,shortterm_imm=age_share*shortterm_imm)

# immigr_flows_agedistrib %>% group_by(Visa,EntryYear) %>%
#   summarise(I0=sum(I0),longterm_imm=sum(longterm_imm),shortterm_imm=sum(shortterm_imm)) %>%
#   arrange(EntryYear,Visa)

View(immigr_flows_agedistrib %>% group_by(Country,EntryYear,agegroup) %>%
       summarise(longterm_imm=sum(longterm_imm),shortterm_imm=sum(shortterm_imm)) )

immigr_flows_agedistrib %>% pivot_longer(c(longterm_imm,shortterm_imm)) %>%
  group_by(Country,EntryYear,agegroup,name) %>%
  summarise(value=sum(value)) %>% filter(!is.na(value)) %>%
ggplot(aes(x=EntryYear,y=value,fill=name)) + facet_wrap(~agegroup,scales="free_y") + 
  geom_bar(stat = "identity",position="dodge") + scale_y_continuous(limits=c(0,NA)) +
  ylab("inflow (# individuals)") + theme_bw() + standard_theme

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
         agegrp=unique(ons_2021_orig_ethn$agegroup)[as.numeric(age_grp)]) %>%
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
# births are all into the UK-born population
if (uniform_birth) {
birth_rate <- tot_pop_size*(1/120)
# array(unlist(lapply(prop_uk_nonukborn_LT_ST, function(x) sum(ethn_demogr*x))))/sum(ethn_demogr) 
  } else {
    # read in births data
    births_2011_2060 <- fcn_readin_or_downloadgithub(
      url_path=url_list[grepl("birth",url_list)],
      folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
      filename="births_2011-2060_L_6c.csv") %>% 
      group_by(Year,Ethnicity) %>% summarise(value=sum(Value))
    # interpolation fcn for seas forcing & extern introds
      fcn_interp_births <- approxfun(data.frame(
        t=(births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$Year,
        births=(births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$value ),rule=2)
      # list_birth_fcns <- list() # for (k_eth in 1:length(unique(births_2011_2060$Ethnicity))) { }
    # check: plot(2011:2060,births_fcn(v=2011:2060))
    #       points(2011:2060,(births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$value,col="red",cex=0.4)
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
TB_agestruct_ROB_ODE(time=1,param_vals=params_TB_agestruct_ROB_ODE,state_vars=initial_state)
# tic(); x=TB_agestruct_ROB_ODE(time=0,param_vals=params_TB_agestruct_ROB_ODE,state_vars=initial_state); toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# initial conditions
init_inf <- 10
initial_state <- c( array(unlist(lapply(prop_uk_nonukborn_LT_ST, 
                        function(x) (tot_pop_size*ethn_demogr/sum(ethn_demogr)-init_inf)*x))), # susceptibles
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
sol <- ode(y=initial_state,times=seq(0,2e2,by=1/12), func=TB_agestruct_ROB_ODE, 
                           parms=params_TB_agestruct_ROB_ODE)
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
  mutate(value=ifelse(value<1/100,NA,value)) %>% filter(time<20 & grepl("L_|pre|P_u",comp)) %>%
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
  filter(time<24 & value > 1e-1 & grepl("L_|preP|preEP",comp)) %>% #  & (time %% 1 ==0) & !comp %in% "S"
ggplot(aes(x=time,y=value,group=interaction(agegrp,demogr),color=factor(demogr))) + 
  geom_line() + geom_point(size=1/3) + 
  facet_wrap(~comp,scales="free_y") + scale_y_log10() + 
  labs(color="") + xlab("") + ylab("no. of individuals") + # scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + standard_theme + theme(legend.position="top")

# testing
lapply(c("ODEs/TB_agestruct_ROB_ODE.R","ODEs/params_TB_agestruct_ROB_ODE.R"),source)
params_TB_agestruct_ROB_ODE$beta <- unlist(lapply(c(1,8,8), function(x) rep(x,n_age)*10))
tic(); xx <- ode(y=list(initial_state,as.numeric(xx[nrow(xx),-1]))[[2]],times=seq(0,50,by=1/12), 
          func=TB_agestruct_ROB_ODE, parms=params_TB_agestruct_ROB_ODE); toc()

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
