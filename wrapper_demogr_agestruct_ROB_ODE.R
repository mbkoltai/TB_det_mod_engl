# wrapper file 
lapply(c("tidyverse","deSolve","zoo","socialmixr","httr"),library,character.only=T) # "nleqslv","matlib"
# load bespoke functions
source("fcns/main_fcns.R")

### LOAD INPUTS ----

# model specif
n_subgrp <- 3
varnames_all <- c("S","L_f","L_s",  
                  "preP","preEP",  
                  "P_u","EP_u","P_tr","EP_tr",
                  "R_t","R_l")
# (need to select one to load ONS data that uses global variables)
sel_ethn_group <- c("Pakistan","India","Sub-Saharan-Africa","Bangladesh","China")[1]

# ONS CENSUS DATA
source("fcns/load_ONS_data.R") # ons_2011_ethn_age_ROB
# IMMIGR data and functions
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
# if uniform (annual births = fixed % of total population [balancing deaths])
source("fcns/births_forcing_fcn.R")

# load ODE
source("ODEs/demogr_agestruct_ROB_ODE.R")
# scale up immigr flows?
immigr_scaleup_other_source_cntrs <- T
source("fcns/immigr_scaleup_other_cntrs.R")
# load params
source("ODEs/params_demogr_agestruct_ROB_ODE.R")
params_demogr_agestruct_ROB_ODE$init_year <- 2011

# ONS age group sizes (not showing compartments)
ons_data_2011_2021 <- bind_rows(
  ons_2011_ethn_age_ROB %>% mutate(time=0,year=2011),
  ons_2021_ethn_age_ROB %>% mutate(time=10,year=2021)) %>% 
  mutate(demogr=ifelse(grepl("foreign|Non-UK",ROB),"nonukborn","ukborn"),
         ROB_agegroup=paste0(agegroup," (",ifelse(grepl("foreign",ROB),"nonukb","ukb"),")"),
         ROB_agegroup=factor(ROB_agegroup,levels=unique(ROB_agegroup)))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# CALCULATIONS for 1 ethnic group ------

# totals per age group
agegroup_totals <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>% 
    group_by(agegroup) %>% summarise(value=sum(value)))$value

# init condition
init_pop_demogr <- array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                       function(x) agegroup_totals*x)))
### initial values for ST immigrants -----
param_init <- params_demogr_agestruct_ROB_ODE; param_init$init_year <- 1990
tic()
matr_init_sim <- ode(y=rep(0,n_age*n_subgrp),times=seq(0,2011-param_init$init_year,by=1/12), 
                     func=demogr_agestruct_ROB_ODE, parms=c(param_init,n_out=1),
                     forcing_immigr_num=fcn_interp_immigr_num_visa,
                     forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                     forcing_births=fcn_interp_births,
                     forcing_reimm=fcn_reimmigr_per_yr,
                     forcing_imm_settle=fcn_immed_settle)
toc()

# fill in last timepoint values to ST
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_ST <- array(
  matr_init_sim[nrow(matr_init_sim),1+(2*n_age+1):(3*n_age)] )/agegroup_totals
# remainder of 2011 popul is LT immigrant
prop_uk_nonukborn_LT_ST_ons2011$nonukborn_LT <- 1-(prop_uk_nonukborn_LT_ST_ons2011$ukborn+
                                                     prop_uk_nonukborn_LT_ST_ons2011$nonukborn_ST)
init_pop_demogr <- array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                       function(x) agegroup_totals*x))) 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# compare with immigr data
View(ons_data_2011_2021 %>% filter(Ethnicity %in% sel_ethn_group) %>% 
       select(!time) %>% pivot_wider(names_from = year) %>% mutate(diff=`2021`-`2011`))

xx <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group & EntryYear>=2011 & EntryYear<2021) %>% 
  arrange(Visa,agegroup,EntryYear) %>% # mutate(p_filled=if_else(is.na(p), lag(p), p)) %>%
  fill(p,.direction="down") %>%
  mutate(shortterm_imm=ifelse(is.na(shortterm_imm),(1-p)*I0*age_share,shortterm_imm),
         longterm_imm=ifelse(is.na(longterm_imm),p*I0*age_share,longterm_imm)) %>%
  group_by(Visa,agegroup) %>%
  summarise(shortterm_imm=sum(shortterm_imm),longterm_imm=sum(longterm_imm)) %>%
  pivot_longer(!c(Visa,agegroup),names_to="duration") %>%
  pivot_wider(names_from = Visa) %>% mutate(value_tot=FamilyAgg+Study+Work) %>%
  mutate_if(is.numeric, function(x) round(x, digits=0))
View(xx)
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### test ODE -----
ODE_test_flag <- F
if (ODE_test_flag) {
# derivatives
  round(t(matrix(unlist( 
    demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr, 
                         param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=1), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births,
                         forcing_reimm=fcn_reimmigr_per_yr,
                         forcing_imm_settle=fcn_immed_settle) ),nrow=n_age)))
# processes separately
round( cbind(init=init_pop_demogr,
             demogr_agestruct_ROB_ODE(time=0,
                         state_vars=init_pop_demogr,
                         param_vals=c(params_demogr_agestruct_ROB_ODE,n_out=2), 
                         forcing_immigr_num=fcn_interp_immigr_num_visa,
                         forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
                         forcing_births=fcn_interp_births,
                         forcing_reimm=fcn_reimmigr_per_yr,
                         forcing_imm_settle=fcn_immed_settle) %>% data.frame())  %>%
         mutate(change=birth+immigr+reimmigr+immed_settle+death+emigr+age_out+age_in), 1)  %>% View()
}

### RUN ODE system 
tic()
matr_sol_dem <- ode(y=init_pop_demogr,times=seq(0,20,by=1/12), 
           func=demogr_agestruct_ROB_ODE,
           parms=c(params_demogr_agestruct_ROB_ODE,n_out=1),
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births,
           forcing_reimm=fcn_reimmigr_per_yr,
           forcing_imm_settle=fcn_immed_settle)
toc()

# look at matrix
matrix_insp <- F
if (matrix_insp){
mm <- matr_sol_dem
colnames(mm)[2:ncol(mm)] <- unlist(lapply(c("ukborn","nonuk_LT","nonUK_ST"), paste0,1:8))
View(round(matr_sol_dem,1))
}

# convert to dataframe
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
  rowwise() %>%
  mutate(ons2021_value=ons_data_2011_2021$value[ons_data_2011_2021$Ethnicity %in% sel_ethn_group& 
            ons_data_2011_2021$time==10 & ons_data_2011_2021$ROB %in% ROB & 
            ons_data_2011_2021$agegroup %in% agegroup],
    value_norm=value/ons2021_value,
    # value_norm_log2=log2(value_norm), 
    abs_error=ifelse(time==10 & grepl("nonukborn|ukborn",demogr),round(value - ons2021_value),NA),
    perc_error=round(100*abs_error/ons2021_value)) %>%
  arrange(agegroup,ROB,demogr,time)

# plot
sel_var <- c("value","value_norm")[1] # ,"value_norm_log2"
ST_adjust <- F
scaling_f <- c(1,1/1e3)[1]
ylab_txt <- ifelse(grepl("norm",sel_var),"% of 2021 ONS value",
                   paste0("popul",ifelse(scaling_f<1," (thousand)","")))
sol_demogr %>% filter(time<=11) %>%
ggplot(aes(x=time,y=get(sel_var)*scaling_f,color=demogr)) + # /1e3
  facet_grid(ROB~agegroup,scales="free_y") +
  geom_line() + 
  geom_point(data=ons_data_2011_2021 %>% 
               filter(Ethnicity %in% sel_ethn_group) %>% group_by(agegroup,ROB) %>% 
               mutate(value_norm=value/value[time==10],value_norm_log2=log2(value_norm)),
               color="black",size=2,alpha=1/2) +
  xlab("") + ylab(ylab_txt) +
  ggtitle(paste0(sel_ethn_group,ifelse(ST_adjust," [ST(t=0)≈0]",""))) + labs(color="") +
  scale_y_continuous(limits=c(ifelse(scaling_f<1,0,NA),NA),expand=expansion(0.01,0),
                     trans=ifelse(scaling_f<1|grepl("norm",sel_var),"identity","log10")) + 
  scale_color_manual(values=c("darkgreen","red","black","black")) + # scale_y_log10() + # 
  theme_bw() + standard_theme + theme(legend.position="top")
# file name
demogr_filename <- paste0("output/ODEs/demogr/",sel_ethn_group,"_age_ROB",
                      ifelse(ST_adjust,"_ST_init_adj",""),ifelse(emigr_adj,"_ST_emigr_adj",""),
                      ifelse(grepl("norm",sel_var),"_norm_val",ifelse(scaling_f<1,"_lin","_log")), ".png")
# SAVE
ggsave(gsub("-","_",demogr_filename), width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### calculation for all ethnic groups -----

### IBM output -----
# read in IBM
IBM_demogXsections <- "output/demogr_migration_data_plots/IBM/IBM_demogXsections_sent20June2023.txt" %>% 
  read_tsv() %>% rowwise() %>%
  mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                     data_col_dict$num_value==ROB],
         Ethnicity=data_col_dict$meaning[data_col_dict$name %in% "Ethnicity" & 
                                           data_col_dict$num_value==Ethnicity],
         Sex=data_col_dict$meaning[data_col_dict$name %in% "Sex" & 
                                           data_col_dict$num_value==Sex]) 

# aggregate to our age groups (sum separate sexes)
IBM_demogr <- IBM_demogXsections %>% ungroup() %>% 
  mutate(agegroup = cut(Age,breaks=c(0,age_cutpoints,121),right=F)) %>%
  group_by(agegroup,ROB,Ethnicity,Year) %>%
  summarise(value=sum(Value)) %>%
  mutate(agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[as.numeric(agegroup)],
         Ethnicity=gsub("deshi","desh",Ethnicity))

# join with ONS data
demogr_ONS_IBM <- bind_rows(
  IBM_demogr %>% filter(Year %in% c(2011,2021)) %>% 
            pivot_wider(names_from=Year,names_prefix="value_") %>% 
            mutate(abs_diff_2021_2011=value_2021-value_2011,
                   pct_diff_2021_2011=100*abs_diff_2021_2011/value_2011, source="IBM"),
  bind_rows(
      ons_2011_ethn_age_ROB %>% mutate(Year=2011), 
      ons_2021_ethn_age_ROB %>% mutate(Year=2021)) %>%
    pivot_wider(names_from=Year,names_prefix="value_") %>% 
    mutate(abs_diff_2021_2011=value_2021-value_2011,
    pct_diff_2021_2011=100*abs_diff_2021_2011/value_2011,source="ONS") )

### ### ### ### ### ### ### ### ### ### ### ### 
### run demogr ODE for all ethnicities ----
# results in `ll_ODE_demogr_census` (list)
lt_emigr_rate_to_ukborn <- F
source("ODEs/run_demogr_all_ethn_groups.R")

# PLOT
log_flag <- F
sel_var <- c("abs_diff_2021_2011","pct_diff_2021_2011","value_2021")[3]
scale_by_thous <- grepl("abs_diff",sel_var)|(!log_flag&grepl("value",sel_var))
p <- demogr_ONS_IBM %>% 
  filter(!Ethnicity %in% "White" & source %in% "ONS") %>%
ggplot(aes(x=agegroup,y=get(sel_var)/ifelse(scale_by_thous,1e3,1),
           fill=source,color=source,group=source)) + # 
  facet_grid(ROB~Ethnicity,scales="free_y") + 
  xlab("") + ylab(paste0(sel_var,ifelse(scale_by_thous," (thousands)",""))) +
  theme_bw() + standard_theme + theme(legend.position = "top")
if (!grepl("value",sel_var)) {
  p <- p + geom_bar(stat="identity",position="dodge",width=2/3) # ,color="ONS",fill="ONS"
} else {
  p <- p + geom_line(show.legend=F) + geom_point(show.legend=F,shape=21) + 
    geom_text(aes(y=5+get(sel_var)/ifelse(scale_by_thous,1e3,1),
                  label=round(get(sel_var)/ifelse(scale_by_thous,1e3,1))))
  if (log_flag) {p <- p + scale_y_log10()} 
}
p <- p + geom_point(data=demogr_ONS_IBM %>% filter(!Ethnicity %in% "White" & source %in% "IBM"),
                    size=4,alpha=2/3) +
         geom_point(data=ll_ODE_demogr_census %>% bind_rows(),size=4,alpha=1/2) +
  geom_text(data=ll_ODE_demogr_census %>% bind_rows(),
            aes(y=5+get(sel_var)/ifelse(scale_by_thous,1e3,1),
                label=round(get(sel_var)/ifelse(scale_by_thous,1e3,1)))) + 
  scale_fill_manual(values=c("ONS"=ifelse(grepl("value",sel_var),"black","grey"),
                             "IBM"="red","ODE"="blue")) +
  scale_color_manual(values=c("ONS"=ifelse(grepl("value",sel_var),"black","grey"),
                              "IBM"="red","ODE"="blue"))
p
# SAVE
ggsave(paste0("output/ODEs/demogr/",ifelse(lt_emigr_rate_to_ukborn,"LT_emigr_adj/",""),
              "IBM_ODE_ONS_comp_",sel_var,
              ifelse(log_flag & grepl("value",sel_var),"_log",""),".png"),
       width=44,height=22,units="cm")

# 2021 value deviation from data
sel_var <- c("abs_diff","perc_dev","prop_data")[3]
log_flag <- F
ylab_txt <- paste0(sel_var, " (",ifelse(grepl(sel_var,"diff|dev"),"from","of"),
                   " ONS 2021 value", ifelse(grepl("abs_diff",sel_var)," (thous))",")"))
p <- bind_rows( ll_ODE_demogr_census %>% bind_rows(), demogr_ONS_IBM )  %>%
  select(Ethnicity,agegroup,ROB,value_2021,source) %>%
  group_by(Ethnicity,agegroup,ROB) %>%
  mutate(abs_diff=value_2021-value_2021[source %in% "ONS"],
         prop_data=value_2021/value_2021[source %in% "ONS"],
         perc_dev=100*(prop_data-1)) %>%
  filter(!source %in% "ONS" & !Ethnicity %in% "White") %>%
ggplot(aes(x=agegroup,y=get(sel_var)/ifelse(sel_var %in% "abs_diff",1e3,1),
           group=source,color=source)) +
  facet_grid(ROB~Ethnicity,scales="free_y") +
  geom_point(size=4,alpha=2/3) + geom_line(linewidth=1/2) +
  scale_color_manual(values=c("IBM"="red","ODE"="blue")) +
  geom_hline(yintercept=ifelse(grepl("prop",sel_var),1,0),linewidth=1/2) +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab(ylab_txt) + 
  theme_bw() + standard_theme + theme(legend.position="top")
if (grepl("prop",sel_var) & log_flag) {p <- p + scale_y_log10()}; 
p
# SAVE
ggsave(paste0("output/ODEs/demogr/",ifelse(lt_emigr_rate_to_ukborn,"LT_emigr_adj/",""),
              "IBM_ODE_",sel_var,ifelse(log_flag & grepl("prop",sel_var),"_log",""),"_ONS2021.png"),
       width=44,height=22,units="cm")


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### manual adjustments -----
# set init value of shortterm immigr box to ~0 (eg. 100)
# ST_adjust <- T
# if (ST_adjust) {
#   # set proportion of short-term migrants to 0 for init state
#   ll_prop <- prop_uk_nonukborn_LT_ST_ons2011
#   ll_prop$nonukborn_LT <- ll_prop$nonukborn_ST+ll_prop$nonukborn_LT
#   init_pop_demogr <- array(unlist(lapply(ll_prop, function(x) agegroup_totals*x)))
#   init_pop_demogr[(2*n_age+1):(3*n_age)] <- init_pop_demogr[(1*n_age+1):(2*n_age)]/100
#   init_pop_demogr[(1*n_age+1):(2*n_age)] <- init_pop_demogr[(1*n_age+1):(2*n_age)] - 
#                                                 init_pop_demogr[(2*n_age+1):(3*n_age)]
#   # compare: 
#   paste0("diff: ",paste0(
#     round(rowSums(matrix(init_pop_demogr,nrow=n_age))-agegroup_totals),collapse="," ) )
# }

### adjust emigr rate for ST -----
# emigr_adj <- F
# if (emigr_adj) {
# source("ODEs/params_demogr_agestruct_ROB_ODE.R")
# # params_demogr_agestruct_ROB_ODE$emigr_coeffs[(2*n_age+1):(3*n_age)] <- 0
# # params_demogr_agestruct_ROB_ODE$emigr_coeffs <- emig_rates_ukborn_nonukbLT_nonukb_ST
# # params_demogr_agestruct_ROB_ODE$emigr_coeffs[(1*n_age+1):(3*n_age)] <- emig_rates_ukborn_nonukbLT_nonukb_ST[1:8]
# params_demogr_agestruct_ROB_ODE$emigr_coeffs[(1*n_age+1):(2*n_age)] <- 0
# }
