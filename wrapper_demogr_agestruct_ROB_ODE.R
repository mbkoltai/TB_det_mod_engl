# wrapper file 
lapply(c("tidyverse","deSolve","zoo","nleqslv","matlib","lhs","socialmixr","httr"), library, character.only=T)
# load bespoke functions
source("fcns/main_fcns.R")

# model specif
n_subgrp <- 3
varnames_all <- c("S","L_f","L_s",  "preP","preEP",  "P_u","EP_u","P_tr","EP_tr",   "R_t","R_l")
sel_ethn_group <- c("Pakistan","India","Sub-Saharan-Africa","Bangladesh","China")[5]

# LOAD INPUTs
# ONS DATA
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
# load params
source("ODEs/params_demogr_agestruct_ROB_ODE.R")

# ONS age group sizes (not showing compartments)
ons_data_2011_2021 <- bind_rows(
  ons_2011_ethn_age_ROB %>% mutate(time=0,year=2011),
  ons_2021_ethn_age_ROB %>% mutate(time=10,year=2021)) %>% 
  filter(Ethnicity %in% sel_ethn_group) %>% 
  mutate(demogr=ifelse(grepl("foreign|Non-UK",ROB),"nonukborn","ukborn"),
         ROB_agegroup=paste0(agegroup," (",ifelse(grepl("foreign",ROB),"nonukb","ukb"),")"),
         ROB_agegroup=factor(ROB_agegroup,levels=unique(ROB_agegroup)))
# totals per age group
agegroup_totals <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>% 
    group_by(agegroup) %>% summarise(value=sum(value)))$value

# init condition
init_pop_demogr <- array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                       function(x) agegroup_totals*x)))

# compare with immigr data
View(ons_data_2011_2021 %>% select(!time) %>% pivot_wider(names_from = year) %>% 
       mutate(diff=`2021`-`2011`))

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

### manual adjustments -----
# set init value of shortterm immigr box to ~0 (eg. 100)
ST_adjust <- F
if (ST_adjust) {
  # set proportion of short-term migrants to 0 for init state
  ll_prop <- prop_uk_nonukborn_LT_ST_ons2011
  ll_prop$nonukborn_LT <- ll_prop$nonukborn_ST+ll_prop$nonukborn_LT
  init_pop_demogr <- array(unlist(lapply(ll_prop, function(x) agegroup_totals*x)))
  init_pop_demogr[(2*n_age+1):(3*n_age)] <- init_pop_demogr[(1*n_age+1):(2*n_age)]/100
  init_pop_demogr[(1*n_age+1):(2*n_age)] <- init_pop_demogr[(1*n_age+1):(2*n_age)] - 
                                                init_pop_demogr[(2*n_age+1):(3*n_age)]
  # compare: 
  paste0("diff: ",
         paste0(round(rowSums(matrix(init_pop_demogr,nrow=n_age))-agegroup_totals),collapse=","))
}

### adjust emigr rate for ST -----
emigr_adj <- F
if (emigr_adj) {
source("ODEs/params_demogr_agestruct_ROB_ODE.R")
# params_demogr_agestruct_ROB_ODE$emigr_coeffs[(2*n_age+1):(3*n_age)] <- 0
# params_demogr_agestruct_ROB_ODE$emigr_coeffs <- emig_rates_ukborn_nonukbLT_nonukb_ST
# params_demogr_agestruct_ROB_ODE$emigr_coeffs[(1*n_age+1):(3*n_age)] <- emig_rates_ukborn_nonukbLT_nonukb_ST[1:8]
params_demogr_agestruct_ROB_ODE$emigr_coeffs[(1*n_age+1):(2*n_age)] <- 0
}

### test ODE -----
ODE_test_flag <- F
if (ODE_test_flag) {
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
}

### RUN ODE system -----
tic()
matr_sol_dem <- ode(y=init_pop_demogr,times=seq(0,20,by=1/12), 
           func=demogr_agestruct_ROB_ODE,
           parms=c(params_demogr_agestruct_ROB_ODE,n_out=1),
           forcing_immigr_num=fcn_interp_immigr_num_visa,
           forcing_immigr_prob_LT=fcn_interp_immigr_p_LT_visa,
           forcing_births=fcn_interp_births)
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
  mutate(ons2021_value=ons_data_2011_2021$value[
            ons_data_2011_2021$time==10 & ons_data_2011_2021$ROB %in% ROB & 
            ons_data_2011_2021$agegroup %in% agegroup],
    value_norm=value/ons2021_value,
    # value_norm_log2=log2(value_norm), 
    abs_error=ifelse(time==10 & grepl("nonukborn|ukborn",demogr),round(value - ons2021_value),NA),
    perc_error=round(100*abs_error/ons2021_value)) %>%
  arrange(agegroup,ROB,demogr,time)

# plot
sel_var <- c("value","value_norm")[2] # ,"value_norm_log2"
scaling_f <- c(1,1/1e3)[1]
ylab_txt <- ifelse(grepl("norm",sel_var),"% of 2021 ONS value",
                   paste0("popul",ifelse(scaling_f<1," (thousand)","")))
sol_demogr %>% filter(time<=11) %>%
ggplot(aes(x=time,y=get(sel_var)*scaling_f,color=demogr)) + # /1e3
  facet_grid(ROB~agegroup,scales="free_y") +
  geom_line() + 
  geom_point(data=ons_data_2011_2021 %>% group_by(agegroup,ROB) %>% 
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
