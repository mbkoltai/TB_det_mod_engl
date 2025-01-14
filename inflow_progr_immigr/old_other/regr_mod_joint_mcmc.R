### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# below is mcmc param inference for a simpler model,
# where the country of origin is not modelled mechanistically,
# instead the age distribution of prevalence is a fitting parameter (vector of params)

source("inflow_progr_immigr/functions/create_multicntr_param_list.R")

# add longterm emigr to ETS dataframe
ETS_time_since_entry_imm <- ETS_time_since_entry_imm %>%
  # mutate(suff_data_prev=n_datapts_prev>1) %>%
  # weighted average of long-term emigr rate
  rowwise() %>%
  mutate(LT_rate_int=mean(
    l_cntr_spec_params[[eth]]$LT_em_rate[(age_entry+1):(age+1)],na.rm=T)) %>%
  ungroup()

# PLOT ETS data by age
ETS_time_since_entry_imm %>%
  filter((year %% 2 == 0|year>2010) & !is.na(timesinceent)) %>%
  group_by(eth,year,age) %>%
  summarise(n=sum(n)) %>%
  group_by(eth,year) %>%
  mutate(roll_aver=rollmean(n,3,fill=NA)) %>%
  ggplot(aes(x=age,group=1)) + # year,color=year
  facet_grid(eth~year,scales="free_y") +
  geom_point(aes(y=n),alpha=1/5,color="blue") + geom_line(aes(y=roll_aver)) +  #  
  scale_x_continuous(limits = c(0,92)) + scale_y_continuous(limits = c(0,NA)) + 
  ggtitle("# cases 2006-2018 (raw+n_age=3 rolling aver), by age") + ylab("n") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
  paste0("output/ETS_plots/ETS_time_since_entry/ethns_by_age_year.png") %>%
    ggsave(width=32,height=24,units="cm")
}

# by t-since-entry
ETS_time_since_entry_imm %>%
  filter((year %% 2 == 0|year>2010) & !is.na(timesinceent)) %>%
  group_by(eth,year,timesinceent) %>%
  summarise(n=sum(n)) %>%
  group_by(eth,year) %>%
  mutate(roll_aver=rollmean(n,3,fill=NA)) %>%
  ggplot(aes(x=timesinceent,group=1)) + # year,color=factor(year)
  facet_grid(eth~year,scales="free_y") +
  geom_point(aes(y=n),alpha=1/5,color="blue") + geom_line(aes(y=roll_aver)) + 
  scale_x_continuous(limits=c(0,NA)) + scale_y_continuous(limits=c(0,NA)) +
  # scale_color_manual(values=gradient_n_pal(c("#132B43", "#56B1F7"))(
  #     seq(0,1,length.out=length(seq.default(2006,2018,2))))) +
  ggtitle("# cases 2006-2018 (raw+n_age=3 rolling aver), by time-since-entry") + #
  xlab("yrs since entry") + ylab("n") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
  paste0("output/ETS_plots/ETS_time_since_entry/ethns_by_t_since_entry_year.png") %>%
    ggsave(width=32,height=24,units="cm")
}

# PLOT number of cases by yr-of-immigr
ETS_time_since_entry_imm %>%
  group_by(age_entry,year_entry,eth) %>%
  summarise(n=sum(n)) %>%
  ungroup() %>%
  complete(year_entry=full_seq(year_entry,1),
           age_entry=full_seq(age_entry,1)) %>%
  filter(!is.na(eth)) %>% #  %in% "India"
  mutate(decade=paste0(floor(year_entry/10)*10,"s"),
         year_ind=year_entry %% 10) %>%
ggplot(aes(x=age_entry,y=n,group=year_ind,color=(year_ind))) + 
  facet_grid(eth~decade,scales="free_y") + # ,ncol=7
  geom_point(alpha=1/4) + geom_line() +
  theme_bw() # limits=c(0,NA) # scale_y_log10() + 
if (F){
  with(l_regr_mod_fitpars, paste0("output/ETS_plots/",
                         "foreign_born_case_numbers_age_year_entry.png") ) %>%
    ggsave(width=32,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# test: if we assume x% prevalence and a progression rate, 
#  what would be the cases next year
ETS_time_since_entry_imm %>% 
  filter(timesinceent==20) %>%
  mutate(pred_prev=0.1,sigmaS_coeff=0.1,sigma_S_base=1/1e3) %>% 
  select(!c(n_datapts_prev,suff_data_prev,LT_rate_int) ) %>%
  mutate(simple_pred=sigma_S_base*exp(sigmaS_coeff*age)*pred_prev*imm_vol*exp(
    sigma_S_base*exp(sigmaS_coeff*(age+age_entry)/2)*(-timesinceent)) ) %>%
ggplot(aes(x=age,y=simple_pred,group=year)) + 
  facet_grid(eth~year,scales="free") +
  geom_line() + 
  geom_point(aes(y=n),alpha=1/3) +
  scale_y_continuous(limits = c(0,NA)) +
  theme_bw()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# total immigr level
par(mfrow = c(2, 2))  # 2 rows, 2 columns of plots

# Loop through each country and plot
lapply( names(l_cntr_spec_params), function(k_cntr)
  # Plot the data for the country
  plot(1975:2019, rowSums(l_cntr_spec_params[[k_cntr]]$m_inflow_total_volumes)[1:45]/1e3,
       ylim=c(0,1.02*max(rowSums(l_cntr_spec_params[[k_cntr]]$m_inflow_total_volumes))/1e3), 
       type="b", main=k_cntr, xlab="", ylab="immigration (thousands)") )
# abline(h=c(0, 5), col="red") # Add horizontal lines # 
# Reset the plotting layout back to 1x1
par(mfrow = c(1, 1))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT p_LT proportion by age (MigrantJ data)
lapply(names(l_cntr_spec_params), function(x) 
  l_cntr_spec_params[[x]]$df_fit_par) %>% 
  bind_rows() %>% select(eth,age_entry,p_LT) %>% unique() %>%
  ggplot(aes(x=age_entry,y=p_LT)) + facet_wrap(~eth) +
  geom_line() + scale_y_continuous(limits=c(0,1)) + 
  theme_bw()
if (F) {
  with(l_regr_mod_fitpars, "output/demogr_migration_data_plots/pLT_prop_by_age.png" ) %>%
    ggsave(width=32,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot fits for mortality rates (mort_rate ~ baseline*exp(k*age))
if (F) {
  plot( (0:35)*2.5+1.25,
        abs(diag(l_cntr_spec_params[[names(l_cntr_spec_params)[4]]]$K_death)[1:36]),
        ylim=c(0,0.2),main=names(l_cntr_spec_params)[4],xlab="age",ylab="mort rate/yr")
  lines(x=(0:35)*2.5+1.25, 
        y=with(as.list(l_cntr_spec_params[[names(l_cntr_spec_params)[4]]]$uk_death_expfit), 
               delta0*exp(gamma_death*((0:35)*2.5+1.25)) ),ylab="mort rate/yr",col="darkgreen")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# fitting prevalences as regression problem
# unknowns are: 
# - Ls and Lf prevalence for each unique [age_entry - year_entry] combination per ethnic room
# fitting parameters: sigma_F, slowprogr_baseval, slow_progr_expdep
# 
# solution for SLOW LATENT Ls(t), longterm immigrants:
# p_LT*(imm_vol*prev_Ls_entry)*exp( - ( (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent)) + 
#       (slowprogr_baseval/slow_progr_expdep)*exp(slow_progr_expdep*(age_entry+timesinceent)) +
#         LT_em_rate*timesinceent ) )
# for short-term immigrants need to define annual rate of short-term emigration
# if 50% leaves in 2 yrs -> ST_em_rate=(-1/2)*log(0.5)=0.347 (if 90% in 5yrs -> (-1/5)*log(0.1)=0.46)
# solution for Ls(t), short-term immigrs:
# (1-p_LT)*(imm_vol*prev_Ls_entry)*exp( - ( (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent)) + 
#       (slowprogr_baseval/slow_progr_expdep)*exp(slow_progr_expdep*(age_entry+timesinceent)) +
#         ST_em_rate*timesinceent ) )
#
# solution for FAST LATENT Lf(t), longterm immigrants:
# p_LT*(imm_vol*prev_Lf_entry)*exp(- ((LT_em_rate+sigma_F)*timesinceent + 
# (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent))) )
# solution for FAST LATENT Lf(t), short-term immigrants:
# (1-p_LT)*(imm_vol*prev_Lf_entry)*exp(- ((ST_em_rate+sigma_F)*timesinceent + 
# (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent))) )


# fitting params
l_regr_mod_fitpars <- list(
  fitting_array=list("sigma_F"=1/2,
                     "slowprogr_baseval"=1/1e3,
                     "slow_progr_expdep"=0.05,
                     "p_LT"=0.6),
  Ls_Lf_max=c("Ls"=0.5,"Lf"=0.25),
  min_datapts=4, # at least this many outcomes (data points) per unknown
  min_n_case=3, # at least this number of cases for each outcome of an unknown
  lower_bounds=c("sigma_F"=1/5,
                 "slowprogr_baseval"=0,
                 "slow_progr_expdep"=0,
                 "p_LT"=0.6),
  upper_bounds=rep(1, 4) )

# pluck(l_cntr_spec_params,"India","df_fit_par")

# READ in MCMC...
l_regr_mod_simple_mcmc <- list()
l_regr_mod_simple_mcmc$df <- read_csv(paste0("output/inflow_progr_immigr/mcmc/regr_model/",
            "sigmaF0.25_slowprogrbaseval0.0031_slowprogrexpdep0.049_pLT1_Lsmax0.5_Lfmax0.1.csv"))

# OR RUN MCMC
l_regr_mod_simple_mcmc$df <- fcn_regr_mod_simple_mcmc(
  list_all_inputs=list(
    "fitting_array"=l_regr_mod_fitpars$fitting_array,
    "switch_year"=2004,
    "Ls_Lf_max"=l_regr_mod_fitpars$Ls_Lf_max,
    "ets_data"=ETS_time_since_entry_imm %>% mutate(LT_rate_int=0) %>% 
      filter(n_datapts_prev>=l_regr_mod_fitpars$min_datapts | 
               all(n>=l_regr_mod_fitpars$min_n_case) ),
    "df_cntr_spec_params"=lapply(names(l_cntr_spec_params), function(x) 
      l_cntr_spec_params[[x]]$df_fit_par) %>% bind_rows(),
    "l_adapt"=list("adapt_T_F"=T,"epsilon"=1/1e4,
                   "exp_acc_rate"=1/4,"start"=10,"max_scaling"=3) ),
  l_cov=list(cov_weight=0.95,cov_matr_start=5,cov_shift=10),
  lower_bounds=l_regr_mod_fitpars$lower_bounds,
  upper_bounds=l_regr_mod_fitpars$upper_bounds,
  n_length=500,
  step_size_vect=as.numeric(l_regr_mod_fitpars$fitting_array)/10,
  print_every_nth=list(all_T_F=T,all=10,
                       accept_T_F=T,accept_n=1,acc_val=F))

# plot mcmc evol
# cutoff for burn-in
l_regr_mod_simple_mcmc$cutoff <- c(NA,5000)[2]
# plot
l_regr_mod_simple_mcmc$p_mcmc_evol <- l_regr_mod_simple_mcmc$df %>% 
  pivot_longer(!n_it) %>%
  filter(n_it>ifelse(is.na(l_regr_mod_simple_mcmc$cutoff),0,
                     l_regr_mod_simple_mcmc$cutoff)) %>%
  ggplot(aes(x=n_it,y=value)) + 
  facet_wrap(~name,scales="free_y") +
  geom_line() + 
  geom_point(data=data.frame(n_it=ifelse(is.na(l_regr_mod_simple_mcmc$cutoff),1,
                                         l_regr_mod_simple_mcmc$cutoff),
                             name="accept_rate",value=c(0,1/4)),color=NA) +
  theme_bw(); l_regr_mod_simple_mcmc$p_mcmc_evol

# remove burn-in, keep iters n>cutoff
l_regr_mod_simple_mcmc$ret_vals_mean <- colMeans(
  l_regr_mod_simple_mcmc$df %>% 
    filter(n_it>l_regr_mod_simple_mcmc$cutoff) %>%
    select(-LLH,-accept_rate,-n_it) )
l_regr_mod_simple_mcmc$foldername <- paste0("output/inflow_progr_immigr/mcmc/regr_model/",
                  with(l_regr_mod_fitpars,paste0(names(Ls_Lf_max),Ls_Lf_max,collapse="_")),"/",
                  with(l_regr_mod_simple_mcmc,paste0( gsub("_","",colnames(df %>% 
                            select(-LLH,-accept_rate,-n_it))),
                        signif(unlist(array(ret_vals_mean)),3), 
                        collapse="_")),"/" )
if (F){
  paste0(l_regr_mod_simple_mcmc$foldername,"mcmc_chain.png") %>%
    ggsave(plot=l_regr_mod_simple_mcmc$p_mcmc_evol,
           width=32,height=20,units="cm")
}

# library(GGally)
l_regr_mod_simple_mcmc$df %>% 
  filter(n_it>l_regr_mod_simple_mcmc$cutoff) %>%
  select(-LLH,-accept_rate,-n_it) %>%
ggpairs(lower=list(continuous = wrap("points",alpha=1/3))) +
  theme_bw()
if (F){
  paste0(l_regr_mod_simple_mcmc$foldername,"corner_plots.png") %>%
    ggsave(width=32,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# for individual param values

# guess or best val from mcmc
l_regr_mod_fitpars$fitting_array <- as.list(l_regr_mod_simple_mcmc$ret_vals_mean)
# foldername
l_regr_mod_fitpars$foldername <- with(l_regr_mod_fitpars,
                    paste0("output/inflow_progr_immigr/mcmc/regr_model/",
                      paste0(names(Ls_Lf_max),Ls_Lf_max,collapse="_"),"/", 
                      paste0( gsub("_","",names(fitting_array)), 
                        signif(unlist(fitting_array),3),collapse="_"),"/"))

# concatenate with fitting params
l_regr_out <- list()
l_regr_out$ets_with_param_est <- fcn_join_ets_paramlists(
  df_ets=ETS_time_since_entry_imm %>% 
    group_by(preval_id) %>%
    filter(n_datapts_prev>=l_regr_mod_fitpars$min_datapts | all(n>=l_regr_mod_fitpars$min_n_case) ) %>%
    mutate(LT_rate_int=0),
  df_cntr_spec_pars=lapply(names(l_cntr_spec_params), 
                           function(x) l_cntr_spec_params[[x]]$df_fit_par) %>% 
    bind_rows(), #  %>% mutate(p_LT=ifelse(1,,)) 
  col_names=c("eth","year_entry","age_entry","timesinceent",
              "preval_id", "incid_const_Lf","incid_const_Ls","n"),
  fitting_array=l_regr_mod_fitpars$fitting_array,
  switch_year=2004)
#
# col_names=c("eth","year_entry","age_entry","timesinceent","imm_vol",
#            "ST_em_rate","LT_rate_int","p_LT","sigma_S",
#            "preval_id","incid_const_Lf","incid_const_Ls","n")
#
# DEFAULT: col_names=c("preval_id", "incid_const_Lf","incid_const_Ls","n"),


# !! taking matrix inverse leads to negative values, we need [0,1] -> need constraints
# library(limSolve) -> lsei()
l_regr_out$fit_out <- vector("list", length(unique(l_regr_out$ets_with_param_est$preval_id)))
l_regr_out$ets_split <- split(l_regr_out$ets_with_param_est, 
                              l_regr_out$ets_with_param_est$preval_id)


tic()
l_regr_out$fit_out <- lapply(seq_along(l_regr_out$ets_split), function(k_ct) {
  solve_lsei(x_sel = l_regr_out$ets_split[[k_ct]], 
             k_prev_id = names(l_regr_out$ets_split)[k_ct],
             # col_names=c("incid_const_Lf","incid_const_Ls"),
             up_lims=l_regr_mod_fitpars$Ls_Lf_max ) })
toc()
# string for plot titles
l_regr_out$title_str <- with(l_regr_mod_fitpars,paste0( paste0(paste0(names(fitting_array),"=",
                        signif(unlist(fitting_array),2)),collapse=","),
                        "| Ls_Lf_max=[",paste0(Ls_Lf_max,collapse=","),
                        "] | LLH=",round(sum((l_regr_out$fit_out %>% bind_rows())$LLH)) ))

# LLH
sum(unlist(lapply(l_regr_out$fit_out, function(x) x$LLH)))

# join fit and data
l_regr_out$fit_data_joined <- bind_cols(
      l_regr_out$ets_split %>% bind_rows(), # %>% ungroup()
      l_regr_out$fit_out %>% bind_rows() %>% # ungroup() %>% 
      select(!preval_id) ) %>% #  left_join()
  # ETS_time_since_entry_imm %>% ungroup() %>%
  # select(preval_id,eth,age_entry,year_entry,timesinceent) %>% unique()
  # arrange(eth,year,age_entry,year_entry) %>%
  mutate(year=year_entry+timesinceent,
         age=age_entry+timesinceent)

# PLOT by t-since-entry
l_regr_out$fit_data_joined %>%
  group_by(eth,year,timesinceent) %>%
  summarise(n_case=sum(n),n_pred=sum(n_pred)) %>%
  group_by(eth,year) %>%
  complete(timesinceent=full_seq(timesinceent,1)) %>%
#  filter(timesinceent>=20) %>%
ggplot(aes(x=timesinceent)) +
  facet_grid(eth~year,scales="free") +
  geom_point(aes(y=n_case),alpha=1/4,col="blue") +
  geom_line(aes(y=n_pred)) + # alpha=1/2
  ggtitle(label=l_regr_out$title_str ) +
  theme_bw() # scale_y_log10() + 
# save
if (F) {
  paste0(l_regr_mod_fitpars$foldername,"cases_by_tsinceent.png") %>%
    ggsave(width=33,height=16,units="cm")
}

# plot by age
l_regr_out$fit_data_joined %>%
  group_by(eth,year,age) %>%
  summarise(n_case=sum(n),n_pred=sum(n_pred)) %>%
  filter(year %in% c(seq.default(2006,2014,2),2015:2018)) %>%
  group_by(eth,year) %>%
  complete(age=full_seq(age,1)) %>%
ggplot(aes(x=age)) + 
  facet_grid(eth~year,scales="free") +
  geom_point(aes(y=n_case),alpha=1/4,col="blue") + 
  geom_line(aes(y=n_pred)) + # ,alpha=1/2
  ggtitle(label=l_regr_out$title_str) +
  theme_bw() # scale_y_log10() +
# save
if (F) {
  paste0(l_regr_mod_fitpars$foldername,"cases_by_age.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

# predicted prevalences for yr of entry
l_regr_out$pred_vals_completed <- list()
l_regr_out$pred_vals_completed$l_prev_var_eth <- list()
l_regr_out$pred_vals_completed$l_prev_var_eth$names <- lapply(1:8, 
      function(x) unlist(c(expand.grid(c("Lf", "Ls"), 
      names(l_cntr_spec_params),stringsAsFactors=F)[x,])))
# dataframe
l_regr_out$pred_vals_completed$df <- l_regr_out$fit_data_joined %>%
  select(eth,year_entry,age_entry,prev_Lf_entry,prev_Ls_entry) %>%
  unique() %>% # arrange(eth,year_entry,age_entry) %>%
  complete(year_entry = full_seq(year_entry, 1),
           age_entry = full_seq(age_entry, 1)) %>%
  group_by(eth,year_entry) %>%
  filter(!all(is.na(prev_Lf_entry)))

# dataframe for inferred prevalences plot 
l_regr_out$pred_vals_completed$l_prev_var_eth$df_plots <- lapply(
  l_regr_out$pred_vals_completed$l_prev_var_eth$names, function(x_var_eth)
left_join(l_regr_out$pred_vals_completed$df,
          ETS_time_since_entry_imm %>% 
            select(eth,year_entry,age_entry,n_datapts_prev) %>% 
            unique() ) %>%
  filter(grepl(x_var_eth["Var2"],eth)  ) %>% # & n_datapts_prev>=k_cutoff
  pivot_longer(c(prev_Lf_entry,prev_Ls_entry)) %>% # rowwise() %>%
  filter(!is.na(value) & grepl(x_var_eth["Var1"],name)  ) %>% 
  group_by(year_entry) %>%
  complete(age_entry=full_seq(age_entry,1),name=unique(name)) %>%
    filter(!is.na(year_entry)) )

# Ls/Lf timetrend
l_regr_out$pred_vals_completed$df %>% 
  group_by(eth) %>%
  complete(# age_entry=full_seq(age_entry,1),
    year_entry=full_seq(year_entry,1)) %>%
  pivot_longer(c(prev_Lf_entry,prev_Ls_entry)) %>%
# filter(year_entry>=1980) %>%
  group_by(eth,year_entry,name) %>%
  summarise(mean_val=mean(value),
          ci95_low=quantile(value,probs=0.025,na.rm=T),
          ci95_up=quantile(value,probs=0.975,na.rm=T)) %>%
ggplot(aes(x=year_entry,y=mean_val,group=name,color=name)) + # ,group=age_entry,color=age_entry
  facet_wrap(~eth,scales="free_y") +
  geom_line() + geom_point(alpha=1/10) + # aes(size=n_datapts_prev), 
  geom_ribbon(aes(ymin=ci95_low,ymax=ci95_up,fill=name),color=NA,alpha=1/6) +
  xlab("year of entry") + ylab("prevalence in year of entry (1=100%)") + 
  scale_y_continuous(limits=c(0,NA)) + # expand_limits(y=0.1) +
  theme_bw()
# save
if (F) {
  paste0(l_regr_mod_fitpars$foldername,"Ls_Lf_timetrend.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

  
# show plot (year: facets, age: x-axis)
l_regr_out$pred_vals_completed$l_prev_var_eth$plots <- lapply(1:8, function(k_plot) 
with(list(datafr=l_regr_out$pred_vals_completed$l_prev_var_eth$df_plots[[k_plot]]),
     datafr %>% filter(year_entry>=2000 & 
          value<0.999*l_regr_mod_fitpars$Ls_Lf_max[ifelse(grepl("Lf",unique(datafr$name)),"Lf","Ls")]) %>%
       complete(age_entry=full_seq(age_entry,1),
                name=unique(name)) %>%
ggplot(aes(x=age_entry,y=value,group=1)) + # 
  facet_wrap(~year_entry,scales="free_y") + # k_eth 
  geom_line() + geom_point(aes(size=n_datapts_prev), alpha=1/4) +
  ggtitle(label=paste0(datafr$name," preval estims: ", datafr$eth), 
    subtitle=l_regr_out$title_str ) +
  xlab("age of entry") + ylab("prevalence in year of entry (1=100%)") + 
  scale_y_continuous(limits=c(0,NA)) + # expand_limits(y=0.1) +
  theme_bw() ) # + theme(legend.position="none") )
)

# SAVE
lapply(1:8, function(k_plot) # save # if (T) {  # }
  with(l_regr_out$pred_vals_completed$l_prev_var_eth, 
       paste0(l_regr_mod_fitpars$foldername, "prevals/",
              paste0(names[[k_plot]][c("Var1","Var2")],
                     collapse="_"),".png") %>%
  ggsave(plot=plots[[k_plot]], width=32,height=20,units="cm") ) )


