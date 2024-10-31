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
  with(l_fitting, paste0("output/ETS_plots/",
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
       type="b", main=k_cntr, xlab="", ylab="Value (in thousands)") )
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
  with(l_fitting, "output/demogr_migration_data_plots/pLT_prop_by_age.png" ) %>%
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
l_fitting <- list(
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
    "fitting_array"=l_fitting$fitting_array,
    "switch_year"=2004,
    "Ls_Lf_max"=l_fitting$Ls_Lf_max,
    "ets_data"=ETS_time_since_entry_imm %>% mutate(LT_rate_int=0) %>% 
      filter(n_datapts_prev>=l_fitting$min_datapts | 
               all(n>=l_fitting$min_n_case) ),
    "df_cntr_spec_params"=lapply(names(l_cntr_spec_params), function(x) 
      l_cntr_spec_params[[x]]$df_fit_par) %>% bind_rows(),
    "l_adapt"=list("adapt_T_F"=T,"epsilon"=1/1e4,
                   "exp_acc_rate"=1/4,"start"=10,"max_scaling"=3) ),
  l_cov=list(cov_weight=0.95,cov_matr_start=5,cov_shift=10),
  lower_bounds=l_fitting$lower_bounds,
  upper_bounds=l_fitting$upper_bounds,
  n_length=500,
  step_size_vect=as.numeric(l_fitting$fitting_array)/10,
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
                  with(l_fitting,paste0(names(Ls_Lf_max),Ls_Lf_max,collapse="_")),"/",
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
l_fitting$fitting_array <- as.list(l_regr_mod_simple_mcmc$ret_vals_mean)
# foldername
l_fitting$foldername <- with(l_fitting,
                             paste0("output/inflow_progr_immigr/mcmc/regr_model/",
                                    paste0(names(Ls_Lf_max),Ls_Lf_max,collapse="_"),"/", 
                                    paste0( gsub("_","",names(fitting_array)), 
                                            signif(unlist(fitting_array),3),collapse="_"),"/"))

# concatenate with fitting params
l_regr_out <- list()
l_regr_out$ets_with_param_est <- fcn_join_ets_paramlists(
  df_ets=ETS_time_since_entry_imm %>% 
    group_by(preval_id) %>%
    filter(n_datapts_prev>=l_fitting$min_datapts | all(n>=l_fitting$min_n_case) ) %>%
    mutate(LT_rate_int=0),
  df_cntr_spec_pars=lapply(names(l_cntr_spec_params), 
                           function(x) l_cntr_spec_params[[x]]$df_fit_par) %>% 
    bind_rows(), #  %>% mutate(p_LT=ifelse(1,,)) 
  col_names=c("eth","year_entry","age_entry","timesinceent",
              "preval_id", "incid_const_Lf","incid_const_Ls","n"),
  fitting_array=l_fitting$fitting_array,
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
             up_lims=l_fitting$Ls_Lf_max ) })
toc()
# string for plot titles
l_regr_out$title_str <- with(l_fitting,paste0( paste0(paste0(names(fitting_array),"=",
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
  paste0(l_fitting$foldername,"cases_by_tsinceent.png") %>%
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
  paste0(l_fitting$foldername,"cases_by_age.png") %>% 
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
  paste0(l_fitting$foldername,"Ls_Lf_timetrend.png") %>% 
    ggsave(width=33,height=16,units="cm")
}

  
# show plot (year: facets, age: x-axis)
l_regr_out$pred_vals_completed$l_prev_var_eth$plots <- lapply(1:8, function(k_plot) 
with(list(datafr=l_regr_out$pred_vals_completed$l_prev_var_eth$df_plots[[k_plot]]),
     datafr %>% filter(year_entry>=2000 & 
          value<0.999*l_fitting$Ls_Lf_max[ifelse(grepl("Lf",unique(datafr$name)),"Lf","Ls")]) %>%
       complete(age_entry=full_seq(age_entry,1),name=unique(name)) %>%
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
       paste0(l_fitting$foldername, "prevals/",
              paste0(names[[k_plot]][c("Var1","Var2")],
                     collapse="_"),".png") %>%
  ggsave(plot=plots[[k_plot]], width=32,height=20,units="cm") ) )

# incid_Lf = sigmaF*prev_Lf, incid_Ls = sigmaS*prev_Ls,
if (F) {
  View(l_regr_out$fit_data_joined %>%
         mutate(
           n_prev_Lf_entry=prev_Lf_entry*imm_vol,
           n_incid_Lf_diagn=incid_const_Lf*prev_Lf_entry,
           n_prev_Lf_diagn=n_incid_Lf_diagn/l_fitting$fitting_array$sigma_F,
           #
           n_prev_Ls_entry=prev_Ls_entry*imm_vol,
           n_incid_Ls_diagn=incid_const_Ls*prev_Ls_entry,
           n_prev_Ls_diagn=n_incid_Ls_diagn/sigma_S) %>%
         mutate_if(is.numeric,signif,4) %>%
         relocate(c(year_entry,age_entry,timesinceent,imm_vol),.after=age) %>%
         relocate(c(n),.after=last_col()) ) # prev_Lf_entry,prev_Ls_entry
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# positivity data from TB-predict
l_PREDICT_data <- list()
l_PREDICT_data$raw <- read_csv("data/TB_PREDICT_data/PREDICT_data_for_NG_2020-11-30_JET.csv")
# columns:
# ethnicity, countryofbirth, dateofentry, yearssinceentry,
# tspot_result
# Negative            Positive            <NA> 
# 6293                1580                1551 
#
# qfngit_result
# indeterminate negative  positive          <NA> 
#   124          6678          2153         915 
#
# pos_either
# Negative Positive     <NA> 
#   6643     2540      687 

# PLOT
l_PREDICT_data$raw %>%
  filter(ukborn %in% "No" & grepl("India|Bangl|Pakis|Afric",ethnicity) & 
           yearsinuk<=5 & yearsinuk>=0 ) %>%
  mutate(yearsinuk=round(yearsinuk)) %>%
  group_by(ethnicity,age,yearsinuk) %>%
  summarise(n=n()) %>%
ggplot(aes(x=age,y=n)) + # ,group=yearsinuk,color=yearsinuk
  facet_grid(ethnicity~yearsinuk,scales="free") + 
  geom_line() + geom_point(alpha=1/3) + 
  ggtitle(label = "n tests by yrs-since-entry") +
  theme_bw()
if (F) {
  paste0("output/TB_predict/n_tests_tsinceentr.png") %>% 
    ggsave(width=32,height=20,units="cm")
}
 
# extract positivity data 
l_PREDICT_data$positivity <- l_PREDICT_data$raw %>%
  mutate(yearsinuk=round(yearsinuk)) %>%
  filter(ukborn %in% "No" & yearsinuk>=0) %>%
  group_by(ethnicity,age,yearsinuk) %>%
  summarise(tspot_pos_prop=sum(tspot_result %in% "Positive")/
              sum(tspot_result %in% c("Positive","Negative")),
            n_tspot_def=sum(tspot_result %in% c("Positive","Negative")),
            qfn_pos_prop=sum(qfngit_result %in% "positive")/
              sum(qfngit_result %in% c("positive","negative")),
            n_qfn_def=sum(qfngit_result %in% c("positive","negative")) ) %>%
  pivot_longer(!c(ethnicity,age,yearsinuk)) %>%
  mutate(test_type=ifelse(grepl("qfn",name),"qfn","tspot"),
         data_type=ifelse(grepl("pos_prop",name),"positivity","n_test")) %>%
  select(!name) %>% pivot_wider(names_from = data_type)

# PLOT
l_PREDICT_data$yrs_in_uk_cutoff <- 2
l_PREDICT_data$ntest_cutoff <- 2
l_PREDICT_data$positivity %>%
  filter(grepl("India|Bangl|Pakis|Afric",ethnicity) & 
           yearsinuk<=l_PREDICT_data$yrs_in_uk_cutoff & yearsinuk>=0) %>%
  # group_by(age,ethnicity,test_type) %>%
  # summarise(positivity=mean(positivity,na.rm=T),
  #           n_test=sum(n_test)) %>%
  mutate(positivity=ifelse(is.nan(positivity),NA,positivity)) %>% #  | n_test<2
  group_by(ethnicity,test_type,yearsinuk) %>% # ,yearsinuk
  arrange(age) %>% # Use fill to propagate last non-NA value
  mutate(trail_NA=rev(cumsum( rev(n_test) >= l_PREDICT_data$ntest_cutoff )) !=0,
         roll_mean=rollmean(positivity,fill=NA,k=3)) %>%
  # Keep rows where after_non_na is TRUE (removes rows after the last non-NA)
  filter(trail_NA) %>% # arrange(ethnicity,test_type,age) %>%
ggplot(aes(x=age,y=positivity,group=yearsinuk,
           color=factor(yearsinuk))) + # factor
  facet_grid(ethnicity~test_type) + 
  geom_point(alpha=1/3,aes(size=n_test)) + 
  geom_line(aes(y=roll_mean),linewidth=1) + # geom_smooth(method="loess", se=FALSE) +
  ggtitle(paste0("positivity (≥",
                 l_PREDICT_data$ntest_cutoff," tests) for t-since-entry ≤",
                 l_PREDICT_data$yrs_in_uk_cutoff,"yrs immigr.s") ) +
  # scale_x_continuous(limits=c(10,NA)) +
  ylab("positivity (1=100%)") +
  theme_bw() + joint_CoB_UK_params$standard_theme
if (F) {
  paste0("output/TB_predict/posit_tsincentr_",
         l_PREDICT_data$yrs_in_uk_cutoff,"yr_QFN_Tspot.png") %>% 
    ggsave(width=32,height=20,units="cm")
  }
  
# # for n_data=2, take inverse
  # with(list(l=as.matrix(xx %>% filter(grepl("India",eth) & preval_id==2820) %>%
  #                         ungroup() %>% select(incid_const_Lf,incid_const_Ls,n_case))), 
  #      inv(l[,c("incid_const_Lf","incid_const_Ls")]) %*% l[,"n_case"])
  # 
  # # for n_data>2, pseudoinverse
 
  # # FORMULA
  # l_sol$prev_sol_inv <- with(l_sol,  (inv(t(C_m) %*% C_m) %*% t(C_m)) %*% n_vals)
  # 
  # # product (with a guess)
  # bind_cols(n_pred=l_sol$C_m %*% c(0.05,1/4), n_case=l_sol$n_vals)
  # # error with sol
  # sum( ( l_sol$n_vals - l_sol$C_m %*% l_sol$prev_sol )^2 )
  # # error with guess
  # sum( (l_sol$n_vals - l_sol$C_m %*% c(0.05,1/4))^2)
  
# error with sol
# sum( ( l_sol$n_vals - l_sol$C_m %*% l_sol$prev_sol_lsei$X )^2 )
# error with guess
# sum( (l_sol$n_vals - l_sol$C_m %*% c(0.05,1/4) )^2)

# no. of datapts per unknown (we need at least 2 datapoints)
 #  ets_with_param_est %>%
 #    group_by(eth,n_datapts_prev) %>%
 #    summarise(n_occurence=n()) %>%
 #    group_by(eth) %>%
 #    mutate(freq=n_occurence/sum(n_occurence)) %>%
 # ggplot(aes(x=n_datapts_prev,y=freq)) + facet_wrap(~eth) +
 #    geom_line() + geom_point() +
 #    geom_text(data=ets_with_param_est %>% group_by(eth) %>% summarise(n_tot=n()),
 #              aes(x=1,y=0.1,label=n_tot)) +
 #    scale_x_continuous(breaks=1:14) + theme_bw()

# library("future.apply")  # For parallelization
# plan(multisession)  # This uses multiple cores
# tic()
# l_regr_out <- future_lapply(seq_along(l_regr_out$ets_split), function(k_ct) {
#   k_prev_id <- names(l_regr_out$ets_split)[k_ct]
#   xx_sel <- l_regr_out$ets_split[[k_ct]]
#   solve_lsei(xx_sel,k_prev_id,
#              col_names=c("incid_const_Lf","incid_const_Ls"),up_lims=c(1/4,1/4))
# }, future.packages = c("limSolve", "dplyr"))
# toc()


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# simple mcmc for progression model w/o CoB dynamics
# preval age struct (in a given yr) is generated by a function (beta/gamma distrib),
# the parameters of this function are fitting params

# Ls solution
# x0*exp( - (exp(gamma*t)-1)*sigma*exp(a*gamma)/gamma )
# eg. if gamma=0.1, sigmaS0=1/1e3, age_entry=30
# 1*exp( -(exp(0.1*(0:50))-1)*(1/1e3)*exp(30*0.1)/0.1 )
# incident cases:
# ( sigma*exp((a+t)*gamma) )*x0*exp( - (exp(gamma*t)-1)*sigma*exp(a*gamma)/gamma )
# definite integral of incidence:
# -x0*exp( -( (exp(a*gamma)*sigma/gamma)*(exp(gamma*t)-1) ) ) 
# incident cases in the period [t-1,t] (definite integral of incidence over [t-1,t])
# x0*(exp( -(exp(a*gamma)*sigma/gamma)*(exp(gamma*(t-1))) ) - 
#       exp( -(exp(a*gamma)*sigma/gamma)*(exp(gamma*t)) ) )
# denoting (exp(a*gamma)*sigma/gamma) -> C
# x0*(exp( -C*(exp(gamma*(t-1))) ) - exp( -C*(exp(gamma*t)) ) )

# fitting array (needs to be numerical)
l_fitting<-list()
l_fitting$fitting_array <- c(
                   # "max_Ls"=rep(0.2,4)+(-1.5:1.5)/50,
                   # "max_Lf"=rep(0.01,4)+(-1.5:1.5)/5e3,
                   "betadistr_Ls_alpha"=rep(2,4)+(-1.5:1.5)/5,
                   "betadistr_Ls_beta"=rep(5,4)+(-1.5:1.5)/5,
                   "betadistr_Lf_alpha"=rep(3,4)+(-1.5:1.5)/5,
                   "betadistr_Lf_beta"=rep(12,4)+(-1.5:1.5)/5,
                   "foi_decl_start_yr"=rep(2000,4)+(-1.5:1.5)*2, # 
                   "foi_coeff"=rep(1/1000,4)+(-1.5:1.5)/5000,
                   "sigma_F"=1/3,
                   "slowprogr_baseval"=1/600,
                   "slow_progr_expdep"=0.04)
l_fitting$lower_bounds <- unlist(lapply(names(l_fitting$fitting_array), 
                                        function(x) ifelse(grepl("alpha",x),1,0) ))
l_fitting$lower_bounds[grepl("foi_decl",names(l_fitting$fitting_array) )] <- (
            ETS_time_since_entry_imm %>% 
              group_by(eth) %>%
              summarise(year_entry=min(year_entry)) %>% 
              mutate(eth=factor(eth,levels=names(l_cntr_spec_params))) %>% 
              arrange(eth))$year_entry
l_fitting$upper_bounds <- unlist(lapply(names(l_fitting$fitting_array), 
              function(x) ifelse(grepl("max",x),0.4,
                  ifelse(grepl("foi_decl",x),max(ETS_time_since_entry_imm$year),Inf) ) ))

# dataframe of parameters
xx <- fcn_exp_model_list_to_df(
               list_exp_model = fcn_exp_mod_paramlist_from_array(
               fit_array=l_fitting$fitting_array,
               year_range = joint_CoB_UK_params$data_start_year:max(ETS_time_since_entry_imm$year),
               names_fit_array=names(l_fitting$fitting_array),
               cntr_names=names(l_cntr_spec_params)) )
# left_join(ETS_time_since_entry_imm, xx, by=c("eth","year_index"))

# change one parameter
# l_fitting$fitting_array[grepl("foi_coeff",names(l_fitting$fitting_array))][1] <- 1/10
# l_fitting$fitting_array[grepl("foi_decl",names(l_fitting$fitting_array))]

# single simulation
x_out_last_it <- fcn_exp_mod_LLH(
  fit_array=l_fitting$fitting_array,
  names_fit_array=names(l_fitting$fitting_array),
  cntr_names = names(l_cntr_spec_params),
  ets_data = ETS_time_since_entry_imm,
  joint_params = joint_CoB_UK_params, 
  fixed_pars = list("Ls_age_scale"=2,"Lf_age_scale"=1,
                    "max_Ls"=0.22,"max_Lf"=0.009),
  type_out = "output")
# PLOT
x_out_last_it %>%
  group_by(eth,timesinceent,year) %>%
  summarise(modeled_cases=sum(modeled_cases), n=sum(n)) %>%
ggplot(aes(x=timesinceent)) + facet_grid(eth~year,scales="free_y") +
  geom_line(aes(y=modeled_cases)) +  #  
  geom_point(aes(y=n),alpha=1/5,color="blue") + 
  scale_x_continuous(limits=c(0,NA)) + scale_y_continuous(limits=c(0,NA)) + 
  ggtitle("# cases 2006-2018: modelled vs data, by time-since-entry",
          subtitle = paste0("LLH=",round(sum(x_out_last_it$log_LLH))) ) + #
  xlab("yrs since entry") + ylab("n") +
  theme_bw() + joint_CoB_UK_params$standard_theme


# launch MCMC
tic()
df_array_acc <- fcn_exp_mod_simple_mcmc(
        list_all_inputs=list(
            "fitting_array"=l_fitting$fitting_array,
            "l_cntr_spec_params"=l_cntr_spec_params,
            "ETS_time_since_entry_imm"=ETS_time_since_entry_imm,
            "joint_CoB_UK_params"=joint_CoB_UK_params,
            "fixed_pars"=list("Ls_age_scale"=2,"Lf_age_scale"=1,
                              "max_Ls"=0.22,"max_Lf"=0.009),
            "l_adapt"=list("adapt_T_F"=T,"epsilon"=1/1e4,
                           "exp_acc_rate"=1/3,"start"=50,"max_scaling"=3) ),
        l_cov=list(cov_weight=0.95,cov_matr_start=50,cov_shift=50,
                   l_vartypes = c("1","2","3","4","sigma|slow")), # diag_corr_term=1/3
        lower_bounds=l_fitting$lower_bounds,
        upper_bounds=l_fitting$upper_bounds,
        n_length=2e3,
        step_size_vect=as.numeric(l_fitting$fitting_array)/50,
        print_every_nth=list(all_T_F=T,all=10,accept_T_F=T,accept_n=1,acc_val=F),
                    trunc_alg=c("gibbs","rejection")[2]) #
toc()

# unlist(c(tail(df_array_acc[,-c(1,ncol(df_array_acc))],1)))                      
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# PLOT mcmc evol
df_array_acc %>%
  mutate(n_it=as.numeric(n_it)) %>%
  # filter(n_it>300) %>% #  & n_it<550
  pivot_longer(!n_it) %>%
  mutate(n_it=as.numeric(n_it),
         vartype=gsub("[0-9]","",name),
         eth=case_when(grepl("1",name) ~ "IND",
                       grepl("2",name) ~ "PAK",
                       grepl("3",name) ~ "BGD",
                       grepl("4",name) ~ "SSAFR"),
         full_name=ifelse(!is.na(eth),paste0(vartype,".",eth),vartype) ) %>%
  group_by(full_name,eth) %>%
  mutate(norm_val=ifelse(grepl("LLH",full_name),value,value/mean(value))) %>%
ggplot(aes(x=n_it,y=value,group=eth,color=eth)) + 
  facet_wrap(~vartype,scales="free_y") + # vartype full_name
  geom_line() + # scale_color_manual(values = c("black")) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# output
if (F) {
paste0("output/inflow_progr_immigr/mcmc/exp_model/","mcmc_evol_vartype.png") %>%
  ggsave(width=33,height=16,units="cm")
}

# output with LLH results (last accepted iter)
x_out_last_it <- fcn_exp_mod_LLH(
        fit_array=as.numeric(tail(df_array_acc[,-c(1,ncol(df_array_acc)+c(-1,0))],1) ),
                names_fit_array=names(l_fitting$fitting_array),
                cntr_names = names(l_cntr_spec_params),
                ets_data = ETS_time_since_entry_imm,
                joint_params = joint_CoB_UK_params, 
                fixed_pars = list("Ls_age_scale"=2,"Lf_age_scale"=1,
                                  "max_Ls"=0.22,"max_Lf"=0.009),
                type_out = "output")
# correlation
cor(x_out_last_it$modeled_cases,ETS_time_since_entry_imm$n)

# plot cases by AGE, faceted by t-since-entry
# x_out_last_it %>% filter(grepl("India",eth) & year==2010) %>%
# ggplot(aes(x=age)) + facet_wrap(~timesinceent,scales = "free_y") + 
#   geom_point(aes(y=n),alpha=1/4) + geom_line(aes(y=modeled_cases,group=1)) + 
#   theme_bw() # + joint_CoB_UK_params$standard_theme

# sample multiple param sets
x_out_sample <- lapply(
  sample(round(0.75*nrow(df_array_acc)):nrow(df_array_acc),size = 20), function(x)
  fcn_exp_mod_LLH(fit_array = as.numeric(df_array_acc[x,-c(1,ncol(df_array_acc)+c(-1,0))]),
                names_fit_array=names(l_fitting$fitting_array),
                cntr_names = names(l_cntr_spec_params),
                ets_data = ETS_time_since_entry_imm, 
                joint_params = joint_CoB_UK_params,
                fixed_pars=list("Ls_age_scale"=2,"Lf_age_scale"=1,
                                "max_Ls"=0.22,"max_Lf"=0.009),
                type_out="output") %>% 
  select(eth,year,year_entry,timesinceent,age,
         model_Ls_preval,model_Lf_preval,modeled_cases,log_LLH) %>%
  mutate(n_it=x) ) %>% bind_rows()

# plot prevalence estimates (for last n accepted param)
x_out_sample %>% mutate(age_entry=age-timesinceent) %>%
  group_by(eth,age_entry,year_entry,n_it) %>%
  summarise(model_Ls_preval=unique(model_Ls_preval),
            model_Lf_preval=unique(model_Lf_preval)) %>%
  pivot_longer(!c(eth,age_entry,year_entry,n_it)) %>%
  # filter(n_it %in% min(x_out_sample$n_it)) %>%
  group_by(n_it,eth,year_entry,name) %>% 
  complete(age_entry=full_seq(age_entry,1),fill=list(value=NA)) %>%
ggplot(aes(x=age_entry,y=100*value,
           group=interaction(n_it,year_entry),color=year_entry)) + 
  facet_grid(name~eth,scales = "free_y") + geom_line() + 
  ylab("% preval") + scale_y_continuous(limits=c(0,NA)) + # scale_y_log10() + 
  theme_bw()
# output
if (F) {
paste0("output/inflow_progr_immigr/mcmc/exp_model/","preval_estims.png") %>%
  ggsave(width=33,height=16,units="cm")
}

# plot by time since entry
ggplot() + facet_grid(eth~year,scales="free_y") +
  geom_line(data=x_out_sample %>% 
              filter( timesinceent<=70 & year %% 2 == 0) %>% #  
              group_by(eth,year,timesinceent,n_it) %>%
              summarise(n_mod=sum(modeled_cases)),
            aes(x=timesinceent,y=n_mod,group=n_it),alpha=1/6) +  #  
  geom_point(data=ETS_time_since_entry_imm %>% 
               filter( timesinceent<=70& year %% 2 == 0) %>% # 
               group_by(eth,year,timesinceent) %>%
               summarise(n=sum(n)),
             aes(x=timesinceent,y=n),alpha=1/5,color="blue") + 
  scale_x_continuous(limits=c(0,NA)) + scale_y_continuous(limits=c(0,NA)) + 
  ggtitle("# cases 2006-2018: modelled vs data, by time-since-entry",
          subtitle = paste0("LLH=",round(median((x_out_sample %>% group_by(n_it) %>% 
              summarise(log_LLH=sum(log_LLH)))$log_LLH)))) + #
  xlab("yrs since entry") + ylab("n") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# output
paste0("output/inflow_progr_immigr/mcmc/exp_model/","t_since_entry.png") %>%
  ggsave(width=33,height=16,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### 
# plot by AGE
ggplot() + facet_grid(eth~year,scales="free_y") +
  geom_line(data=x_out_sample %>% 
              filter(timesinceent<=70 & year %% 2 == 0) %>% #  &
              group_by(eth,year,age,n_it) %>%
              summarise(n_mod=sum(modeled_cases)),
            aes(x=age,y=n_mod,group=n_it),alpha=1/6) +  #  
  geom_point(data=ETS_time_since_entry_imm %>% 
               filter( timesinceent<=70 & year %% 2 == 0) %>% # year %% 2 == 0 &
               group_by(eth,year,age) %>%
               summarise(n=sum(n)), aes(x=age,y=n),alpha=1/5,color="blue") +
  scale_x_continuous(limits=c(0,NA)) + scale_y_continuous(limits=c(0,NA)) + 
  ggtitle("# cases 2006-2018: modelled vs data, by age",
          subtitle=paste0("LLH=",round(median((x_out_sample %>% group_by(n_it) %>% 
                summarise(log_LLH=sum(log_LLH)))$log_LLH)))) + #
  xlab("age (at diagn.)") + ylab("n") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# output
paste0("output/inflow_progr_immigr/mcmc/exp_model/","n_by_age.png") %>%
  ggsave(width=33,height=16,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# library(mcmc)
# MCMC with metrop
# metrop
# if (F) {
# out_metrop <- metrop(obj = fcn_exp_mod_LLH,
#                      initial = as.numeric(fitting_array),
#                      nbatch = 100, scale = 1/1e5,
#                      names_fit_array=names(fitting_array),
#                      cntr_names=names(l_cntr_spec_params),
#                      ets_data = ETS_time_since_entry_imm,
#                      joint_params = joint_CoB_UK_params,
#                      debug=T)
# 
# plot(ts(out_metrop$batch[,1:10])) # [1e3:2e3,]
# 
# data.frame(out_metrop$batch) %>%
#   setNames(names(fitting_array)) %>%
#   rownames_to_column(var = "n_it") %>%
#   pivot_longer(!n_it) %>%
#   mutate(n_it=as.numeric(n_it),
#          name=case_when(grepl("1",name) ~ paste0(gsub("1","",name),".IND"),
#                         grepl("2",name) ~ paste0(gsub("2","",name),".PAK"),
#                         grepl("3",name) ~ paste0(gsub("3","",name),".BGD"),
#                         grepl("4",name) ~ paste0(gsub("4","",name),".SSAFR"),
#                         .default = name)) %>%
# ggplot(aes(x=n_it,y=value,group=1)) + 
#   geom_line() + facet_wrap(~name,scales = "free_y") +
#   theme_bw() + joint_CoB_UK_params$standard_theme
# }

# h <- function(x) if (all(x >= 0) && sum(x) <= 1) return(1) else return(-Inf)
# out <- metrop(obj=h, initial = rep(0, 5),nbatch = 1000)
# # acceptance rate too low
# out <- metrop(out, scale = 0.1)
# out$accept
# t.test(out$accept.batch)$conf.int
# plot(out$batch[ , 1])
# # but run length too short (few excursions from end to end of range)
# out <- metrop(out, nbatch = 1e4)
# out$accept
# out <- metrop(out, blen = 250, nbatch = 100)
# apply(out$batch, 2, mean) 
# apply(out$batch, 2, sd) / sqrt(out$nbatch) # Monte Carlo standard errors
# t.test(out$accept.batch)$conf.int
# acf(out$batch[ , 1]) # appears that blen is long enough
# 
# plot(out$batch[,1])


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# if (F) {
#   # covariance matrix
#   x_cov <- cov(df_array_acc[,-c(1,ncol(df_array_acc))])
#   #
#   x_cov[lower.tri(x_cov)] <- NA
#   heatmap(x_cov, Colv = NA, Rowv = NA,revC = T,)
#   
#   as.data.frame(x_cov) %>% rownames_to_column(var = "var1") %>%
#     mutate(n_it=as.numeric(row_number())) %>% 
#     pivot_longer(!c(var1,n_it),names_to = "var2") %>%
#     select(!n_it) %>%
#     # filter(!is.na(value)) %>%
#     ggplot(aes(var1, var2, fill = value)) + geom_tile() + # Exclude NA values na.rm = TRUE
#     scale_fill_gradient2(low="blue",high="red",mid="white",midpoint=0,na.value = "grey") +
#     theme_bw() + theme(axis.text.x = element_text(angle=90, hjust=1)) +
#     labs(x="",y="") # theme(axis.text.x = element_text(angle = 90, hjust = 1))
#   
#   # plot negative values
#   as.data.frame(x_cov) %>% rownames_to_column(var="var1") %>%
#     mutate(n_it=as.numeric(row_number())) %>% 
#     pivot_longer(!c(var1,n_it),names_to = "var2") %>%
#     filter(!is.na(value) & value<0) %>%
#     arrange(value) %>%
#     ggplot(aes(var1, var2, fill = value)) + geom_tile() + # Exclude NA values na.rm = TRUE
#     scale_fill_gradient2(low="blue",high="red",mid="white",midpoint=0,na.value = "grey") +
#     theme_bw() + theme(axis.text.x = element_text(angle=90, hjust=1)) +
#     labs(x="",y="")
#   # data.frame(x = df_array_acc$foi_decl_start_yr2, y = df_array_acc$foi_decl_start_yr4) %>%
#   #   arrange(x) %>%
#   # ggplot(aes(x=x,y=y)) + geom_point() + theme_bw()
# }

# df_fitted <- data.frame(name=colnames(df_array_acc[,-c(1,ncol(df_array_acc))]),
#                         value=as.numeric(tail(df_array_acc[,-c(1,ncol(df_array_acc))],1)) ) %>%
#   mutate(eth_num=as.numeric(str_extract(name, "\\d+")),
#          eth=ifelse(is.na(eth_num),NA,names(l_cntr_spec_params)[eth_num]),
#          name=gsub("[0-9]","",name)) %>%
#   pivot_wider(names_from = name) %>%
#   mutate(sigma_F=coalesce(sigma_F, first(na.omit(sigma_F))),
#          slowprogr_baseval=coalesce(slowprogr_baseval, first(na.omit(slowprogr_baseval))),
#          slow_progr_expdep=coalesce(slow_progr_expdep, first(na.omit(slow_progr_expdep)))) %>%
#   filter(!is.na(eth))
#
# lapply(names(l_cntr_spec_params), function(x)
#   data.frame(eth=x,age_index=(1:36)*2.5,
#              Lf_preval=df_fitted$max_Lf[grepl(x,df_fitted$eth)]*dgamma(x=1:36, 
#                               shape=df_fitted$gamma_fcn_shape_F[grepl(x,df_fitted$eth)],
#                               rate=df_fitted$gamma_fcn_rate_F[grepl(x,df_fitted$eth)])) ) %>%
#   bind_rows() %>%
# ggplot(aes(x=age_index,y=Lf_preval*100)) + facet_wrap(~eth,scales = "free_y") +
#   geom_line() + ylab("% preval") +
#   theme_bw()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# logistic fcn for Ls
# plot((1:36)*2.5, (l_seir_params$df_ode_sol %>% filter(time==max(l_seir_params$df_ode_sol$time) &
#          vartype %in% "Ls"))$prop_pop,ylim=c(0,0.3))
# lines((1:36)*2.5, 0.28942740/(1+exp(-0.3*((1:36)-6) )),col="blue")
# ### ### ### ### ### 
# # gamma fcn for Lf
# plot((1:36)*2.5, (l_seir_params$df_ode_sol %>% filter(time==max(l_seir_params$df_ode_sol$time) &
#           vartype %in% "Lf"))$prop_pop,ylim=c(0,0.1),ylab="Lf",type="b")
# lines((1:36)*2.5, 0.8*dgamma(x = (1:36),shape = 3.5,rate = 0.5) ,col="blue" )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE sols

# how does age distrib depend on FOI and other params?

l_seir_params <- list()
l_seir_params$sel_cntr=names(l_cntr_spec_params)[1]

### ### ### ### ### 
# population data
# 1881:2020 (simulated)
plot(1881:2020, with(l_cntr_spec_params[[l_seir_params$sel_cntr]],rowSums(CoB_pop_dyn))/1e6,
     ylab="pop size (millions)",type = "b")
# values in 1975
round(l_cntr_spec_params[[l_seir_params$sel_cntr]]$CoB_pop_dyn[
  with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1,])

# create param list
l_seir_params$start_yr_ind=with(joint_CoB_UK_params,data_start_year-sim_start_yr)+1
l_seir_params <- c(l_seir_params,
                   with(joint_CoB_UK_params, 
                      list(n_age=n_age,d_age=d_age,foi_init=0.04, sigma_F=1/3,
                    # sigma_S=exp( ((1:joint_CoB_UK_params$n_age)-1)*0.11)/1e3,
                    p_F=0.32,
                    k_recov=1/5,
                    death_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$m_CoB_deaths_by_age[
                          with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr),],
                    birth_rate=l_cntr_spec_params[[l_seir_params$sel_cntr]]$ann_births_from_1950[
                          with(joint_CoB_UK_params,data_start_year-agestr_data_start_yr)],
                    cont_matr=l_cntr_spec_params[[l_seir_params$sel_cntr]]$cont_matr,
                    # initial cond in 1975
                    init_cond=with(l_seir_params,
                          l_cntr_spec_params[[sel_cntr]]$CoB_pop_dyn[start_yr_ind,]) )) )
# stat sol to popul (disregarding TB)
l_seir_params$K_age <- with(l_seir_params,-diag(rep(1/d_age,n_age)))
l_seir_params$K_age[
  row(l_seir_params$K_age)==col(l_seir_params$K_age)+1] <- with(l_seir_params,rep(1/d_age,n_age-1))
l_seir_params$stat_pop <- solve( diag(l_seir_params$death_rate)-l_seir_params$K_age) %*% 
  c(l_seir_params$birth_rate,rep(0,l_seir_params$n_age-1))
# CONTACT MATRIX: HOME OR ALL?
load("data/contact_matr/contact_all.rdata")
# l_cm_india <- list(); l_cm_india$all <- contact_all$IND; l_cm_india$home <- contact_home$IND
l_seir_params$cont_matr <- fcn_add_extra_cols_cont_matr(
  cont_matr=fcn_double_resol_cont_matrix(contact_home$IND),
  n_res=2)

# scan in FOI
# l_seir_params$foi_scale <- 1e3
# LHS
l_seir_params$lhs_size <- 20e3
l_seir_params$lhs_matrix <- randomLHS(l_seir_params$lhs_size, 6)
# Transform each parameter according to its specified range and scale
l_seir_params$df_LHS <- with(l_seir_params,data.frame(
  p_F=lhs_matrix[,1]*(0.95-0.01)+0.01,#Linearfrom0.05to0.8
  foi_init=10^(lhs_matrix[,2]*(log10(2)-log10(1e-3))+log10(1e-3)) ,#Logfrom0.001to0.1
  sigma_F=lhs_matrix[,3]*(2-0.05)+0.05, # Linearfrom0.1to1
  slowprogr_exp_dep=10^(lhs_matrix[,4]*(log10(0.05)-log10(1/1e3))+log10(1/1e3)),#Logfrom1/1e3to0.05
  slowprogr_baseval=10^(lhs_matrix[,5]*(log10(1/100)-log10(1/1e4))+log10(1/1e4)),#Logfrom1/1e4to1/100
  k_recov=lhs_matrix[,6]*(1-0.1)+0.1) ) # Linearfrom0.1to1

l_seir_params$seed_size <- 1e5
tic()
for (k_foi in 1:nrow(l_seir_params$df_LHS)) {

l_seir_params[colnames(l_seir_params$df_LHS)] <- as.list(l_seir_params$df_LHS[k_foi,])
l_seir_params$sigma_S <- with(l_seir_params,slowprogr_baseval*exp(slowprogr_exp_dep*(0:35)*2.5))
# 0.1-0.2s for 500y simul -> 1/3000 sec per yr of simul
# scale rows of contact matrix to emulate lower susceptibility at younger age
# l_seir_params$cont_matr_rescale <- sweep(l_seir_params$cont_matr,1,seq.int(10,1,length.out=36),"/")

l_seir_params$ode_sol <- ode(y=with(l_seir_params,c(c(stat_pop)-seed_size, 
                                      unlist(lapply(rep(seed_size,4),rep,n_age)) )),
                             times=1:500, func=deriv_seir_CoB_static_pop,
                             parms=l_seir_params )
# age group sizes at last timepoint
l_seir_params$n_by_age_t_end[[k_foi]] <- colSums(matrix(c(tail(l_seir_params$ode_sol[,-1],1)),
                                                        nrow=5,byrow=T))

l_seir_params$sum_rel_ch_transient <- sum(colSums(sweep(
                          abs(matrix(c(  tail(l_seir_params$ode_sol[,-1],1) - 
                           l_seir_params$ode_sol[nrow(l_seir_params$ode_sol)-10,-1]),
         nrow=5,byrow=T)),2,l_seir_params$n_by_age_t_end[[k_foi]], "/")))

# reshape to datafr
l_seir_params$out_LHS[[k_foi]] <- data.frame(
           age=(1:36)*2.5, age_index=1:36,
           foi=l_seir_params$foi_init,
           k_par=k_foi,
           sum_rel_change_last10yrs=l_seir_params$sum_rel_ch_transient,
           pop_size=l_seir_params$n_by_age_t_end[[k_foi]],
           S_preval=c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)] / 
             l_seir_params$n_by_age_t_end[[k_foi]],
           Ls_preval=c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)+36] / 
                            l_seir_params$n_by_age_t_end[[k_foi]],
           Lf_preval=c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)+36*2] / 
             l_seir_params$n_by_age_t_end[[k_foi]],
           I_preval=c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)+3*36] / 
             l_seir_params$n_by_age_t_end[[k_foi]],
           R_preval=c(tail(l_seir_params$ode_sol[,-1],1))[(1:36)+4*36] / 
             l_seir_params$n_by_age_t_end[[k_foi]])
# print progress
if (k_foi %% (l_seir_params$lhs_size/1e3) ==0) {
  print(paste0(100*signif(k_foi/l_seir_params$lhs_size,3),"% done")) }

}
toc()

# select subset from SCAN by some crit
l_seir_params$sel_crit <- list(S=list(min_lt=0.4,max_lt=NA), 
                               R=list(min=NA,max_lt=0.02),
                               Ltot_preval=list(max_st=0.4,max_lt=0.1),
                               sum_rel_ch=list(st=0.05))
l_seir_params$out_sel_LHS <- l_seir_params$out_LHS %>% bind_rows() %>%
  mutate(Ltot_preval=Ls_preval+Lf_preval) %>%
  group_by(k_par) %>% 
  filter(min(S_preval) > l_seir_params$sel_crit$S$min_lt & 
         max(R_preval) > l_seir_params$sel_crit$R$max_lt & 
         max(Ltot_preval) > l_seir_params$sel_crit$Ltot_preval$max_lt &
         max(Ltot_preval) < l_seir_params$sel_crit$Ltot_preval$max_st &
           sum_rel_change_last10yrs<l_seir_params$sel_crit$sum_rel_ch$st ) %>%
  pivot_longer(!c(age,age_index,pop_size,k_par,foi,sum_rel_change_last10yrs)) 
# PLOT
l_seir_params$out_sel_LHS %>%
ggplot(aes(x=age,y=value,group=foi,color=foi)) + 
  facet_wrap(~name,scales="free_y",nrow=2) +
  geom_line(alpha=1/3) + # geom_point() +
  ggtitle(label="",subtitle=fcn_print_name_vals(with(l_seir_params,
              unlist(sel_crit)[!is.na(unlist(sel_crit))])) ) +
  ylab("prevalence (1=100%)") + scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/seir_model_testing/lhs_prevals_",
       fcn_print_name_vals(c(na.omit(unlist(l_seir_params$sel_crit))),
                           btwn_name_val="",btwn_vars="_"),".png") %>%
ggsave(width=33,height=16,units="cm")
}

# path plots of paired prevalences
fcn_create_all_variable_pairs(df=l_seir_params$out_sel_LHS %>%
  filter(!name %in% c("Ltot_preval")) %>% #  & age==25 ,"R_preval"
  pivot_wider() %>% ungroup() %>%
  select(k_par,age,S_preval,Ls_preval,Lf_preval,I_preval,R_preval), # 
  index_cols=c("k_par","age")) %>%
  mutate(var_pair=gsub("_preval","",var_pair)) %>%
ggplot() + facet_wrap(~var_pair,scales = "free") + 
  geom_path(aes(x=var1,y=var2,group=k_par,color=age),alpha=2/3) + 
  ggtitle(label="",subtitle=fcn_print_name_vals(c(na.omit(unlist(l_seir_params$sel_crit))))) + 
  theme_bw()
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/seir_model_testing/var_pairs_",
       fcn_print_name_vals(c(na.omit(unlist(l_seir_params$sel_crit))),
                           btwn_name_val="",btwn_vars="_"),".png") %>%
ggsave(width=33,height=16,units="cm")
}

# investigate contact matrix
# load("data/contact_matr/contact_all.rdata")
# l_cm_india <- list()
# l_cm_india$all <- contact_all$IND; l_cm_india$home <- contact_home$IND
# 
# # cont_matr <- fcn_double_resol_cont_matrix(l_cm_india$all)
# if (ncol(l_cm_india$all)<joint_CoB_UK_params$n_age) {
# l_cm_india$all <- fcn_add_extra_cols_cont_matr(
#   cont_matr=fcn_double_resol_cont_matrix(l_cm_india$all),
#   n_res=2)
# }

# bind_rows(lapply(1:2,function(x)
#   fcn_matrix_to_df(l_cm_india[[x]]) %>%
#     mutate(name=names(l_cm_india)[x]) )) %>%
# # fcn_matrix_to_df(l_cm_india$home) %>%
# ggplot(aes(row,col,fill=value)) + 
#   facet_wrap(~name) +
#   geom_tile(color="grey") + 
#   geom_text(aes(label=signif(value,2)),color="red",size=3.5) +
#   scale_x_continuous(breaks=1:16, expand=c(0,0)) +
#   scale_y_continuous(breaks=1:16, expand=c(0,0),transform="reverse") +
#   theme_bw()
# # SAVE
# if (F) {
# paste0("output/inflow_progr_immigr/seir_model_testing/cont_matrs_IND.png") %>%
# ggsave(width=32,height=24,units="cm")
# }


# distrib of params
left_join(l_seir_params$out_sel_LHS %>% 
            select(k_par,sum_rel_change_last10yrs) %>% distinct(), 
          l_seir_params$df_LHS %>% mutate(k_par=row_number())) %>%
  pivot_longer(!c(k_par,sum_rel_change_last10yrs)) %>%
ggplot(aes(x=value)) + facet_wrap(~name,scales = "free") + 
  geom_histogram() + 
  ggtitle(label="",subtitle=fcn_print_name_vals(with(l_seir_params,
            unlist(sel_crit)[!is.na(unlist(sel_crit))]))) +
  theme_bw()
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/seir_model_testing/lhs_param_distrib",
         fcn_print_name_vals(c(na.omit(unlist(l_seir_params$sel_crit))),
                             btwn_name_val="",btwn_vars="_"),".png") %>%
    ggsave(width=33,height=16,units="cm")
}

# peak age for Lf
l_seir_params$out_sel_LHS %>%
  filter(name %in% "Lf_preval") %>%
  group_by(k_par) %>%
  summarise(peak_age_Lf=age[value==max(value)]) %>%
#   filter(peak_age_Lf>=20) %>%
ggplot(aes(x=peak_age_Lf)) + 
  geom_histogram() + theme_bw()

# median/mean of other params by peak age (Lf)
left_join(
l_seir_params$out_sel_LHS %>%
  filter(name %in% "Lf_preval") %>%
  group_by(k_par) %>%
  summarise(peak_age_Lf=age[value==max(value)]),
l_seir_params$df_LHS %>% mutate(k_par=row_number()) ) %>%
  pivot_longer(!c(k_par,peak_age_Lf)) %>%
  group_by(peak_age_Lf,name) %>%
  summarise(mean=mean(value),
            median=median(value),
            ci50_low=quantile(value,probs=0.75),
            ci50_up=quantile(value,probs=0.25)) %>%
  pivot_longer(c(mean,median),names_to = "midval_type") %>%
ggplot(aes(x=peak_age_Lf)) + facet_wrap(~name,scales="free_y") +
  geom_line(aes(y=value,group=midval_type,color=midval_type)) +
  geom_point(aes(y=value,group=midval_type,color=midval_type),alpha=1/2) +
  geom_ribbon(aes(ymin=ci50_low,ymax=ci50_up),color=NA,alpha=1/4) +
  theme_bw()
# SAVE
if (F) {
  paste0("output/inflow_progr_immigr/seir_model_testing/param_stats_by_Lfpeak_age_",
         fcn_print_name_vals(
                x=c(na.omit(unlist(l_seir_params$sel_crit))),
                btwn_name_val="",btwn_vars="_"),".png") %>%
    ggsave(width=33,height=16,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Ls
l_seir_params$scale_age_Ls=2; l_seir_params$scale_age_Lf=1
# fit Ls with single guess
fcn_fit_preval_betadistr(par = c(alpha=1.75,beta=4,max_val=2), # ,scale_age=2
                 preval_data=l_seir_params$out_LHS[[11]]$Ls_preval, 
                 other_par=list(age_val = unique(l_seir_params$out_LHS[[1]]$age),
                                scale_age=l_seir_params$scale_age_Ls) )
# fit Lf with single guess
fcn_fit_preval_betadistr(par = c(alpha=3,beta=10,max_val=0.012), # ,scale_age=2
                         preval_data=(l_seir_params$out_LHS[[22]])$Lf_preval, 
                         other_par=list(age_val=unique(l_seir_params$out_LHS[[1]]$age),
                                     scale_age=1) )
### ### ### ### ### ### ### ### ### ### ### ### 
# Use optim to fit beta distr
df_optim_out <- list()
for (k_foi in 1:length(l_seir_params$out_LHS)) {
# optimise
l_max_vals <- c( 0.3*(k_foi/l_seir_params$foi_scale)/(k_foi/l_seir_params$foi_scale+0.03),
                 0.1*(k_foi/l_seir_params$foi_scale)/(k_foi/l_seir_params$foi_scale+1))
l_optim_out <- lapply(1:2, function(x) tryCatch(
  optim( par = list( c(alpha=1.75,beta=4), # ,max_val=3
                     c(alpha=3,beta=10))[[x]], # ,max_val=0.012
         fn=fcn_fit_preval_betadistr,
         preval_data=l_seir_params$out_LHS[[k_foi]][[c("Ls_preval","Lf_preval")[x] ]],
         other_par=list(age_val=unique(l_seir_params$out_LHS[[1]]$age),
                        scale_age=l_seir_params[[c("scale_age_Ls","scale_age_Lf")[x]]],
            max_fixed=T,max_val=l_max_vals[x]), 
         method="L-BFGS-B", lower=c(0,0,0) ),
  error=function(e) {
    cat("Error in iteration", k_foi, "with bounds. Retrying without bounds...\n")
    
    # Retry without bounds and the default method
    return( optim(
      par = list(c(alpha=1.75,beta=4), # ,max_val=3
                 c(alpha=3,beta=10))[[x]], # ,max_val=0.012
      fn=fcn_fit_preval_betadistr,
      preval_data=l_seir_params$out_LHS[[k_foi]][[ c("Ls_preval","Lf_preval")[x] ]],
      other_par=list(age_val = unique(l_seir_params$out_LHS[[1]]$age),
        scale_age=l_seir_params[[c("scale_age_Ls","scale_age_Lf")[x]]],
        max_fixed=T,
        max_val=l_max_vals[x]) ) )
  } ) )

names(l_optim_out) <- c("Ls_preval","Lf_preval")

for (k_f in 1:2) {
l_optim_out[[c("Ls_preval","Lf_preval")[k_f]]]$dbeta_pred_vals <- fcn_beta_distr_scaled(
             x_vals=unique(l_seir_params$out_LHS[[1]]$age), 
             params=c("max_val"=l_max_vals[k_f],
            # as.numeric(l_optim_out[[c("Ls_preval","Lf_preval")[k_f] ]]$par["max_val"])
             "scale_age"=l_seir_params[[c("scale_age_Ls","scale_age_Lf")[k_f] ]],
             "alpha"=as.numeric(l_optim_out[[c("Ls_preval","Lf_preval")[k_f] ]]$par["alpha"]),
             "beta"=as.numeric(l_optim_out[[c("Ls_preval","Lf_preval")[k_f] ]]$par["beta"]) ) ) 
}

# predicted values
df_optim_out[[k_foi]] <- lapply(c("Ls_preval","Lf_preval"), function(x) 
  bind_cols(data.frame(age_index=1:36,
                       vartype=x,
                       k_foi=k_foi,
                       conv=l_optim_out[[x]]$convergence,
                       sse=l_optim_out[[x]]$value,
                       pred_vals=l_optim_out[[x]]$dbeta_pred_vals,
                       max_val=l_max_vals[which(c("Ls_preval","Lf_preval") %in% x)] ),
            data.frame(t(as.matrix(l_optim_out[[x]]$par)))) ) %>% bind_rows()
}

# create dataframe of simul data (seir) + beta-distr fits
l_beta_fit_scan <- list()
l_beta_fit_scan$results <- bind_rows(
l_seir_params$out_LHS %>% bind_rows() %>%
  select(age,age_index,foi,Ls_preval,Lf_preval) %>%
  mutate(k_foi=as.numeric(factor(foi))) %>% 
  pivot_longer(c(Ls_preval,Lf_preval),names_to="vartype") %>%
  mutate(model_type="SEIR"),
df_optim_out %>% bind_rows() %>%
  rename(value=pred_vals) %>%
  mutate(age=age_index*2.5, model_type="beta_fit",
         foi=k_foi/l_seir_params$foi_scale) ) %>%
  select(age,foi,vartype,value,model_type) 
# %>% filter(round(foi %% 0.01,3) == 0 & foi>=0.04) 
# labels
l_beta_fit_scan$labels <- df_optim_out %>% bind_rows() %>% 
  mutate(foi=k_foi/l_seir_params$foi_scale) %>% 
  select(foi,vartype,alpha,beta,max_val) %>% unique() %>%
  # %>% filter(round(foi %% 0.01,3) == 0 & foi>=0.04) %>%
  mutate(lab_str=paste0("α=",signif(alpha,3),
                        "\nβ=",signif(beta,3),
                        "\nmax_val=",signif(max_val,3)))

# PLOT
l_beta_fit_scan$results %>% 
  filter(round(foi %% 0.01,3) == 0 & foi>=0.07) %>%
ggplot(aes(x=age,y=value,group=model_type,color=model_type)) + 
  facet_grid(vartype~foi,scales="free_y") + # ,labeller = labeller(foi=label_both)
  geom_line() + geom_point(alpha=1/6) +
  geom_text(data=l_beta_fit_scan$labels %>% 
              filter(round(foi %% 0.01,3) == 0 & foi>=0.07),
            aes(x=50,y=0.05,label=lab_str,group=1),color="black",size=3) +
  ylab("prevalence (1=100%)") + theme_bw() + 
  joint_CoB_UK_params$standard_theme + theme(legend.position="top")
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/mcmc/exp_model/betadistr_fits_seir_preval_age_fixedmaxval.png") %>% 
  ggsave(width=42,height=24,units="cm")
}

# correlations/scatter plots
lapply(list(c("alpha","beta"),c("alpha","max_val"),c("beta","max_val")), 
       function(x) (df_optim_out %>% bind_rows() %>%
                     mutate(foi=k_foi/l_seir_params$foi_scale))[,c("foi","vartype",x)] %>% 
         filter(foi>0.07) %>%
         setNames(c("foi","vartype","var1","var2")) %>% unique() %>% 
         mutate(var_comb=paste0(x,collapse = " - ")) ) %>%
  bind_rows() %>%
ggplot(aes(x=var1,y=var2,color=k_foi)) + 
  geom_point(size=1.5,alpha=1/2) + geom_line() +
  facet_wrap(vartype~var_comb,scales = "free") +
  theme_bw()

# k_foi - params
df_optim_out %>% bind_rows() %>% 
  mutate(foi=k_foi/l_seir_params$foi_scale) %>% 
  select(vartype,foi,k_foi,max_val,alpha,beta) %>% unique() %>%
  filter(foi>0.07) %>%
  pivot_longer(!c(vartype,foi,k_foi)) %>%
ggplot(aes(x=foi,y=value,color=k_foi)) + 
  facet_wrap(vartype~name,scales="free") +
  geom_point(size=2,alpha=1/3) + geom_path() +
  geom_text(aes(label=k_foi),size=3,color="black") +
  theme_bw()

# foi ~ max_val(Lf)
plot( unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07]),
  (df_optim_out %>% bind_rows() %>% mutate(foi=k_foi/l_seir_params$foi_scale) %>%
     select(foi,max_val,vartype) %>% unique() %>%
     filter(vartype %in% "Lf_preval" & foi>0.07))$max_val,ylim=c(0,0.025))
lines(unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07]),
      0.1*unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07])/(
        unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07]) + 1),col="red")

# foi ~ max_val(Ls)
plot( unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07]),
      (df_optim_out %>% bind_rows() %>% 
         mutate(foi=k_foi/l_seir_params$foi_scale) %>%
         select(foi,max_val,vartype) %>% unique() %>%
         filter(vartype %in% "Ls_preval" & foi>0.07))$max_val,ylim=c(0,0.4))
lines(unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07]),
      0.65*unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07])/(
        unique(l_beta_fit_scan$results$foi[l_beta_fit_scan$results$foi>0.07])+0.2),col="red")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

l_seir_params$foi_init=0.03
l_seir_params$sigma_S=(1/1e4)*exp(0.03*((1:joint_CoB_UK_params$n_age)-1))
l_seir_params$p_F=0.7
l_seir_params$k_recov=1/5
# 0.1-0.2s for 500y simul -> 1/3000 sec per yr of simul
# tic()
l_seir_params$ode_sol <- ode(y=c(l_seir_params$init_cond-1e3,
                                 unlist(lapply(c(0,0,1e3,0),rep,l_seir_params$n_age)) ),
                             times=1:200, func=deriv_seir_CoB_static_pop,
                             parms=l_seir_params )

# dataframe with var names
l_seir_params$df_ode_sol <- data.frame(l_seir_params$ode_sol) %>% pivot_longer(!time) %>%
  mutate(vartype=c("S","Ls","Lf","I","R")[
    ceiling(as.numeric(gsub("X","",name))/joint_CoB_UK_params$n_age)],
    age=as.numeric(gsub("X","",name))-
      (ceiling(as.numeric(gsub("X","",name))/joint_CoB_UK_params$n_age)-1
      )*joint_CoB_UK_params$n_age) %>% rename(x_name=name) %>%
  relocate(value,.after=last_col()) %>%
  group_by(time,age) %>%
  mutate(pop_size_agegr=sum(value)) %>% # ,prop_pop=value/pop_size_agegr
  pivot_longer(cols=c(pop_size_agegr,value)) %>%
  mutate(vartype=ifelse(name %in% "pop_size_agegr",name,vartype)) %>%
  select(!c(x_name,name)) %>% unique() %>%
  mutate(vartype=factor(vartype,levels=c("S","Ls","Lf","I","R","pop_size_agegr"))) %>%
  group_by(time,age) %>% 
  mutate(prop_pop=value/value[grepl("pop_size",vartype)]) 

# % of agegroup pop size
l_seir_params$df_ode_sol %>% 
  filter(vartype %in% c("Ls","Lf") & time>170 ) %>%
ggplot(aes(x=age*2.5,y=(prop_pop)*100,group=time,color=time)) +
  facet_wrap(~vartype,scales = "free_y") + 
  geom_line() + 
  ylab("% prevalence") + theme_bw()
# SAVE
if (F) {
paste0("output/inflow_progr_immigr/mcmc/exp_model/","seir_preval_onesim.png") %>% 
  ggsave(width=33,height=16,units="cm")
}

# PLOT absolute numbers
if (F) {
  l_seir_params$df_ode_sol %>%
    ggplot(aes(x=time,y=value/1e6,group=age,color=age)) + 
    facet_wrap(~vartype,scales = "free_y") + 
    geom_line() + 
    ylab("million ppl") + theme_bw()   }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ALGEBRAIC SOLVER

l_seir_params$foi_init=0.3
l_seir_params$K_age = -diag(rep(1/l_seir_params$d_age,l_seir_params$n_age))
l_seir_params$K_age[row(l_seir_params$K_age) == col(l_seir_params$K_age) + 1] <- 1/l_seir_params$d_age
l_seir_params$stat_pop_size = with(l_seir_params,
                                   c(-solve(K_age + diag(-death_rate)) %*% c(birth_rate, rep(0,n_age-1))))
# initial guess (S,Ls,Lf,I,R)
l_seir_params$init_guess_exp <- with(joint_CoB_UK_params, list(
  exp(-((1:n_age)-1)*l_seir_params$foi_init/2),
  (1-exp(-((1:n_age)-1)*l_seir_params$foi_init/4)),
  rep(l_seir_params$foi_init/10,n_age),
  rep(l_seir_params$foi_init/8,n_age),
  (1-exp(-((1:n_age)-1)*7/1e3))) )
# 
# l_seir_params$init_guess_coeffs <- c(1,1,0,0,1)
# l_seir_params$n_age <- joint_CoB_UK_params$n_age
l_seir_params$init_guess <- unlist( with(l_seir_params,lapply(1:length(init_guess_exp), function(x)
  stat_pop_size*init_guess_exp[[x]]) ))

# solve algebraically: ~0.02 sec
tic()
l_seir_params$x_sol_alg <- nleqslv(x=l_seir_params$init_guess, 
                                   fn=solve_algebr_CoB_static_pop,
                                   jac=NULL, l_seir_params)
toc()

# prevalence
plot( (l_seir_params$x_sol_alg$x / 
        rep(colSums(matrix(l_seir_params$x_sol_alg$x,nrow = 5,byrow = T)),5))[1:36] )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# example

library(mcmc)
data(logit)
out_glm <- glm(y ~ x1 + x2 + x3 + x4, data = logit, family = binomial, x = TRUE)

# LLH calculation
# lupost_factory <- function(x, y) function(beta) {
#   eta <- as.numeric(x %*% beta)
#   logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
#   logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
#   logl <- sum(logp[y == 1]) + sum(logq[y == 0])
#   return(logl - sum(beta^2) / 8)
# }

# lupost with all arguments
lupost_multivar <- function(x, y, beta) {
  eta <- as.numeric(x %*% beta)
  logp <- ifelse(eta < 0, eta - log1p(exp(eta)), - log1p(exp(- eta)))
  logq <- ifelse(eta < 0, - log1p(exp(eta)), - eta - log1p(exp(- eta)))
  logl <- sum(logp[y == 1]) + sum(logq[y == 0])
  return(logl - sum(beta^2) / 8)
}

# to get reproducible results
set.seed(42) 
# with multivar fcn
out_multivar <- metrop(obj = lupost_multivar,
              initial = as.numeric(coefficients(out_glm)), 
              nbatch = 1e3, x=out_glm$x, y=out_glm$y)
out_multivar$accept

### ### ### ### ### ### 

out_multivar <- metrop(obj=out_multivar, scale = 0.4, nbatch = 1e3, 
                       initial = as.numeric(coefficients(out_glm)), 
                       x=out_glm$x, y=out_glm$y)
out_multivar$accept

out_multivar <- metrop(out_multivar, nbatch = 1e4, 
                       initial = out_multivar$initial,
                       x=out_glm$x, y=out_glm$y)
t.test(out_multivar$accept.batch)$conf.int

# time series of chain
plot(ts(out_multivar$batch))
# autocorr plot
acf(out_multivar$batch)

tic(); out_multivar <- metrop(out_multivar, nbatch = 500, blen = 400,
                              initial = as.numeric(coefficients(out_glm)), 
                              x=out_glm$x, y=out_glm$y); toc()
# means of posteriors 
plot(apply(out_multivar$batch, 2, mean),out_glm$coefficients,
     xlim=c(0.3,1.25),ylim=c(0.3,1.25),col="red"); abline(a=0,b=1)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# adapt to our functions

# define fitting params
# l_fit_params <- list(p_F=0.95, sigma_F=1/2,slowprogr_baseval=1.7/1e3,
#                      slow_progr_expdep=0.04,k_recov=1/3,
#                      foi_init=list("India"=0.12,"Pakistan"=0.18,
#                                    "Bangladesh"=0.14,"Sub_Saharan_Africa"=0.15) ) 

# weave into metrop
# out_multivar <- metrop(obj = lupost_multivar,
#                        initial = as.numeric(coefficients(out_glm)), 
#                        nbatch = 1e3, x=out_glm$x, y=out_glm$y)
#
# LLH calc
# lupost_multivar(x=out_glm$x, y=out_glm$y, beta = as.numeric(coefficients(out_glm)) )

l_array <- c(p_F=0.5, sigma_F=1/2,slowprogr_baseval=1/1e3,
             slow_progr_expdep=0.04,k_recov=1/3, 
             India=0.12,Pakistan=0.18,
             Bangladesh=0.14,Sub_Saharan_Africa=0.15)

# fcn_calc_joint_all_groups_LLH(joint_params=joint_CoB_UK_params,
#                               list_cntr_spec_params=l_cntr_spec_params,
#                               list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
#                               fit_params_array = l_array,
#                               names_fit_params_array = names(l_array) )

out_metrop <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(l_array),
                     nbatch = 1e3, scale = 1/1e4, # blen = 50, 
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
# scale as matrix
tic()
out_metrop_scalematr <- metrop(obj = fcn_calc_joint_all_groups_LLH,
                     initial = as.numeric(tail(out_metrop_scalematr$batch,1)), # as.numeric(l_array),
                     nbatch = 1e5, 
                     scale = diag( c(p_F=1/1e2, sigma_F=1/1e2,
                                     slowprogr_baseval=1/1e4,
                                     slow_progr_expdep=1/1e2,k_recov=1/1e3,
                                     India=1/1e3,Pakistan=1/1e3,
                                     Bangladesh=1/1e2,Sub_Saharan_Africa=1/1e2)/7 ), # blen=50
                     joint_params=joint_CoB_UK_params,
                     list_cntr_spec_params=l_cntr_spec_params,
                     list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
                     names_fit_params_array = names(l_array),
                     debug=T)
toc()
# 35244.743/1e5=0.35 sec/calculation
# plot time series
plot(ts(out_metrop_scalematr$batch)) # [1e3:2e3,]

data.frame(out_metrop_scalematr$batch) %>%
  setNames(names(l_array)) %>%
  rownames_to_column(var = "n_it") %>%
  pivot_longer(!n_it) %>%
  mutate(n_it=as.numeric(n_it),
         name=case_when(grepl("India",name) ~ "FOI.IND",
                        grepl("Pakistan",name) ~ "FOI.PAK",
                        grepl("Bangladesh",name) ~ "FOI.BGD",
                        grepl("Sub_Saharan_Africa",name) ~ "FOI.SSAfr",
                        .default = name)) %>%
ggplot(aes(x=n_it,y=value,group=1)) + geom_line() + facet_wrap(~name,scales = "free_y") +
  theme_bw() + joint_CoB_UK_params$standard_theme
# SAVE
paste0("output/inflow_progr_immigr/mcmc/joint_fits/foi_const/out_metrop_scalematr_1e5/","ts.png") %>%
  ggsave(width=33,height=16,units="cm")

# speed of convergence (as fraction of value)
plot( ts(( out_metrop_scalematr$batch[-1,]-out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),])/
  out_metrop_scalematr$batch[-nrow(out_metrop_scalematr$batch),]) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# drjacoby
# https://mrc-ide.github.io/drjacoby/articles/example.html
library(drjacoby); check_drjacoby_loaded()

# set random seed
set.seed(1)
# define true parameter values
# mu_true <- 3; sigma_true <- 2
# draw example data
# data_list <- list(x = rnorm(10, mean = 3, sd = 2))

# df_params <- define_params(name = "mu", min = -10, max = 10,
#                            name = "sigma", min = 0, max = Inf)

# define log-likelihood function
r_loglike <- function(params, data, misc) {
  # extract parameter values
  mu <- params["mu"]
  sigma <- params["sigma"]
  # calculate log-probability of data
  ret <- sum(dnorm(data$x, mean = mu, sd = sigma, log = TRUE))
  # return
  return(ret)
}

# define log-prior function
r_logprior <- function(params, misc) {
  # extract parameter values
  mu <- params["mu"]; sigma <- params["sigma"]
  # calculate log-prior
  ret <- dunif(mu, min = -10, max = 10, log = TRUE) +
    dlnorm(sigma, meanlog = 0, sdlog = 1.0, log = TRUE)
  # return
  return(ret)
}

# run MCMC
drjacob_output_mcmc <- run_mcmc(
                 data = list(x = rnorm(10, mean = 3, sd = 2) ),
                 df_params = define_params(name = "mu", min = -10, max = 10,
                      name = "sigma", min = 0, max = Inf),
                 loglike = r_loglike,
                 logprior = r_logprior,
                 burnin = 1e3,
                 samples = 1e3,
                 pb_markdown = TRUE)

plot_trace(drjacob_output_mcmc, show = "sigma", phase = "burnin")

# output as matrix
xx = fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_fit_params,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr,
  flag_reshape=F)

# function to calc likelihood
fcn_llh_joint_drjac <- function(params,data,misc) {
  # sum_data <- sum(data)
  names_fit_params_array <- names(params)
  l_params = c( params[setdiff(names_fit_params_array,
                               paste0("foi_init.",names(misc$list_cntr_spec_params)) )],
          foi_init=list(params[grep("foi",names(params),value = T)]) )
  names(l_params$foi_init) <- names(misc$list_cntr_spec_params)
  l_params$foi_init = as.list(l_params$foi_init)
  # print(l_params$foi_init)
  # if (F) {
  # CALC
  x_out = fcn_calc_joint_params_all_groups(
    joint_params=misc$joint_params,
    fit_params=l_params,
    list_cntr_spec_params=misc$list_cntr_spec_params,
    list_ets_all_cntrs=misc$list_ets_all_cntrs,
    flag_reshape=F)
  
  sum(unlist(lapply(names(x_out), function(x_n) x_out[[x_n]]$LLH)))
  # }
}

# test
fcn_llh_joint_drjac(params = unlist(l_mcmc_loop$priors$means),
                    data = NA,
          misc = list("list_cntr_spec_params"=l_cntr_spec_params,
                      "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
                      "joint_params"=joint_CoB_UK_params))

# priors
# probability calc from prior
fcn_prior_llh_drjac <- function(params, misc) {
  sum(log(misc$llh_function(prop_par=params,
                            prior_means=unlist(misc$priors$means),
                            prior_SD=misc$priors$SD,
                            param_up_lims=misc$priors$param_upper_lims)))
}

# test
fcn_prior_llh_drjac(params = unlist(l_mcmc_loop$priors$means),
                    misc = list(llh_function=calc_prior_prob,
                                priors=l_mcmc_loop$priors) )

# calc_prior_prob(prop_par=l_int_mcmc$proposedx, 
#                 prior_means=unlist(list_mcmc_params$priors$means), 
#                 prior_SD=list_mcmc_params$priors$SD,
#                 param_up_lims=list_mcmc_params$priors$param_upper_lims)

# 
# list(x=unlist(lapply(names(l_cntr_spec_params), 
#                      function(x) c(as.matrix(l_data$l_ets_plot_multi_cntr[[x]]$matr_ets[,-(1:2)])) )))

df_params_min_max <- data.frame(name=names(unlist(l_mcmc_loop$priors$means)),
                                min=c(p_F=0, sigma_F=0,slowprogr_baseval=0,
                                      slow_progr_expdep=0,k_recov=0, 
                                      foi_init.India=0,foi_init.Pakistan=0,
                                      foi_init.Bangladesh=0,foi_init.Sub_Saharan_Africa=0),
                                max=c(p_F=Inf, sigma_F=Inf,slowprogr_baseval=Inf,
                                      slow_progr_expdep=Inf,k_recov=Inf,
                                      foi_init.India=Inf,foi_init.Pakistan=Inf,
                                      foi_init.Bangladesh=Inf,foi_init.Sub_Saharan_Africa=Inf))
rownames(df_params_min_max) <- c()

out_drjacob <- run_mcmc(
  data = list(x=1),
  df_params = df_params_min_max,
  loglike = fcn_llh_joint_drjac,
  logprior = fcn_prior_llh_drjac,
  burnin = 10,
  samples = 100,
  pb_markdown = TRUE,
  misc = list("llh_function"=calc_prior_prob,
              "priors"=l_mcmc_loop$priors,
              "list_cntr_spec_params"=l_cntr_spec_params,
              "list_ets_all_cntrs"=l_data$l_ets_plot_multi_cntr,
              "joint_params"=joint_CoB_UK_params) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# 2016-18 prevalences

lapply(c(2011,2021), function(flag_ons)
lapply(names(l_cntr_spec_params), function(x)
left_join(l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
  filter(year %in% as.numeric(ifelse.zoo(flag_ons==2011,2009:2011,2016:2018))) %>%
  group_by(year,age) %>%
  summarise(value=sum(value)) %>%
  mutate(age_num=as.numeric(age)) %>%
    rename(case=value),
l_data$l_ONS_data[[ifelse(flag_ons==2011,"ons_2021_ethn_age_ROB","ons_2021_ethn_age_ROB")]] %>%
  filter(Ethnicity %in% gsub("_","-",x) & grepl("foreign",ROB)) %>%
  mutate(age_num=as.numeric(agegroup)) %>%
  rename(pop=value) ) %>%
  mutate(rate=100*case/pop) ) ) %>%
  bind_rows() %>%
ggplot(aes(x=age,y=rate,group=year,color=year)) + facet_wrap(~Ethnicity) +
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("% of popul") + 
  ggtitle( paste0("2009-2011/2016-2018",
                 " case numbers per 2011/2021 census popul") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","prevalence_forborn_2011_2021_census.png") %>%
  ggsave(width=33,height=22,units="cm")

# normalise by inflows
lapply(c(1,3,5,10,15), function(n_yr_lag) 
  lapply(names(l_cntr_spec_params), function(x)
left_join(
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% rename(year_ets=year) %>%
    mutate(age_num=as.numeric(age)),
  data.frame(sapply(seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
           function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
            mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
      pivot_longer(!year,names_to = "age_num") %>% 
      mutate(age_num=as.numeric(gsub("X","",age_num)),
             year_ets=year+n_yr_lag) %>%
      rename(year_imm_data=year,n_imm=value) ) %>%
  mutate(Ethnicity=x,rate=value/n_imm,lag_yrs=n_yr_lag) ) ) %>% 
  bind_rows() %>% # filter(age_num<=9) %>%
ggplot(aes(x=age,y=rate,group=year_ets,color=year_ets)) + 
  facet_grid(lag_yrs~Ethnicity) + # scales = "free_y"
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("cases / imm inflow") + 
  geom_hline(yintercept = c(1/100,1/10,1),color="red",linewidth=1/2,alpha=1/2) +
  scale_x_discrete(breaks=show_every_nth(n=2)) + scale_y_log10() +
  ggtitle( paste0("2006-2018 case numbers per immigrant inflow N yrs ago") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme

# ETS cases
lapply(names(l_cntr_spec_params), function(x) 
  l_data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
    group_by(year,age) %>%
    summarise(value=sum(value)) %>%
    complete(age) %>% 
    mutate(Ethnicity=x) ) %>%
  bind_rows() %>%
  group_by(Ethnicity,year) %>%
  mutate(prop=value/sum(value,na.rm=T)) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# cases") + 
  scale_y_log10() + #scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 case numbers (foreign_born)") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","foreign_born_case_numbers.png") %>%
  ggsave(width=33,height=25,units="cm")

# PLOT
lapply(names(l_cntr_spec_params), function(x) 
data.frame(sapply(
  seq(1,ncol(l_cntr_spec_params[[x]]$m_inflow_total_volumes),by=2), 
        function(i) rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes[,i:(i+1)]))) %>% 
  mutate(year=1975:2025) %>% # filter(year %in% 1996:2018) %>%
  pivot_longer(!year,names_to="age_num") %>%
  mutate(age_num=as.numeric(gsub("X","",age_num)),
         age=unique(l_data$l_ets_plot_multi_cntr$India$df_ets_plot$age)[age_num],
         Ethnicity=x) ) %>%
  bind_rows() %>%
  filter(year %in% 1991:2018 & year %% 3 == 2) %>%
ggplot(aes(x=age,y=value,group=year,color=year)) + 
  facet_wrap(~Ethnicity,scales="free_y") + # 
  geom_line() + geom_point(shape=21) +
  xlab("") + ylab("# immigrants") + 
  scale_y_log10() + # scale_x_discrete(breaks=show_every_nth(n=2)) + # 
  ggtitle( paste0("2006-2018 immigration") ) +
  theme_bw() + joint_CoB_UK_params$standard_theme
# save
paste0("output/ETS_plots/","immigr_inflows_byage_2006_2018.png") %>%
  ggsave(width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# mcmc diagnost with coda
# install.packages("coda"); library(coda)

mcmcTrace <- mcmc(df_mcmc_params %>% select(l_mcmc_loop$fit_col_names))
summary(mcmcTrace)
1 - rejectionRate(mcmcTrace)

effectiveSize(mcmcTrace)
# plot(mcmcTrace)

# all iters (incl rejected)
if (F) {
df_mcmc_params %>% 
    select(contains(l_mcmc_loop$fit_col_names)) %>%
    rownames_to_column(var="it") %>% 
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    # filter(it>1500) %>%
ggplot(aes(x=it,y=value,group=1)) + facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_trace.png") %>%
    ggsave(width=33,height=16,units="cm")
}

# geom_hline(data=data.frame(name=rep(l_mcmc_loop$fit_col_names,1),
#         value=with(l_mcmc_loop$priors,c(param_lower_lims))) %>% # ,param_upper_lims
#         filter(!is.infinite(value)),aes(yintercept=value),color="red") +

if (F) {
  # steps when mcmc moves
  df_mcmc_params %>% # filter(ACCEPT) %>%
    select(l_mcmc_loop$fit_col_names) %>%
    rownames_to_column(var = "it") %>%
    mutate(it=as.numeric(it)) %>%
    pivot_longer(!it) %>%
    group_by(name) %>%
    mutate(diff_val=value-lag(value),
           diff_val_prop=diff_val/lag(value)) %>%
  ggplot(aes(x=it,y=diff_val_prop,group=1)) + 
    facet_wrap(~name,scales = "free_y") +
    geom_line(alpha=1/2) + 
    ylab("") + theme_bw()
  # save
  paste0(l_mcmc_loop$folder_path,
         l_mcmc_loop$param_subfolder,"/mcmc_diagn_parvalfractchange.png") %>%
    ggsave(width=33,height=16,units="cm")
}
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot(mcmcTrace)
mcmcTraceBurned <- burnAndThin(mcmcTrace, burn =250)
autocorr.plot(mcmcTraceBurned)

plotEssBurn(mcmcTrace)


# adaptive MCMC
l_adapt <- list()
l_adapt$scaling = 1
l_adapt$scaling_max=10
l_adapt$n_accept=0; l_adapt$accept_rate=0
l_adapt$threshold=0.2
l_adapt$it_ct=0
l_adapt$length=1e5
l_adapt$thinning_const=l_adapt$length/100
l_adapt$thin=l_adapt$length/l_adapt$thinning_const
l_adapt$offset_const=l_adapt$threshold*2.5
l_adapt$exp_base=1-1/l_adapt$thinning_const

for (i in 1:l_adapt$length) {
  if (runif(1,min = 0,max = 1)>(1-l_adapt$threshold)) {
    l_adapt$n_accept=l_adapt$n_accept+1 }
  # thinning
  if( (i %% l_adapt$thin)==0){
    l_adapt$it=i/l_adapt$thin
    l_adapt$it_ct=l_adapt$it_ct+1
    # psav[it,]=p_curr
    # adaptive MCMC
    if(i>l_adapt$thin*2){
      # covariance_matrix=cov(psav[1:it,])
      l_adapt$accept_rate <- l_adapt$n_accept/i
      l_adapt$offset[l_adapt$it_ct] = l_adapt$accept_rate-l_adapt$offset_const
      # l_adapt$scaling = exp( log(l_adapt$scaling) + (0.9999)^(i)*(acceptance/(i)-0.234))
      l_adapt$scaling = l_adapt$scaling*exp( (l_adapt$exp_base^i)*l_adapt$offset[l_adapt$it_ct] )
      l_adapt$scaling = min(l_adapt$scaling, l_adapt$scaling_max)
      l_adapt$scaling_vect[l_adapt$it_ct] = l_adapt$scaling
    }
  }
}

plot(l_adapt$scaling_vect[1:(l_adapt$thinning_const/10)],ylim=c(0,1),cex=1/3,type="b")
abline(h=c(0,1),col="red")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# truncated distrib in mcmc

m_prop_distr <- matrix(NA,ncol = length(unlist(l_mcmc_loop$priors$means)),nrow = 1e3)

for (k_t in 1:nrow(m_prop_distr)) {
  tic(); m_prop_distr[k_t,] <- fcn_prop_distrib_covar(list_mcmc_loop = l_mcmc_loop,list_int_mcmc=l_int_mcmc); toc()
  print(k_t)
}

colnames(m_prop_distr) <- names(unlist(l_mcmc_loop$priors$means))
# k_recov
hist(m_prop_distr[,"k_recov"],breaks = 20)
hist(df_mcmc_params$k_recov,breaks = 20)
#
hist(m_prop_distr[,"slowprogr_baseval"],breaks=20)
hist(df_mcmc_params$slowprogr_baseval,breaks = 20)
