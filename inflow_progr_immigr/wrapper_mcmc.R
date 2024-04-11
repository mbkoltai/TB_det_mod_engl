# MCMC

# fitting parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/model_data_comp/mcmc/")
# select ethnic group
sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[2]

# load functions
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R") 
# ets_input
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality calculation
source("inflow_progr_immigr/functions/mortality_calc.R")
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
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=2020-1950,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=60/2.5,slow_progr_expdep=3/10,
                         m_CoB_agestruct=matr_CoB_agestruct,
                         m_CoB_deaths_by_age=matr_CoB_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
source("inflow_progr_immigr/functions/construc_param_list.R")
# INCLUDE forcing functions in `params` list
source("inflow_progr_immigr/functions/params_forcing_functions.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")

# COUNTRY of ORIGIN POPUL model
source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")
# check pop dyn
CoB_pop_dyn %>% as.data.frame() %>%
  mutate(t=cntr_orig_params$sim_start_yr:cntr_orig_params$sim_end_yr) %>% pivot_longer(!t) %>%
  mutate(agegr=as.numeric(gsub("V","",name))) %>%
ggplot(aes(x=t,y=value/1e6)) + 
  geom_line() + facet_wrap(~agegr) + 
  xlab("") + ylab("million ppl") +
  theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SOLVE EQUATIONS for population dynamics IN THE UK

# create matrix
m_pop_dyn_dom <- matrix(0,ncol=joint_CoB_UK_params$n_dim,
                        nrow=joint_CoB_UK_params$max_t+1)
# RUN (~0.2s)
tic()
for (n_t in 2:nrow(m_pop_dyn_dom)) {
  m_pop_dyn_dom[n_t,] <- m_pop_dyn_dom[n_t-1,] +
    deriv_pop_linear_age_timefromimmigr(time=n_t,
                                        state_vars=m_pop_dyn_dom[n_t-1,],
                                        parms=joint_CoB_UK_params) }
toc()
# adjust init values
flag_initcond_adj=T
source("inflow_progr_immigr/functions/corr_init_val.R")
# init conditions:
round(m_pop_dyn_dom[1,1:joint_CoB_UK_params$n_age],1)

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=m_pop_dyn_dom,
                            pop_dom_pars=joint_CoB_UK_params,age_max=90)
# PLOT (aggregate ONLY by age, not time since immigr)
source("inflow_progr_immigr/functions/dom_pop_dyn_plots.R")
# plot of dynamics (from 1975)
pp_dom_pop_dyn
# age distrib only in 2011 and 2021
pp_dom_pop_distr

# prevalence at starting point of immigration (in CoB)
sel_plot_var=c("stat","dyn")[2]; k_var="Ls"
val_abline=20
source("inflow_progr_immigr/functions/CoB_prevalence_plot.R")
p_dyn

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step <- 1/2
t_max <- with(cntr_orig_params,
    length(sim_start_yr:sim_end_yr) )*(1/joint_CoB_UK_params$time_step)
joint_dde_sol <- matrix(0,ncol=joint_CoB_UK_params$n_age*4+
                          joint_CoB_UK_params$n_dim*2,nrow=t_max)
# init cond (assuming no latents in the UK at t=0 (in 1975) )
for (k in 1:(1/joint_CoB_UK_params$time_step) ) {
  # susceptibles
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  # infections
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age)+3*joint_CoB_UK_params$n_age] <- 1e3 
}

# RUN SIMULATION
tic()
# source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
joint_dde_sol <- run_joint_model(t_min=1+(1/joint_CoB_UK_params$time_step),
                                 t_max_val=t_max,
                                 joint_params=joint_CoB_UK_params,
                                 orig_cntr_params=cntr_orig_params,
                                 df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
                                 contact_matr=cont_matr)
toc()

# create dataframe of incident cases
# source("inflow_progr_immigr/functions/create_incid_df.R")
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output = joint_dde_sol,
                        joint_params=joint_CoB_UK_params,
                        CoB_params=cntr_orig_params)

# shape ETS data
source("inflow_progr_immigr/functions/shape_ets_data.R")

# plot single model run vs ETS
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep","foi_init")
log_flag=F; sel_plot_var=c("t_since","age")[2]
source("inflow_progr_immigr/functions/plot_incid_age_tfrom_imm_ETS.R")
p_model_data

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN MCMC
# MCMC chain length
niter=2e3
# dataframe for results
df_mcmc_params=data.frame(matrix(NA,nrow=niter,
  ncol=length(c(fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(df_mcmc_params) <- c(fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,] <- c(p_F=cntr_orig_params$p_F,
  sigma_F=cntr_orig_params$sigma_F,
  sigma_S_baseval=cntr_orig_params$sigma_S_baseval,
  slow_progr_expdep=cntr_orig_params$slow_progr_expdep,
  foi_init=cntr_orig_params$foi_init,
  LLH=NA,post_LLH=NA,ACCEPT=NA)
class(df_mcmc_params$ACCEPT)="logical"; df_mcmc_params$ACCEPT[1]=T

# create new parameter vector as don't want to change default ones
all_params_mcmc <- cntr_orig_params
# upper limits of parameters
prior_vals = unlist(c(tail(df_mcmc_params %>% filter(ACCEPT),1)[fit_params])) 
param_upper_lims = prior_vals; param_upper_lims["p_F"]=1
param_upper_lims["slow_progr_expdep"]=1; param_upper_lims["foi_init"]=2
source("inflow_progr_immigr/functions/calc_prior_prob.R")
# standard deviations of the proposal distribution
prop_dist_SD_vector = (cntr_orig_params[fit_params] %>% unlist %>% log %>% abs)/30
# !!!!!!!!!!!!!!!!!!!!!
# RUN MCMC
tic(); source("inflow_progr_immigr/functions/run_mcmc_loop.R"); toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# mean of accepted params
acc_params_signif = signif(colMeans(
  (df_mcmc_params %>% filter(ACCEPT & 
      post_LLH>1.1*max(df_mcmc_params$post_LLH[df_mcmc_params$ACCEPT])))[,fit_params]),digits=2)
param_subfolder = paste0(paste0(fit_params,"",acc_params_signif),collapse=",")

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b") # ,ylim = c(-1e4,-7e3)
logLLH_cutoff=1.1
# histograms of parameters (what logLLH cutoff?)
df_mcmc_params %>% 
  filter(ACCEPT & post_LLH>logLLH_cutoff*max(df_mcmc_params$post_LLH[df_mcmc_params$ACCEPT]) ) %>% 
  # rownames_to_column() %>% 
  select(!c(LLH,post_LLH,ACCEPT)) %>%
  mutate(`1/σ_S`=1/sigma_S_baseval,
         `1/σ_F`=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(sigma_S_baseval,sigma_F)) %>%
  pivot_longer(!n_it) %>%
ggplot() + facet_wrap(~name,scales="free_x") +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  geom_vline(data=df_mcmc_params[1,fit_params] %>% 
      mutate(n=1,`1/σ_S`=1/sigma_S_baseval,`1/σ_F`=1/sigma_F) %>% 
        select(!contains("sigma"))%>% pivot_longer(!n), aes(xintercept=value,color="prior")) +
  scale_color_manual(values = c("prior" = "blue")) + labs(color="") +
  xlab("") + theme_bw() + standard_theme # scale_x_log10() + 
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/param_histograms.png"),
         width=33,height=16,units="cm") }

# caterpillar plot
df_mcmc_params %>% rownames_to_column(var="n_it") %>% 
  mutate(n_it=as.numeric(n_it)) %>%
  filter(post_LLH>logLLH_cutoff*max(df_mcmc_params$post_LLH)) %>%
  # filter(ACCEPT) %>%
  pivot_longer(!c(n_it,LLH,ACCEPT)) %>% # post_LLH,
ggplot(aes(x=n_it,y=value,group=1)) + facet_wrap(~name,scales="free_y") +
  geom_line(linewidth=1/3) + geom_point(aes(color=ACCEPT,size=ACCEPT),alpha=3/4) +
  scale_color_manual(values=c(NA,"red")) + scale_size_manual(values=c(0,1)) +
  ggtitle(label=sel_eth_group) + 
  labs(caption=paste0(paste0(fit_params,"=",acc_params_signif),collapse=",")) +
  theme_bw() + standard_theme # + theme(axis.text.x = element_text(size=4))
# scale_y_log10() + 
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/param_traces.png"),
         width=33,height=16,units="cm") }

# correlations? scatter plots
pairs.panels(
  (df_mcmc_params %>% filter(ACCEPT))[-(1:50),fit_params], 
             method = "pearson", # correlation method
             hist.col = "#00AFBB",
             density = TRUE,  # show density plots
             ellipses = TRUE) # show correlation ellipses


# corr?
# plot((bind_rows(df_mcmc_params) %>% unique())$sigma_S_baseval,
#       (bind_rows(df_mcmc_params) %>% unique())$slow_progr_expdep)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot trajectories

# rerun with given parameters
df_mcmc_params %>% rownames_to_column() %>% filter(ACCEPT)
# fill in parameters
list_incid_age_tfrom_imm=list()
for (n_sel_row in 1:nrow(df_mcmc_params %>% 
               filter(ACCEPT & post_LLH>logLLH_cutoff*max(df_mcmc_params$post_LLH)) ) ) {
all_params_mcmc[fit_params] <- unlist((df_mcmc_params %>%
      filter(ACCEPT & post_LLH>logLLH_cutoff*max(df_mcmc_params$post_LLH)))[n_sel_row,fit_params])
# regenerate slow progr rates
all_params_mcmc$sigma_S = fcn_sigmaS_vals(baseval=all_params_mcmc$sigma_S_baseval,
                                          slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
                                          n_age=all_params_mcmc$n_age,
                                          slow_progr_age=all_params_mcmc$slow_progr_age)
### ### ### ### ### ### ### 
# scale down if sigma_S too big
if (max(all_params_mcmc$sigma_S)>1/2) {
  message("RESCALE!")
  all_params_mcmc$sigma_S_baseval = all_params_mcmc$sigma_S_baseval*(0.5/max(all_params_mcmc$sigma_S))
  all_params_mcmc$sigma_S = fcn_sigmaS_vals(baseval=all_params_mcmc$sigma_S_baseval,
                                            slow_progr_expdep=all_params_mcmc$slow_progr_expdep,
                                            n_age=all_params_mcmc$n_age,
                                            slow_progr_age=all_params_mcmc$slow_progr_age) }
diag(joint_CoB_UK_params$K_progr_slow)=(-rep(all_params_mcmc$sigma_S,
                                             joint_CoB_UK_params$max_t/all_params_mcmc$d_age))
diag(joint_CoB_UK_params$K_progr_fast)=(-rep(all_params_mcmc$sigma_F,
                                             joint_CoB_UK_params$n_dim))
### ### ### ### ### ### ### 
tic(); joint_dde_sol <- run_joint_model(t_min=1+(1/joint_CoB_UK_params$time_step),
                                 t_max_val=t_max,
                                 joint_params=joint_CoB_UK_params,
                                 orig_cntr_params=all_params_mcmc,
                                 df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
                                 contact_matr=cont_matr); toc()
# check that there are no NaNs
all(!is.nan(joint_dde_sol))
# create dataframe of incident cases from `joint_dde_sol`
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output = joint_dde_sol,
      joint_params = joint_CoB_UK_params,CoB_params=all_params_mcmc  )
message(paste0("#### ",n_sel_row,"th iter ####"))
list_incid_age_tfrom_imm[[n_sel_row]] = incid_age_tfrom_imm
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by time-since-entry (only)
log_flag=F
p_post_sample_t_since_imm <- bind_rows(
  # model
  lapply(1:length(list_incid_age_tfrom_imm), function(x)
      list_incid_age_tfrom_imm[[x]] %>% mutate(iter=x) ) %>% 
    bind_rows() %>% # incid_age_tfrom_imm
    group_by(n_t_5yr,year,iter) %>%
    summarise(value=sum(value),type="model"),
  # data
  df_ets_plot %>% group_by(n_t_5yr,year) %>%
            summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% c(2006:2018)) %>%
ggplot(aes(x=n_t_5yr,y=value,color=type,group=iter)) +
  facet_wrap(~year,scales = "free_y") + # 
  geom_line(aes(linewidth=type),alpha=1/2) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(0,1/10)) + 
  scale_size_manual(values=c(2,0)) +
  scale_color_manual(values=c("red","black")) +
  xlab("yrs since entry") + ylab("n cases") + 
  ggtitle(label=sel_eth_group) + labs(color="",linewidth="",size="",caption=param_subfolder) +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9))
#
if (log_flag) { p_post_sample_t_since_imm <- p_post_sample_t_since_imm + scale_y_log10 }
p_post_sample_t_since_imm
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,
                "/annualcases_by_tsinceimm",ifelse(log_flag,"_log",""),".png"),
         width=44,height=22,units="cm")
}

# PLOT BY AGE
log_flag=F
p_post_sample_age <- bind_rows(
  lapply(1:length(list_incid_age_tfrom_imm), function(x)
    list_incid_age_tfrom_imm[[x]] %>% mutate(iter=x) ) %>% 
    bind_rows() %>% # incid_age_tfrom_imm %>%
    group_by(age,year,iter) %>%
    summarise(value=sum(value),type="model"),
  df_ets_plot %>% group_by(age,year) %>%
    summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% c(2006:2018)) %>% 
ggplot(aes(x=age,y=value,color=type,group=interaction(type,iter))) + facet_wrap(~year) +
  geom_line(aes(linewidth=type),alpha=1/3) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(1/10,1/5)) + scale_size_manual(values=c(2,0)) +  
  scale_color_manual(values=c("red","black")) + 
  xlab("") + ylab("n cases") + 
  labs(color="",linewidth="",size="",caption=paste0(paste0(fit_params,"=",
      acc_params_signif),collapse=",")) + ggtitle(label="",subtitle=sel_eth_group) + 
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10))
if (log_flag) { p_post_sample_age <- p_post_sample_age + scale_y_log10 }
p_post_sample_age
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/annualcases_by_age.png"),
         width=44,height=22,units="cm")
}

# look into indiv simuls
# order of variables in CoB: c("S","L_s","L_f","I")
xx = t(lapply(1:140, function(x) colMeans(joint_dde_sol[(x-1)*2+(1:2),1:144]) ) %>% 
         bind_cols()); rownames(xx)=c()
# 
data.frame(time=cntr_orig_params$sim_start_yr+(1:nrow(joint_dde_sol))/2,
           (xx[,(1:36)+1*cntr_orig_params$n_age])/CoB_pop_dyn) %>% # 
  pivot_longer(!time) %>% mutate(age=as.numeric(gsub("X","",name))) %>%
  filter(time>1975) %>%
ggplot() + geom_line(aes(x=time,y=value*100)) + 
  facet_wrap(~age,scales="free_y") + # ,group=name,color=age
  ylab("% pop") + theme_bw() + standard_theme
  

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# sigma S is defined by 
# cntr_orig_params$sigma_S <- rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
# cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
#   cntr_orig_params, sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )
#
# RUN SIMULATION
# tic()
# source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
# toc()

# extract datapoints -> matrix of domestic latents
# row_inds <- seq.default(
#     (min(xx_ets$year)-cntr_orig_params$sim_start_yr)/joint_CoB_UK_params$time_step,
#     (max(xx_ets$year)-cntr_orig_params$sim_start_yr+1/2)/joint_CoB_UK_params$time_step,by=1)

# mean of half years
# tic()
# matr_model <- fnc_reshape_modeloutput_matrix(
#                 model_output=joint_dde_sol,
#                 param_list=list(n_dim=joint_CoB_UK_params$n_dim,
#                                 n_age=joint_CoB_UK_params$n_age,
#                                 sigma_S=cntr_orig_params$sigma_S,
#                                 sigma_F=cntr_orig_params$sigma_F))
# toc()
# structure of matrix is: 
# rows 1->10: 1st year (2006), time since entry groups 1->10, 
# next ten rows: 2nd year, rows: time since entry
#