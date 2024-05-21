# MCMC

# fitting parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/mcmc/")
# select ethnic group
sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[3]

# load functions
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R") 
# ets_input
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# mortality calculation
source("inflow_progr_immigr/functions/mortality_calc.R")
death_rate_per_yr <- fcn_load_mort_rates(sel_eth = sel_eth_group,
  file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
  folder_path_surv_rates="data/mortality/")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("inflow_progr_immigr/functions/load_immigr_data.R")
# plot
if (F) {
flag_imm_plot="data"
source("inflow_progr_immigr/functions/plot_immigr_sources.R",print.eval=T)
  }
# ggsave(paste0(folder_path,sel_eth_group,"/all_immigr.png"), width=44,height=22,units="cm")

# system dimensions
max_agelim <- 90; age_resol <- 2.5
# immigr/emigr data (`immigr_agedistrib_aggr`) are in coarser age brackets
# than our model age resol, we need to repeat these input values
age_rep_struct <- c(6,rep(4,6),6)
# fast latent -> disease progression rate coeff (per year)
# sigma_F_val <- 1/5
# years after immigration during which there is fast emigration
val_fast_emigr_dur <- 5

LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
joint_CoB_UK_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=2020-1950,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=NA,
                         slow_progr_expdep=0.08,
                         m_CoB_agestruct=matr_CoB_agestruct,
                         m_CoB_deaths_by_age=matr_CoB_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],
                         foi_init=1/15, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
source("inflow_progr_immigr/functions/construc_param_list.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")
# INCLUDE forcing functions in `params` list
# scale up to account for immigr from other countries?
flag_imm_scaling=F; scale_start_yr=ifelse(flag_imm_scaling,2000,NA)
source("inflow_progr_immigr/functions/params_forcing_functions.R")
### PLOT total immigr trend
if (F) {
flag_imm_plot="sim"
source("inflow_progr_immigr/functions/plot_immigr_sources.R",print.eval=T)
# save
paste0(folder_path,sel_eth_group,"/tot_immigr_trend_data_sim",
       ifelse(flag_imm_scaling,paste0("_scalingfrom",scale_start_yr),"_noinflowscale"),".png") %>% 
  ggsave(width=44,height=22,units="cm")
}
# COUNTRY of ORIGIN POPUL model
source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")
if (F) { 
log_flag=F; source("inflow_progr_immigr/functions/plot_CoB_pop_dyn.R",print.eval=T)
paste0(folder_path,sel_eth_group,"/CoB_pop_dyn.png")  %>%
  ggsave(width=44,height=22,units="cm") }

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
flag_initcond_adj=F
if (flag_initcond_adj) {
source("inflow_progr_immigr/functions/corr_init_val.R")
# init conditions: round(m_pop_dyn_dom[1,1:joint_CoB_UK_params$n_age],1)
png(paste0(folder_path,sel_eth_group,"/init_cond_corr.png"), 
    width=33,height=22,units="cm",res=150)
}

# dataframe for whole pop dynamics
pop_age_tfrom_imm <- fcn_wrangle_popdyn_to_df(pop_dyn_matr=m_pop_dyn_dom,
                            pop_dom_pars=joint_CoB_UK_params,
                            age_max=max_agelim)
# source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)

# PLOT (aggregate ONLY by age, not time since immigr)
# age distrib in 2011 and 2021
if (F){
source("inflow_progr_immigr/functions/plot_dom_pop_distr_2011_2021.R",print.eval=T)
# save
paste0(folder_path,sel_eth_group,"/pop_distrib_simul_ONS_2011_2021",
         ifelse(flag_initcond_adj,"_initcondCORR","_NOinitcond"),
         ifelse(flag_imm_scaling,paste0("_inflowscale",scale_start_yr),""),".png") %>% 
    ggsave(width=44,height=22,units="cm")
}
# plot of popul dynamics in UK (from 1975)
if (F){
source("inflow_progr_immigr/functions/plot_dom_pop_dyn.R",print.eval=T)
} 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step=1; n_init_inf=1e3

# RUN single SIMULATION
diag(joint_CoB_UK_params$K_progr_slow) = (-rep(cntr_orig_params$sigma_S,
                                               joint_CoB_UK_params$max_t/cntr_orig_params$d_age))
diag(joint_CoB_UK_params$K_progr_fast) = (-rep(cntr_orig_params$sigma_F,joint_CoB_UK_params$n_dim))
tic()
list_joint_sol <- run_joint_ode_dde_model(l_pop_params=list(
  t_step=1, # joint_CoB_UK_params$time_step
  n_dim=joint_CoB_UK_params$n_dim,
  d_age=cntr_orig_params$d_age,
  n_age=cntr_orig_params$n_age,
  p_F=cntr_orig_params$p_F,
  sigma_S=cntr_orig_params$sigma_S,
  sigma_F=cntr_orig_params$sigma_F,
  k_recov=cntr_orig_params$k_recov,
  k_TB_death=cntr_orig_params$k_TB_death,
  sim_start_yr=cntr_orig_params$sim_start_yr,
  sim_end_yr=cntr_orig_params$sim_end_yr,
  m_CoB_deaths_by_age=cntr_orig_params$m_CoB_deaths_by_age,
  data_start_year=joint_CoB_UK_params$data_start_year,
  n_switch_yr=cntr_orig_params$n_switch_yr,
  foi_init=cntr_orig_params$foi_init,
  vect_foi=cntr_orig_params$vect_foi,
  death_rate_1950=cntr_orig_params$death_rate_1950,
  birth_rate_pre1950=cntr_orig_params$birth_rate_pre1950,
  ann_births=cntr_orig_params$ann_births,
  K_progr_slow=joint_CoB_UK_params$K_progr_slow,
  K_progr_fast=joint_CoB_UK_params$K_progr_fast,
  K_age=joint_CoB_UK_params$K_age,
  K_emigr=joint_CoB_UK_params$K_emigr,
  K_death=joint_CoB_UK_params$K_death,
  m_inflow_total_volumes=joint_CoB_UK_params$m_inflow_total_volumes,
  CoB_init_cond=CoB_pop_dyn[nrow(CoB_pop_dyn)-
                      with(cntr_orig_params,sim_end_yr-sim_start_yr),], 
  contact_matr = cont_matr, n_init_infect=1e3) )
m_joint_sol <- list_joint_sol[["df_dom"]]
toc()

# prevalence (in CoB) in 1975 or its dynamics
if (F) {
  k_plot_type=2; k_var=2
fcn_CoB_prevalence_plot(joint_sol=list_joint_sol$ode_sol[,-1],
                        plot_type=c("stat","dyn")[k_plot_type],
                        joint_params=joint_CoB_UK_params, cob_params=cntr_orig_params,
                        cob_matr_pop_dyn = CoB_pop_dyn,
                        val_abline=20, var_name=c("Ls","Lf","I")[k_var],
                        sel_eth=sel_eth_group,plot_theme=standard_theme)
  # save
  paste0(folder_path,sel_eth_group,"/prevalence_",c("stat","dyn")[k_plot_type],"_",
         c("Ls","Lf","I")[k_var],".png") %>% 
    ggsave(width=44,height=22,units="cm")
}

# create dataframe of incident cases
# source("inflow_progr_immigr/functions/create_incid_df.R")
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=m_joint_sol,
                              joint_params=joint_CoB_UK_params,
                              CoB_params=cntr_orig_params,
                              age_res=age_resol, age_upp_lim=max_agelim)
# shape ETS data
l_ets_plot = fcn_df_ETS_plot(ETS_tsince_aggr = ETS_time_since_entry_aggr,
                              sel_eth = sel_eth_group,
                              age_levels = levels(incid_age_tfrom_imm$age),
                              cob_params = cntr_orig_params,
                              joint_params = joint_CoB_UK_params)

# plot single model run vs ETS
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
                "foi_init","foi_exp_last_yrs")
cntr_orig_params$foi_exp_last_yrs=1

# PLOT
if (F) {
fcn_plot_incid_model_ETS_tsince_age(df_incid=incid_age_tfrom_imm,
                                    df_ets=l_ets_plot$df_ets_plot,
                                    log_flag_val=F, var_plot=c("t_since","age")[1],
                                    cob_params=cntr_orig_params,
                                    fit_param_names=fit_params,
                                    stand_theme=standard_theme)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# RUN MCMC
# MCMC chain length
niter=4e4
# dataframe for results
all_params_mcmc <- cntr_orig_params
df_mcmc_params=data.frame(matrix(NA,nrow=niter,
  ncol=length(c(fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(df_mcmc_params) <- c(fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,] <-   c( list(
  # NEW MANUAL
  c(p_F=0.28, # cntr_orig_params$p_F
    sigma_F=1/3, # cntr_orig_params$sigma_F
    sigma_S_baseval=1/120, # cntr_orig_params$sigma_S_baseval
    slow_progr_expdep=0.08, # cntr_orig_params$slow_progr_expdep
    foi_init=0.1, # 
    foi_exp_last_yrs=cntr_orig_params$foi_exp_last_yrs), 
  # PREVIOUS values
  unlist(all_params_mcmc[fit_params]))[[2]],
  LLH=NA,post_LLH=NA,ACCEPT=NA)
class(df_mcmc_params$ACCEPT)="logical"; df_mcmc_params$ACCEPT[1]=T

# upper limits of parameters
prior_vals=list()
# mean values for priors
prior_vals$means = unlist(c(tail(df_mcmc_params %>% filter(ACCEPT),1)[fit_params])) 
# SDs for priors (sampling on log scale)
prior_vals$SD=c("sigma_F"=1/2,"sigma_S_baseval"=1)
# upper limits for some parameters
param_upper_lims = prior_vals$means[c("p_F","slow_progr_expdep","foi_init","foi_exp_last_yrs")]
param_upper_lims["p_F"]=1; param_upper_lims["foi_init"]=1/2
param_upper_lims["slow_progr_expdep"]=1/5
param_upper_lims["foi_exp_last_yrs"]=1.2
source("inflow_progr_immigr/functions/calc_prior_prob.R")
# standard deviations of the proposal distribution
prop_dist_sd_val=35
prop_dist_SD_vector = (cntr_orig_params[fit_params] %>% unlist %>% log %>% abs)/prop_dist_sd_val
# SD of exponent to scale FoI in 2015:1019 
prop_dist_SD_vector["foi_exp_last_yrs"]=log(1.5)/10
# !!!!!!!!!!!!!!!!!!!!!
# RUN MCMC
tic(); source("inflow_progr_immigr/functions/run_mcmc_loop.R"); toc()

if (T) {
  write_csv(df_mcmc_params,
            file=paste0(folder_path,sel_eth_group,"/df_mcmc_params_",
                        paste0("nrow",nrow(df_mcmc_params),"_sd",prop_dist_sd_val,"_priors",
                               paste0(signif(prior_vals$means,digits=2),collapse="_")),
                        ifelse(flag_imm_scaling,paste0("inflowscale",scale_start_yr),
                               "noscaleinflow"),".csv") )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

if (F) {
df_mcmc_params <- read_csv(paste0("output/inflow_progr_immigr/mcmc/",sel_eth_group,
         "/df_mcmc_params_nrow20000_sd0.02_priors0.3_0.5_0.001_0.2_0.1_1.csv"))
}

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH") 
#  %>% filter(row_number()<100)
# select burn-in threshold
n_burn_in=round(0.55*sum(df_mcmc_params$ACCEPT,na.rm=T)); abline(v=n_burn_in,col="red")

# mean of accepted params
acc_params_signif = signif(colMeans(
  ((df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),])[,fit_params]),digits=2)
param_subfolder = paste(c(fit_params,ifelse(flag_imm_scaling,"inflowscale","noinflowscale")),
                        c(acc_params_signif,ifelse(flag_imm_scaling,scale_start_yr,"")),
                        sep="",collapse=",")
param_caption = paste(c(fit_params,"inflowscale"),"=",
                      c(acc_params_signif,scale_start_yr),sep="",collapse=",")

# histograms of parameters (what logLLH cutoff?)
source("inflow_progr_immigr/functions/plot_mcmc_posterior_histogr.R",print.eval=T)
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/param_histograms.png"),
         width=33,height=16,units="cm")
  }

# caterpillar plot
source("inflow_progr_immigr/functions/plot_mcmc_trace_caterpillar.R",print.eval=T)
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/param_traces.png"),
         width=33,height=16,units="cm")
  }

# correlations? scatter plots
# library(psych)
if (F) {
png(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/corr_plots.png"),
    width=33,height=22,units="cm",res=150) 
pairs.panels( (df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),fit_params], 
             method="pearson", # correlation method
             hist.col="lightgrey",cex.labels=1.5, # 
             density=TRUE,  # show density plots
             ellipses=TRUE,cex.cor=33,cex=1/2,alpha=1/3)
dev.off()
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot trajectories

# rerun with parameters from posterior
df_mcmc_params %>% rownames_to_column() %>% filter(ACCEPT)
# fill in parameters
sample_type=c("all","n_random")[2]; n_size=min(c(40,sum(df_mcmc_params$ACCEPT)-n_burn_in))
source("inflow_progr_immigr/functions/run_sample_from_posterior.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT by time-since-entry (only)
log_flag=T
source("inflow_progr_immigr/functions/plot_post_sample_t_since_imm.R",print.eval=T)
if (F) {
ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,
  "/annualcases_by_tsinceimm",ifelse(log_flag,"_log",""),".png"),
    width=44,height=22,units="cm")
  }

# PLOT BY AGE
log_flag=T
source("inflow_progr_immigr/functions/plot_post_sample_age.R",print.eval=T)
# p_post_sample_age
if (F) {
  ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,"/annualcases_by_age",
        ifelse(log_flag,"_log",""),".png"),width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# look into indiv simuls
# order of variables in CoB: c("S","L_s","L_f","I")
xx = t(lapply(1:140, function(x) colMeans(m_joint_sol[(x-1)*2+(1:2),1:144]) ) %>% 
         bind_cols()); rownames(xx)=c()
# plot prevalence % pop
data.frame(time=cntr_orig_params$sim_start_yr+(1:nrow(m_joint_sol))/2,
           (xx[,(1:36)+1*cntr_orig_params$n_age])/CoB_pop_dyn) %>% # 
  pivot_longer(!time) %>% 
  mutate(age=as.numeric(gsub("X","",name))*2.5) %>%
  filter(time>1975) %>%
ggplot() + geom_line(aes(x=time,y=value*100)) + 
  facet_wrap(~age,scales="free_y") + # ,group=name,color=age
  ylab("% pop") + theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
#
# joint_dde_sol <- run_joint_model(
#   t_min=1+(1/joint_CoB_UK_params$time_step),
#   t_max_val=with(cntr_orig_params,length(sim_end_yr:sim_start_yr))/joint_CoB_UK_params$time_step,
#   joint_params=joint_CoB_UK_params,
#   orig_cntr_params=cntr_orig_params,
#   cntr_orig_pop_dyn=CoB_pop_dyn,
#   contact_matr=cont_matr,
#   n_init_infect=1e3)
#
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