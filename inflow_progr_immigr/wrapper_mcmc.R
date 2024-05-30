# MCMC

# fitting parameters:
# joint_CoB_UK_params$p_F
# joint_CoB_UK_params$sigma_F
# joint_CoB_UK_params$sigma_S_baseval
# joint_CoB_UK_params$slow_progr_expdep
# joint_CoB_UK_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/mcmc/")

# load functions
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# select ethnic group
joint_CoB_UK_params <- list()
joint_CoB_UK_params$sel_eth_group=c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")[4]

# source ETS/ONS data
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R") 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load immigration data
source("inflow_progr_immigr/functions/load_immigr_data.R")

# PARAMETER LIST
joint_CoB_UK_params$fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
                                    "foi_init","foi_exp_last_yrs")
# mortality calculation
joint_CoB_UK_params$death_rate_per_yr <- fcn_load_mort_rates(sel_eth = joint_CoB_UK_params$sel_eth_group,
                  file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
                  folder_path_surv_rates="data/mortality/")
joint_CoB_UK_params$max_agelim <- 90
joint_CoB_UK_params$age_resol <- 2.5
# scale up to account for immigr from other countries?
joint_CoB_UK_params$flag_imm_scaling=F
joint_CoB_UK_params$scale_start_yr=ifelse(joint_CoB_UK_params$flag_imm_scaling,2000,NA)
# immigr_agedistrib_aggr has coarser age brackets
# than model -> need to repeat these input values
joint_CoB_UK_params$age_rep_struct <- c(6,rep(4,6),6)
# years after immigration during which there is fast emigration
joint_CoB_UK_params$val_fast_emigr_dur <- 5

joint_CoB_UK_params$LT_emigr <- 1 # if set to 2 -> no LT emigration
# params in country of origin
source("inflow_progr_immigr/functions/cntr_orig_age_struct_params.R")
source("inflow_progr_immigr/functions/load_foi_estims.R")
# parameters to assign to `joint_CoB_UK_params`
assign_pars <- c("n_age","d_age","p_F","sigma_F","sigma_S_baseval","slow_progr_expdep",
  "vect_foi","foi_init","foi_exp_last_yrs","k_recov","k_TB_death")
for (k_par in 1:length(assign_pars)) {
  ll <- list(
    n_age=joint_CoB_UK_params$max_agelim/joint_CoB_UK_params$age_resol,
    d_age=joint_CoB_UK_params$age_resol,
    p_F=0.37,
    sigma_F=2/5, sigma_S_baseval=11/1e4, slow_progr_expdep=0.12,
    foi_init=7/100, foi_exp_last_yrs=1,
    vect_foi=l_foi_estimates[[joint_CoB_UK_params$sel_eth_group
                              ]]/l_foi_estimates[[joint_CoB_UK_params$sel_eth_group]][1],
    k_recov=1/3,k_TB_death=1/4)
  joint_CoB_UK_params[[assign_pars[k_par]]] <- ll[[assign_pars[k_par] ]]
  if (k_par==length(assign_pars)) {rm(assign_pars); rm(ll)}
}


# build the list
source("inflow_progr_immigr/functions/construc_param_list.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")
# INCLUDE forcing functions in `params` list
# dynamic age struct: joint_CoB_UK_params$flag_dyn_agestruct <- T
source("inflow_progr_immigr/functions/params_forcing_functions.R")
### PLOT total immigr trend
flag_imm_plot=c("data","sim")[2]; source("inflow_progr_immigr/functions/plot_immigr_trend.R",print.eval=T)
# ggsave(paste0(folder_path,sel_eth_group,"/all_immigr.png"), width=44,height=22,units="cm")

# COUNTRY of ORIGIN POPUL model
flag_CoB_plot=F; source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SOLVE EQUATIONS for population dynamics IN THE UK (not needed to run transmission model)
if (F) {
source("inflow_progr_immigr/functions/run_uk_pop_dyn.R")
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step=1
source("inflow_progr_immigr/functions/run_single_sim_joint_model.R")

# plot CoB prevalence
if (F) { save_flag=F; k_plot_type=2; k_var=1 # 1=Lf,2=Ls
  source("inflow_progr_immigr/functions/plot_CoB_preval_dyn.R",print.eval=T)    }

# create dataframe of incident cases
incid_age_tfrom_imm = fcn_incid_age_tfrom_imm(model_output=m_joint_sol,
                              joint_params=joint_CoB_UK_params) 

# shape ETS data
l_ets_plot = fcn_df_ETS_plot(ETS_tsince_aggr = joint_CoB_UK_params$ETS_time_since_entry_aggr,
                              sel_eth = joint_CoB_UK_params$sel_eth_group,
                              age_levels = levels(incid_age_tfrom_imm$age),
                              joint_params = joint_CoB_UK_params)

# plot single model run vs ETS
if (F) {
fcn_plot_incid_model_ETS_tsince_age(df_incid=incid_age_tfrom_imm,
                                    df_ets=l_ets_plot$df_ets_plot,
                                    log_flag_val=F, var_plot=c("t_since","age")[2],
                                    LLH_flag=fcn_calc_log_llh(list_sol=list_joint_sol,
                                                list_ets=l_ets_plot,
                                                joint_params=joint_CoB_UK_params), 
                                    joint_params=joint_CoB_UK_params,
                                    fit_param_names=joint_CoB_UK_params$fit_params,
                                    stand_theme=standard_theme)
  # SAVE
  if (F) {
    paste0(folder_path,sel_eth_group,"/single_run_BY_", 
           ifelse(grepl("age",var_plot_val),"AGE_","T_SINCE_IMM_"),
           paste0(c(joint_CoB_UK_params$fit_params, ifelse(joint_CoB_UK_params$flag_imm_scaling,
                                        "scalefrom","noinflowscale") ),
             c(signif(unlist(joint_CoB_UK_params[joint_CoB_UK_params$fit_params]),digits=2),
              ifelse(joint_CoB_UK_params$flag_imm_scaling,
                     joint_CoB_UK_params$scale_start_yr,"")), collapse=","),
           ifelse(log_flag,"_LOG",""),".png") %>%
      ggsave(width=44,height=22,units="cm")   }
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# RUN MCMC
# MCMC chain length
niter=20
# dataframe for results
all_params_mcmc <- joint_CoB_UK_params
df_mcmc_params=data.frame(matrix(NA,nrow=niter,
  ncol=length(c(joint_CoB_UK_params$fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(df_mcmc_params) <- c(joint_CoB_UK_params$fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
df_mcmc_params[1,] <-   c( list(
  # NEW MANUAL
  c(p_F=0.28, # joint_CoB_UK_params$p_F
    sigma_F=1/3, # joint_CoB_UK_params$sigma_F
    sigma_S_baseval=1/120, # joint_CoB_UK_params$sigma_S_baseval
    slow_progr_expdep=0.08, # joint_CoB_UK_params$slow_progr_expdep
    foi_init=0.1, # 
    foi_exp_last_yrs=joint_CoB_UK_params$foi_exp_last_yrs), 
  # PREVIOUS values
  unlist(all_params_mcmc[joint_CoB_UK_params$fit_params]))[[2]],
  LLH=NA,post_LLH=NA,ACCEPT=NA)
class(df_mcmc_params$ACCEPT)="logical"; df_mcmc_params$ACCEPT[1]=T

# upper limits of parameters
prior_vals=list()
# mean values for priors
prior_vals$means = unlist(c(tail(df_mcmc_params %>% filter(ACCEPT),1)[joint_CoB_UK_params$fit_params])) 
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
prop_dist_SD_vector = (joint_CoB_UK_params[joint_CoB_UK_params$fit_params] %>% 
                         unlist %>% log %>% abs)/prop_dist_sd_val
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
         "/df_mcmc_params_nrow3000_sd50_priors0.4_0.33_4e-04_0.14_0.07_1noscaleinflow.csv"))
}

# trace LLH of accepted parsets
plot((df_mcmc_params %>% filter(ACCEPT))$post_LLH,type="b",ylab="logLLH") 
#  %>% filter(row_number()<100)
# select burn-in threshold
n_burn_in=round(0.4*sum(df_mcmc_params$ACCEPT,na.rm=T)); abline(v=n_burn_in,col="red")

# mean of accepted params
acc_params_signif = signif(colMeans(
  ((df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),])[,joint_CoB_UK_params$fit_params]),digits=2)
param_subfolder = paste(c(joint_CoB_UK_params$fit_params,ifelse(flag_imm_scaling,"inflowscale","noinflowscale")),
                        c(acc_params_signif,ifelse(flag_imm_scaling,scale_start_yr,"")),
                        sep="",collapse=",")
param_caption = paste(c(joint_CoB_UK_params$fit_params,"inflowscale"),"=",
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
pairs.panels( (df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),joint_CoB_UK_params$fit_params], 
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
log_flag=F
source("inflow_progr_immigr/functions/plot_post_sample_t_since_imm.R",print.eval=T)
if (F) {
ggsave(paste0(folder_path,sel_eth_group,"/",param_subfolder,
  "/annualcases_by_tsinceimm",ifelse(log_flag,"_log",""),".png"),
    width=44,height=22,units="cm")
  }

# PLOT BY AGE
log_flag=F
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
data.frame(time=joint_CoB_UK_params$sim_start_yr+(1:nrow(m_joint_sol))/2,
           (xx[,(1:36)+1*joint_CoB_UK_params$n_age])/CoB_pop_dyn) %>% # 
  pivot_longer(!time) %>% 
  mutate(age=as.numeric(gsub("X","",name))*2.5) %>%
  filter(time>1975) %>%
ggplot() + geom_line(aes(x=time,y=value*100)) + 
  facet_wrap(~age,scales="free_y") + # ,group=name,color=age
  ylab("% pop") + theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
