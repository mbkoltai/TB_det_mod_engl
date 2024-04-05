# MCMC

# fitting parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/model_data_comp/mcmc/")
# select ethnic group
sel_eth_group="India"

# load functions
source("fcns/main_fcns.R")
source("inflow_progr_immigr/functions/create_functions.R")
# source ETS/ONS data
source("inflow_progr_immigr/functions/ets_data_ons_denoms.R")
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
cntr_orig_params <- list(n_age=max_agelim/age_resol,d_age=age_resol,t_max=70,
                         p_F=1/6, sigma_F=1/3, sigma_S_baseval=1/100,
                         # age dependency of slow progression: start and steepness
                         slow_progr_age=60/2.5,slow_progr_expdep=3/10,
                         m_india_agestruct=matr_india_agestruct,
                         m_india_deaths_by_age=matr_india_deaths_by_age, # 
                         vect_foi=ARI_dodd2016/ARI_dodd2016[1],foi_init=1/10, # 1/50
                         k_recov=1/3,k_TB_death=1/4)
source("inflow_progr_immigr/functions/construc_param_list.R")
# INCLUDE forcing functions in `params` list
source("inflow_progr_immigr/functions/params_forcing_functions.R")
# load contact matrix for country of orig
source("inflow_progr_immigr/functions/contact_matrix.R")

# COUNTRY of ORIGIN model
source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step <- 1/2
t_max <- with(cntr_orig_params,length(sim_start_yr:sim_end_yr))*(1/joint_CoB_UK_params$time_step)
joint_dde_sol <- matrix(0,ncol=joint_CoB_UK_params$n_age*4+
                          joint_CoB_UK_params$n_dim*2,nrow=t_max)
# init cond
for (k in 1:(1/joint_CoB_UK_params$time_step) ) {
  # susceptibles
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  # infections
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age) + 3*joint_CoB_UK_params$n_age] <- 1e3 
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

# probability calc from prior
prior_prob <- function(prop_par,prior_means) {
  alpha_par=2
  # return probabilities
  c(
    # (1) p_F
    dbeta(x=prop_par[1],shape1=alpha_par,
          shape2=alpha_par*(1-prior_means["p_F"])/prior_means["p_F"]),
    # (2) sigma_F ~ exp(log(1/5) + rnorm(1,mean=0,sd=1/3))
    dnorm(x=log(prop_par[2]),mean=log(prior_means["sigma_F"]),
          sd=abs(log(prior_means["sigma_F"]))/3),
    # (3) sigma_S (baseline) ~ exp(-log(300)+rnorm(1,mean=0,sd=1/2))
    dnorm(x=log(prop_par[3]),mean=log(prior_means["sigma_S_baseval"]),
          sd=abs(log(prior_means["sigma_S_baseval"]))/3 ),
    # (4) age dependence of slow progression over the age of 60
    dunif(prop_par[4],min=0,max=1),
    # (5) initial foi_init
    dunif(prop_par[5],min = 0,max=2))
}

# MCMC loop
niter=300
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep","foi_init")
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

# create a new variable for the parameters, 
# bc we don't want to change the default ones
all_params_mcmc <- cntr_orig_params
  
# RUN MCMC
# standard deviations of the proposal distribution
# unlist(cntr_orig_params[fit_params])
prior_vals = unlist(c(tail(df_mcmc_params %>% filter(ACCEPT),1)[fit_params])) 
prop_dist_SD_vector = (cntr_orig_params[fit_params] %>% unlist %>% log %>% abs)/100
tic(); source("inflow_progr_immigr/functions/run_mcmc_loop.R"); toc()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# EVALUATE results

# histograms of parameters
df_mcmc_params %>% filter(ACCEPT) %>% # rownames_to_column() %>% 
  select(!c(LLH,post_LLH,ACCEPT)) %>%
  mutate(`1/σ_S`=1/sigma_S_baseval,
         `1/σ_F`=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(sigma_S_baseval,sigma_F)) %>%
  pivot_longer(!n_it) %>%
ggplot() + facet_wrap(~name,scales="free_x") +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  scale_x_log10() + xlab("") + theme_bw() + standard_theme

# caterpillar plot
df_mcmc_params %>% rownames_to_column(var="n_it") %>% 
  mutate(n_it=as.numeric(n_it)) %>%
  pivot_longer(!c(n_it,LLH,post_LLH,ACCEPT)) %>%
ggplot(aes(x=n_it,y=value,group=1)) + facet_wrap(~name,scales="free_y") +
  geom_line(linewidth=1/3) + geom_point(aes(color=ACCEPT,size=ACCEPT),alpha=3/4) +
  scale_color_manual(values=c(NA,"red")) + scale_size_manual(values = c(0,1)) +
  theme_bw() + standard_theme # + theme(axis.text.x = element_text(size=4))
# scale_y_log10() + 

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
for (n_sel_row in 1:nrow(df_mcmc_params %>% filter(ACCEPT))) {
all_params_mcmc[fit_params] <- unlist((df_mcmc_params %>% filter(ACCEPT))[n_sel_row,fit_params])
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

list_incid_age_tfrom_imm[[n_sel_row]] = incid_age_tfrom_imm
}

# PLOT by time-since-entry (only)
acc_params_signif = signif(colMeans((df_mcmc_params %>% filter(ACCEPT))[,fit_params]),digits=2)

bind_rows(
  # data
  lapply(1:length(list_incid_age_tfrom_imm), function(x)
      list_incid_age_tfrom_imm[[x]] %>% mutate(iter=x) ) %>% 
    bind_rows() %>% 
    # incid_age_tfrom_imm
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
  scale_color_manual(values=c("red","black")) + scale_y_log10() +
  xlab("yrs since entry") + ylab("n cases") + labs(color="",linewidth="",size="") +
  ggtitle(label="",subtitle=paste0(paste0(fit_params,"=",
            acc_params_signif),collapse=",") ) +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9))
if (F) {
  ggsave(paste0(folder_path,
                paste0(paste0(fit_params,"",acc_params_signif),collapse=","),
                "/annualcases_by_tsinceimm.png"),width=44,height=22,units="cm")
}

# PLOT BY AGE
bind_rows(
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
  xlab("") + ylab("n cases") + labs(color="",linewidth="",size="") +
  ggtitle(label="",subtitle=paste0(paste0(fit_params,"=",
      acc_params_signif),collapse=",") ) + 
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10))
if (F) {
  ggsave(paste0(folder_path,
                paste0(paste0(fit_params,"",acc_params_signif),collapse=","),
                "/annualcases_by_age.png"),width=44,height=22,units="cm")
}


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