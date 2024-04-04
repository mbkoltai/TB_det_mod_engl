# MCMC

# fitting parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

folder_path <- paste0("output/inflow_progr_immigr/model_data_comp/mcmc/")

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

# COUNTRY of ORIGIN (separate model, doesnt have to be run)
source("inflow_progr_immigr/functions/cntr_of_orig_pop_model.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# JOINT MODEL: cntr of origin + immigration + progression in UK

# create matrix for results
joint_CoB_UK_params$time_step <- 1/2
t_max <- with(cntr_orig_params,length(sim_start_yr:sim_end_yr))*(1/joint_CoB_UK_params$time_step)
joint_dde_sol <- matrix(0,ncol=joint_CoB_UK_params$n_age*4+
                          joint_CoB_UK_params$n_dim*2,nrow=t_max)
# init cond
for (k in 1:(1/joint_CoB_UK_params$time_step)) {
  joint_dde_sol[k,1:joint_CoB_UK_params$n_age] <- round(CoB_pop_dyn[1,])
  joint_dde_sol[k,(1:joint_CoB_UK_params$n_age) + 3*joint_CoB_UK_params$n_age] <- 1e3 
}

# RUN SIMULATION
tic()
source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
toc()

# create dataframe of incident cases
source("inflow_progr_immigr/functions/create_incid_df.R")

# ETS DATA in matrix format (has years 2006-2018)
matr_ets <- ETS_time_since_entry_aggr %>% 
  select(!age) %>% 
  filter(grepl("India",ethgrp)) %>% 
  rename(age=age_grp5,n_t_5yr=yr_since_imm) %>%
  mutate(age=as.character(age),
         age=factor(gsub("-",",",age),
                levels=levels(incid_age_tfrom_imm$age)) ) %>%
  group_by(year,age,n_t_5yr) %>% summarise(value=sum(n))  %>% 
  mutate(n_t_since_imm=n_t_5yr/5) %>%
  arrange(year,n_t_since_imm,age) %>% ungroup() %>%
  select(!c(n_t_5yr)) %>%
  pivot_wider(names_from=age,names_sort=T)

# MCMC loop
niter=2e4
fit_params <- c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep","foi_init")
par_vector=data.frame(matrix(NA,nrow=niter,
  ncol=length(c(fit_params,"LLH","post_LLH","ACCEPT")))) 
colnames(par_vector) <- c(fit_params,"LLH","post_LLH","ACCEPT")
# initial condition for parameters
par_vector[1,] <- c(p_F=1/6,
  sigma_F=1/5, sigma_S_baseval=1/300,
  slow_progr_expdep=3/10, foi_init=1/10,LLH=NA,post_LLH=NA,ACCEPT=NA)
class(par_vector$ACCEPT)="logical"; par_vector$ACCEPT[1]=T
# prior
# prop_par = par_vector[[1]]
prior_prob <- function(prop_par) {
c(
  # (1) p_F
  dbeta(x = prop_par[1],shape1=2,shape2=10), 
  # (2) sigma_F ~ exp(log(1/5) + rnorm(1,mean=0,sd=1/3))
  dnorm(x=log(prop_par[2]),mean=log(1/5),sd=1/3),
  # (3) sigma_S (baseline) ~ exp(-log(300)+rnorm(1,mean=0,sd=1/2))
  dnorm(x=log(prop_par[3]),mean=log(1/300),sd=1/2),
  # (4) age dependence of slow progression over the age of 60
  dunif(prop_par[4],min=0,max=1),
  # (5) initial foi_init
  dunif(prop_par[5],min = 0,max=2))
}

# log_exp_target
for (k_val in 1:niter){
  
  if (k_val==1) {
    k_acc=0; k_nan=0
    currentx = unlist(c(par_vector[k_val,fit_params]))
    proposedx=currentx  } else {
    currentx = unlist(c(par_vector[k_val-1,fit_params]))
    proposedx = exp(rnorm(n=length(currentx),mean = log(last_accepted_pars),
                          sd=abs(log(unlist(par_vector[1,fit_params]))) )) # /5
    }
    # proposedx[1] is a proportion so cannot be <0 or >1
    if (proposedx[1]>=1) {proposedx[1]=0.99}; if (proposedx[1]==0) {proposedx[1]=0.01}
    # slow_progr_expdep
    if (proposedx[4]>=1) {proposedx[4]=0.99}; if (proposedx[4]==0) {proposedx[4]=0.01}
    # foi_init
    if (proposedx[5]>=2) {proposedx[5]=1.99}; if (proposedx[5]==0) {proposedx[5]=0.01}
    
    # assign parameters
    # c("p_F","sigma_F","sigma_S_baseval","slow_progr_expdep","foi_init")
    cntr_orig_params[fit_params]=proposedx
    # recreate sigma_S vector
    cntr_orig_params$sigma_S=rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
    cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(cntr_orig_params,
      sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )
    # max of slow progression should not be larger than ...
    if (max(cntr_orig_params$sigma_S)>1/2) {
      message(paste0("scale down baseline sigma_S (",k_val,")"))
      # r_scale=max(cntr_orig_params$sigma_S)/cntr_orig_params$sigma_F
      cntr_orig_params$sigma_S_baseval = cntr_orig_params$sigma_S_baseval*(0.5/max(cntr_orig_params$sigma_S))
      cntr_orig_params$sigma_S=rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
      cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(cntr_orig_params,
              sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )
    }
    # re-build progression matrices
    diag(joint_CoB_UK_params$K_progr_slow)=(-rep(cntr_orig_params$sigma_S,
                          joint_CoB_UK_params$max_t/cntr_orig_params$d_age))
    diag(joint_CoB_UK_params$K_progr_fast)=(-rep(cntr_orig_params$sigma_F,
                                                 joint_CoB_UK_params$n_dim))
    # run model
    # source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
    joint_dde_sol <- run_joint_model(t_min=1+(1/joint_CoB_UK_params$time_step),
                    t_max_val=t_max,
                    joint_params=joint_CoB_UK_params,orig_cntr_params=cntr_orig_params,
                    df_sol=joint_dde_sol, cntr_orig_pop_dyn=CoB_pop_dyn,
                    contact_matr=cont_matr)
    if (any(is.nan(joint_dde_sol))) { 
      k_nan=k_nan+1
      message(paste0("*** NaN in output! *** (",k_nan,"/",k_val,")")) 
      } else {
    # reshape output
    matr_model <- fnc_reshape_modeloutput_matrix(
      model_output=joint_dde_sol, param_list=list(
                  n_dim=joint_CoB_UK_params$n_dim,
                  n_age=joint_CoB_UK_params$n_age,
                  sigma_S=cntr_orig_params$sigma_S,
                  sigma_F=cntr_orig_params$sigma_F))
    if (!any(is.nan(c(matr_model)))) {
    par_vector[k_val,"LLH"] = sum(
            dpois(x=c(as.matrix((matr_ets %>% filter(n_t_since_imm<11))[,-(1:2)])),
                    lambda=c(matr_model), log=T),na.rm=T) } else {
    par_vector[k_val,"LLH"]=NA
                    }
    par_vector[k_val,"post_LLH"] = par_vector[k_val,"LLH"] + sum(log(prior_prob(proposedx)))
    # score
    if (k_val==1) {A=1} else {
    A = exp( par_vector[k_val,"post_LLH"] - last_accepted_post_LLH) }
    # fill in current params
    par_vector[k_val,fit_params]=proposedx
    if (runif(1)<A & !is.na(A)) {
      k_acc=k_acc+1
      last_accepted_pars <- proposedx
      last_accepted_post_LLH = par_vector[k_val,"post_LLH"]
      par_vector$ACCEPT[k_val] = T
      message(paste0("accept (",k_acc,"/",k_val,") LLH: ",round(par_vector[k_val,"post_LLH"])))
    } else {
      par_vector$ACCEPT[k_val]=F
      message(paste0("reject (",k_val,")"))
    }
    } # if output has NaNs
}

# histograms
par_vector %>%
  filter(ACCEPT) %>% 
  select(!c(LLH,post_LLH,ACCEPT)) %>%
  mutate(# sigma_S_baseval_dur=1/sigma_S_baseval,
         # sigma_F_dur=1/sigma_F,
         n_it=row_number()) %>% 
  pivot_longer(!n_it) %>% 
ggplot() + facet_wrap(~name,scales="free_x") +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  scale_x_log10() + xlab("") + theme_bw() + standard_theme

# iters
data.frame(t(as.data.frame(par_vector))) %>% 
  rownames_to_column() %>% select(!rowname) %>% 
  unique() %>%
  mutate(# sigma_S_baseval_dur=1/sigma_S_baseval,
         # sigma_F_dur=1/sigma_F,
         n_it=row_number()) %>% 
  # select(!c(sigma_S_baseval,sigma_F)) %>%
  pivot_longer(!n_it) %>%
ggplot(aes(x=n_it,y=value)) + 
  facet_wrap(~name,scales = "free_y") + 
  geom_line(linewidth=1/3) + geom_point(shape=21,size=1/5) + 
  scale_y_log10() + theme_bw()

# likelihood
data.frame(t(as.data.frame(par_vector))) %>% 
  rownames_to_column() %>% select(!rowname) %>% 
  mutate(total_prob_log)

# corr?
plot((bind_rows(par_vector) %>% unique())$sigma_S_baseval,
      (bind_rows(par_vector) %>% unique())$slow_progr_expdep)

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