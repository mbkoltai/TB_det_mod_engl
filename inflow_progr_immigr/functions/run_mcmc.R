# mcmc

# relevant parameters:
# cntr_orig_params$p_F
# cntr_orig_params$sigma_F
# cntr_orig_params$sigma_S_baseval
# cntr_orig_params$slow_progr_expdep
# cntr_orig_params$foi_init

# sigma S is defined by 
# cntr_orig_params$sigma_S <- rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
  cntr_orig_params, sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )

# RUN SIMULATION
tic()
source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
toc()

# create dataframe of incident cases
# tic(); source("inflow_progr_immigr/functions/create_incid_df.R"); toc()

# extract in simple way
# this is matrix of domestic latents
row_inds <- seq.default(
    (min(xx_ets$year)-cntr_orig_params$sim_start_yr)/joint_CoB_UK_params$time_step,
    (max(xx_ets$year)-cntr_orig_params$sim_start_yr+1/2)/joint_CoB_UK_params$time_step,by=1)

# mean of half years
tic()
matr_model <- fnc_reshape_modeloutput_matrix(
                model_output=joint_dde_sol,
                param_list=list(n_dim=joint_CoB_UK_params$n_dim,
                                n_age=joint_CoB_UK_params$n_age,
                                sigma_S=cntr_orig_params$sigma_S,
                                sigma_F=cntr_orig_params$sigma_F))
toc()
# structure of matrix is: 
# rows 1->10: 1st year (2006), time since entry groups 1->10, 
# next ten rows: 2nd year, rows: time since entry

# `xx_ets` has the data in format: year -> age -> n_t_5yr
# has years 2006-2018
matr_ets <- xx_ets %>% mutate(n_t_since_imm=n_t_5yr/5) %>%
  arrange(year,n_t_since_imm,age) %>% ungroup() %>%
  select(!c(n_t_5yr)) %>%
  pivot_wider(names_from=age,names_sort=T)

# calculate likelihood


# MCMC loop
par_vector=list(); par_vector[[1]] <- c(p_F=cntr_orig_params$p_F,
  sigma_F=cntr_orig_params$sigma_F,
  sigma_S_baseval=cntr_orig_params$sigma_S_baseval,
  slow_progr_expdep=cntr_orig_params$slow_progr_expdep,
  foi_init=cntr_orig_params$foi_init)
log_llh=c()
log_llh[1] = sum(dpois(x=c(as.matrix((matr_ets %>% filter(n_t_since_imm<11))[,-(1:2)])),
                         lambda=c(matr_model), log = T),na.rm=T)
# log_exp_target
niter=1e3
for(k_val in 2:niter){
    # par_vector[[1]]["p_F"]
    # currentx <- x[i-1]
    # proposedx <- rnorm(1, mean = currentx, sd = proposalsd)
    currentx = par_vector[[k_val-1]]
    proposedx = c(p_F=rbeta(n=1,shape1=1.5,shape2=4),
                  sigma_F=exp(log(1/5) + rnorm(1,mean=0,sd=1/3)),
                  sigma_S_baseval=1/exp(log(300) + rnorm(1,mean=0,sd=log(exp(1/2)))),
                  slow_progr_expdep=runif(1,min=0.1,max=1/3),
                  foi_init=runif(1,min = 0.05,max=0.15))
    # assign parameters
    cntr_orig_params$p_F=proposedx[1]
    cntr_orig_params$sigma_F=proposedx[2]
    cntr_orig_params$sigma_S_baseval=proposedx[3]
    cntr_orig_params$slow_progr_expdep=proposedx[4]
    cntr_orig_params$foi_init=proposedx[5]
    # recreate sigma_S vector
    cntr_orig_params$sigma_S=rep(cntr_orig_params$sigma_S_baseval,cntr_orig_params$n_age)
    cntr_orig_params$sigma_S[with(cntr_orig_params,slow_progr_age:n_age)] <- with(
      cntr_orig_params, sigma_S_baseval*exp(slow_progr_expdep*(0:(n_age-slow_progr_age))) )
    # recreate progression matrices
    diag(joint_CoB_UK_params$K_progr_slow)=(-rep(cntr_orig_params$sigma_S,
                          joint_CoB_UK_params$max_t/cntr_orig_params$d_age))
    diag(joint_CoB_UK_params$K_progr_fast)=(-rep(cntr_orig_params$sigma_F,
                                                 joint_CoB_UK_params$n_dim))
    
    # joint_CoB_UK_params$K_progr_slow; joint_CoB_UK_params$K_progr_fast
    # run model
    source("inflow_progr_immigr/functions/run_joint_CoB_immigr_progr_model.R")
    # reshape output
    matr_model <- fnc_reshape_modeloutput_matrix(
      model_output=joint_dde_sol, param_list=list(
                  n_dim=joint_CoB_UK_params$n_dim,
                  n_age=joint_CoB_UK_params$n_age,
                  sigma_S=cntr_orig_params$sigma_S,
                  sigma_F=cntr_orig_params$sigma_F))
    
    log_llh[k_val] = sum(dpois(x=c(as.matrix((matr_ets %>% filter(n_t_since_imm<11))[,-(1:2)])),
               lambda=c(matr_model), log = T),na.rm=T)
    # score
    A = exp( log_llh[k_val] - log_llh[k_val-1] )
    if(runif(1)<A){
      par_vector[[k_val]] = proposedx # accept move with probability min(1,A)
      message(k_val); message("accept")
    } else {
      par_vector[[k_val]] = currentx  # otherwise "reject" move, and stay where we are
      # message(k_val); message("reject")
    }
}

# histograms
bind_rows(par_vector) %>% unique() %>%
  mutate(sigma_S_baseval_dur=1/sigma_S_baseval,
         sigma_F_dur=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(sigma_S_baseval,sigma_F)) %>%
  pivot_longer(!n_it) %>% 
ggplot() + facet_wrap(~name,scales="free_x") +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  theme_bw() + standard_theme

# iters
bind_rows(par_vector) %>% unique() %>%
  mutate(sigma_S_baseval_dur=1/sigma_S_baseval,
         sigma_F_dur=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(sigma_S_baseval,sigma_F)) %>%
  pivot_longer(!n_it) %>%
ggplot(aes(x=n_it,y=value)) + 
  facet_wrap(~name,scales = "free_y") + 
  geom_line(linewidth=1/3) + geom_point() + theme_bw()

# corr?
plot((bind_rows(par_vector) %>% unique())$sigma_S_baseval,
      (bind_rows(par_vector) %>% unique())$slow_progr_expdep)