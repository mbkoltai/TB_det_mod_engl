### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# functions to create params and ODE system

# create matrices for ageing and disease progression
fcn_params_list_create <- function(max_age,max_t_fromimmigr,age_bracket_size,
                                   tot_imm,emigr_rate,fast_rate_dur,death_rates,
                                   sigma_S_vect,sigma_F,last_yr,
                                   emigr_data_startyear,imm_data_start_year) {
  # dimensions
  n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
  n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=age_bracket_size))-1
  n_dim <- n_age_compartm*n_timefromimmigr_compartm
  delta_vect <- rep( c(rep(1/age_bracket_size,n_age_compartm-1),0),n_timefromimmigr_compartm)
  
  K_age = matrix(0,n_dim,n_dim); K_progr_slow=K_age; K_progr_fast=K_age
  K_emigr=K_age; K_death=K_age
  for (k_age_targ in 2:n_age_compartm) {
    for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
      linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
      linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
      K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
    }
  }
  diag(K_age) = (-delta_vect)
  # print(K_age)
  diag(K_progr_slow) <- -rep(sigma_S_vect,n_timefromimmigr_compartm)
  diag(K_progr_fast) <- -rep(rep(sigma_F,n_age_compartm),n_timefromimmigr_compartm)
  # emigration rates: a slow rate applying to everyone staying >5yrs
  diag(K_emigr) = -rep(emigr_rate$slow,n_timefromimmigr_compartm)
  # FAST rate applying for ppl <5 OR 10 yrs in the country
  inds_fast_emigr <- 1:(n_age_compartm*(fast_rate_dur/age_bracket_size) )
  # diag(K_emigr)[inds_fast_emigr] = -rep(emigr_rate$fast, fast_rate_dur/age_bracket_size )
  diag(K_death) = -rep(death_rates,n_timefromimmigr_compartm)
  # inflow_vect=matrix(0,nrow = n_dim,ncol=1),
  
  
  return(list(K_age=K_age,
              K_progr_slow=K_progr_slow,K_progr_fast=K_progr_fast,
              K_emigr=K_emigr,K_death=K_death,
              max_t=max_t_fromimmigr, 
              tot_imm=tot_imm,
              n_age=n_age_compartm,
              n_dim=n_dim,
              last_yr=last_yr,
              fast_emigr_dur=fast_rate_dur,
              age_resol=age_bracket_size,
              t_emigr_data_start=emigr_data_startyear-imm_data_start_year,
              data_start_year=imm_data_start_year) )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ODE system for whole immigrant population
pop_linear_age_timefromimmigr_deriv <- function(time, state_vars, parms) {
  # params$m_forcing_LT_prop # params$m_inflow_total_volumes 
  with(params,{
    n_fast <- fast_emigr_dur/age_resol
    if (time>t_emigr_data_start) { # n_fast*age_resol
      diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,]
        # -rep(1-m_forcing_LT_prop[time,]^(1/fast_emigr_dur),n_fast)
    }
    # output derivatives
    dx_dt <- c( m_inflow_total_volumes[time,], rep(0,n_dim-n_age)) + 
      (K_age+K_emigr+K_death) %*% state_vars

    return(dx_dt)
  })
}

# unlist(lapply(1:n_age, function(x) 1-(forcing_LT_prop[[x]](time))^(1/fast_emigr_dur) ) )
# unlist(lapply(1:n_age, function(x)  fcn_inflow_total_volumes[[x]](time)))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
fcn_wrangle_popdyn_to_df <- function(pop_dyn_matr,pop_dom_pars,age_max) {

pop_dyn_matr %>% data.frame() %>%
  mutate(time=0:(nrow(pop_dyn)-1)) %>%
  pivot_longer(!time) %>% 
  mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/pop_dom_pars$n_age)*pop_dom_pars$age_resol,
         agegroup=as.numeric(gsub("X","",name)) %% (age_max/pop_dom_pars$age_resol),
         agegroup=ifelse(agegroup==0,age_max/pop_dom_pars$age_resol,agegroup),
         age_val=agegroup*pop_dom_pars$age_resol,
         n_t_5yr=ceiling(n_t_imm/5)*5,
         age_5yr=ceiling(age_val/5)) %>%
  group_by(time,n_t_5yr,age_5yr) %>%
  summarise(value=sum(value)) %>%
  mutate(age=paste0("[",(age_5yr-1)*5,",",age_5yr*5,")"),
         age_5yr=ifelse(age_5yr>(age_max/5-1),age_max/5,age_5yr),
         age=factor(ifelse(age_5yr>=age_max/5,"85+",age))) %>%
  ungroup() %>% arrange(n_t_5yr,age_5yr) %>%
  mutate(age=factor(age,levels=unique(age))) %>%
  relocate(value,.after=last_col())
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# dynamical system for latent cases

latents_age_timefromimmigr_deriv <- function(time, state_vars, parms) {
  with(parms,{
    # inflow of latents ### if (dyn_age_dist) {}
    inflow_vect <- c(m_inflow_Ls_volumes[time,], rep(0,n_dim-n_age), 
                     m_inflow_Lf_volumes[time,], rep(0,n_dim-n_age)) # matrix()
    
    n_fast <- fast_emigr_dur/age_resol
    if (time>t_emigr_data_start) { # n_fast*age_resol
    diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,] # rep(, n_fast)
    }
    # print(dim(inflow_vect)); print(dim(K_progr_slow)); print(dim(K_progr_fast)); print(dim(K_emigr))
    # output derivatives
    x_t <- state_vars[1:(n_dim*2)]
    dx_dt <- inflow_vect +  rbind( (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim], # 
                                  (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
    # output derivatives and incident cases
    return(dx_dt)
  })
}

# K_emigr
# unlist(lapply(1:n_age, function(x) 1-(forcing_LT_prop[[x]](time))^(1/fast_emigr_dur) ) )
# log(unlist(lapply(1:n_age, function(x) forcing_LT_prop[[x]](time))))/fast_emigr_dur,
#
# m_inflow_Ls_volumes | m_inflow_Lf_volumes
# c( unlist( lapply(1:n_age, function(x) fcn_inflow_Ls_volumes[[x]](time)) ), rep(0,n_dim-n_age),
#    unlist( lapply(1:n_age, function(x) fcn_inflow_Lf_volumes[[x]](time)) ), rep(0,n_dim-n_age) )
# if (dyn_prop_LT) { }
#
# incid_progr = -rbind(K_progr_slow %*% x_t[1:n_dim], K_progr_fast %*% x_t[(1:n_dim)+n_dim])
# rbind(,incid_progr)
#
# exponential:
# log(unlist(lapply(1:n_age, function(x) forcing_LT_prop[[x]](time) ) ) )/fast_emigr_dur
# unlist(lapply(1:length(immigr_agedistrib_aggr$lt_prop), function(x)
#    rep( 1- immigr_agedistrib_aggr$lt_prop[x]^(1/(n_fast)),age_rep_struct[x])))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# country of origin
deriv_fast_slow_latent_exp_FoI <- function(time, state_vars, pop_params) {
  with(pop_params,{
    # time-dep population size and agedistr
    pop_vect <- m_india_agestruct[time,]
    # time-dep FoI
    lambda <- foi_init*vect_foi[time]
    # exp(-alpha_time*(time/t_max))
    # time-dep mortality
    death_rates <- m_india_deaths_by_age[time,]
    
    # susceptible pop by age groups
    suscept_vect <- pop_vect*exp(-(alpha_age*((1:n_age)-1))*lambda )
    # output derivatives
    dLs_dt <- lambda*(1-p_F)*suscept_vect + (1/(d_age))*c(0,state_vars[1:(n_age-1)]) - 
      (sigma_S + (1/(d_age)) + death_rates)*state_vars[1:n_age]
    dLf_dt <- lambda*p_F*suscept_vect + (1/(d_age))*c(0,state_vars[(1:(n_age-1))+n_age]) - 
      (sigma_F + (1/(d_age)) + death_rates)*state_vars[(1:n_age)+n_age]
    # output
    return(c(dLs_dt,dLf_dt))
  })
}


# ##
# fcn_local_matr <- function(time, state_vars, parms,
#                            n_dim,n_age,n_fast,t_emigr_data_start,
#                            K_progr_slow,K_progr_fast,K_age,K_emigr,K_death,
#                            m_fast_emigr_exps,m_inflow_Ls_volumes,m_inflow_Lf_volumes) {
#   # with(parms,{
#   # inflow of latents ### if (dyn_age_dist) {}
#   inflow_vect <- c(m_inflow_Ls_volumes[time,], rep(0,n_dim-n_age), 
#                    m_inflow_Lf_volumes[time,], rep(0,n_dim-n_age)) # matrix()
#   
#   # n_fast <- fast_emigr_dur/age_resol
#   if (time>t_emigr_data_start) { # n_fast*age_resol
#     diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,] # rep(, n_fast)
#   }
#   # print(dim(inflow_vect)); print(dim(K_progr_slow)); print(dim(K_progr_fast)); print(dim(K_emigr))
#   # output derivatives
#   x_t <- state_vars[1:(n_dim*2)]
#   dx_dt <- inflow_vect +  rbind( (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim], # 
#                                  (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
#   # output derivatives and incident cases
#   return(dx_dt)
#   # })
# }

###
# tic()
# for (t_val in 2:params$max_t) {
#   solution_age_tfrom_imm[t_val,] <- solution_age_tfrom_imm[t_val-1,] + 
#     fcn_local_matr(time=t_val,state_vars=solution_age_tfrom_imm[t_val-1,],
#                    parms=params,
#                    n_dim=params$n_dim,
#                    n_age=params$n_age,
#                    n_fast=params$fast_emigr_dur/params$age_resol,
#                    t_emigr_data_start=params$t_emigr_data_start,
#                    K_progr_slow=params$K_progr_slow,
#                    K_progr_fast=params$K_progr_fast,
#                    K_age=params$K_age,
#                    K_emigr=params$K_emigr,
#                    K_death=params$K_death,
#                    m_fast_emigr_exps = params$m_fast_emigr_exps,
#                    m_inflow_Ls_volumes = params$m_inflow_Ls_volumes, 
#                    m_inflow_Lf_volumes = params$m_inflow_Lf_volumes)
# }
# toc() 
# 
