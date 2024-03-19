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
  mutate(time=0:(nrow(pop_dyn_matr)-1)) %>%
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
# dynamical system for latent cases in cntr of immigration

latents_age_timefromimmigr_deriv <- function(time, state_vars, parms) {
  with(parms,{
    # inflow of latents ### if (dyn_age_dist) {}
    inflow_vect <- c(m_inflow_Ls_volumes[time,], rep(0,n_dim-n_age), 
                     m_inflow_Lf_volumes[time,], rep(0,n_dim-n_age)) # matrix()
    
    n_fast <- fast_emigr_dur/age_resol
    if (time>t_emigr_data_start) { # n_fast*age_resol
    diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,] # rep(, n_fast)
    }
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
# country of origin model, WITH contacts

deriv_fast_slow_latent_contacts_extFoI <- function(time, state_vars, pop_params, C_M) {
  with(pop_params,{
    # time-dep FoI
    # time-dep mortality
    # death_rates <- m_india_deaths_by_age[time,]
    if (time>n_switch_yr){
        lambda <- foi_init*vect_foi[time-n_switch_yr] # exp(-alpha_time*(time/t_max))
        death_rates <- m_india_deaths_by_age[time-n_switch_yr,]
        n_birth_year_n <- ann_births[time-n_switch_yr] } else {
        lambda <- foi_init*vect_foi[1]
        death_rates <- death_rate_1950
        n_birth_year_n <- birth_rate_pre1950[time]
      }
    
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    pop_vect <- m_pop_dyn[time,] # *1e3
    # Force of infection
    FoI_vect <- C_M %*% (I_vect/pop_vect)
    new_infects <- lambda*S_vect*FoI_vect
    
    # derivatives
    dS_dt <- (-new_infects) + c(n_birth_year_n,rep(0,n_age-1)) + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
      (1/(d_age) + death_rates)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rates)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rates)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rates + k_TB_death)*I_vect
    #     print(c(lambda))
    # output
    if (model_type %in% "ode") {
    list(c(dS_dt,dLs_dt,dLf_dt,dI_dt)) } else {
      c(dS_dt,dLs_dt,dLf_dt,dI_dt) }
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# joint model of country of origin AND immigration

deriv_fast_slow_joint_CoB_domestic <- function(time, state_vars, pop_params, C_M) {
  with(pop_params,{
    # time-dep FoI
    # time-dep mortality
    # death_rates <- m_india_deaths_by_age[time,]
    if (time>n_switch_yr){
      lambda <- foi_init*vect_foi[time-n_switch_yr] # exp(-alpha_time*(time/t_max))
      death_rates <- m_india_deaths_by_age[time-n_switch_yr,]
      n_birth_year_n <- ann_births[time-n_switch_yr] } else {
        lambda <- foi_init*vect_foi[1]
        death_rates <- death_rate_1950
        n_birth_year_n <- birth_rate_pre1950[time]
      }
    
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    pop_vect <- m_pop_dyn[time,] # *1e3
    # Force of infection
    FoI_vect <- C_M %*% (I_vect/pop_vect)
    new_infects <- lambda*S_vect*FoI_vect
    
    # derivatives for CoB
    dS_dt <- (-new_infects) + c(n_birth_year_n,rep(0,n_age-1)) + 
      (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/(d_age) + death_rates)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rates)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rates)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rates + k_TB_death)*I_vect
    
    # domestic model: what happens in country of arrival?
    # inflow_vect +  rbind( 
    #   (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim],
    #   (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
    # I_vect <- state_vars[first_n_inds+3*n_age]
    Lsdom_vect <- state_vars[(1:n_dim)+4*n_age]
    Lfdom_vect <- state_vars[(1:n_dim)+4*n_age+n_dim]
    # volume inflows: L_s, L_f
    time_dom <- time - (sim_start_yr-data_start_year)
    if (time+sim_start_yr<data_start_year) {
      dLsdom_dt <- rep(0,n_dim)
      dLfdom_dt <- rep(0,n_dim)
    } else {
      total_inflow_t <- sapply(1:n_age, function(x) fcn_inflow_total_volumes[[x]](time))
      inflow_Ls_volume <- c(total_inflow_t*Ls_vect/pop_vect,rep(0,n_dim-n_age))
      inflow_Lf_volume <- c(total_inflow_t*Lf_vect/pop_vect,rep(0,n_dim-n_age))
      dLsdom_dt <- inflow_Ls_volume + (K_progr_slow+K_age+K_emigr+K_death) %*% Lsdom_vect
      dLfdom_dt <- inflow_Lf_volume + (K_progr_fast+K_age+K_emigr+K_death) %*% Lfdom_vect    
    }
    
    # output
    c(dS_dt,dLs_dt,dLf_dt,dI_dt,dLsdom_dt,dLfdom_dt)
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# country of origin model, with uniform FoI (no contact structure)
if (F) {
  deriv_fast_slow_latent_ext_FoI <- function(time, state_vars, pop_params) {
    with(pop_params,{
      # time-dep population size and agedistr
      pop_vect <- pop_dyn[time,]
      # time-dep FoI
      lambda <- foi_init*vect_foi[time]
      # exp(-alpha_time*(time/t_max))
      # time-dep mortality
      death_rates <- m_india_deaths_by_age[time,]
      
      # susceptible pop by age groups
      S_vect <- pop_vect*exp(-(alpha_age*((1:n_age)-1))*lambda )
      # output derivatives
      dLs_dt <- lambda*(1-p_F)*S_vect + (1/d_age)*c(0,state_vars[1:(n_age-1)]) - 
        (sigma_S + (1/d_age) + death_rates)*state_vars[1:n_age]
      dLf_dt <- lambda*p_F*S_vect + (1/d_age)*c(0,state_vars[(1:(n_age-1))+n_age]) - 
        (sigma_F + (1/d_age) + death_rates)*state_vars[(1:n_age)+n_age]
      # output
      return(c(dLs_dt,dLf_dt))
    })
  }
}

## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# population structure for CoB (eg. India)

# cntr_orig_params$sim_start_yr <- 1881
# cntr_orig_params$agestr_data_start_yr <- 1950
# cntr_orig_params$n_switch_yr <- cntr_orig_params$agestr_data_start_yr - 
#     cntr_orig_params$sim_start_yr
# cntr_orig_params$death_rate_1950 <- c(v_death_stat)
# cntr_orig_params$birth_rate_pre1950

deriv_pop_struct <- function(time, state_vars, pop_params) {
  with(pop_params,{
    if (time>n_switch_yr){
      death_rates <- m_india_deaths_by_age[time-n_switch_yr,] 
      n_birth_year_n <- ann_births[time-n_switch_yr] } else {
      death_rates <- death_rate_1950
      n_birth_year_n <- birth_rate_pre1950[time]
    }
    dN_dt <- c(n_birth_year_n,rep(0,n_age-1)) + (1/d_age)*c(0,state_vars[1:(n_age-1)]) - 
      (1/(d_age) + death_rates)*state_vars
    return(c(dN_dt)) })
}

## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# # running demogr dynamics backwards
# #
# # try with backward running ODE
# # (this doesnt work bc there are instabilities due to non-stationary deaths)
# if (F) {
# deriv_backward_pop_dyn <- function(time, state_vars, parms) {
#   n_dim <- length(state_vars)
#   # birth_per_yr, death_per_yr,
#   with(as.list(parms), {
#     dx_dt <- -c(birth_per_yr[ceiling(time)],rep(0,n_dim-1)) + 
#       (death_per_yr + rep(1/d_age,n_age) )*state_vars -
#       rep(1/d_age,n_age)*c(0,state_vars[1:(n_dim-1)])
#     list(dx_dt) })
# }
# # solve
# if (F) {
# xx <- ode(y=cntr_orig_params$m_india_agestruct[1,]*1e3,
#           times=seq.default(1/365,70,by=1/365),
#           func=deriv_backward_pop_dyn,
#           parms=list(n_age=cntr_orig_params$n_age,d_age=cntr_orig_params$d_age,
#                      birth_per_yr=rev(n_birth_hist),
#                      death_per_yr=cntr_orig_params$m_india_deaths_by_age[1,]) )
# }
# }
# 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# if (F) {
#   
#   # back-calculate age-structure 
#   n_birth_hist <- india_historical_popul$pop_n*births_approx$y[
#       births_approx$x %in% min(births_approx$x):1949]
#   t_step <-1/52
#   t_span <- 1:(length(min(india_crude_birth_rate_hist$year):1949)/t_step)
#   back_calc_pop <- matrix(0,nrow=length(t_span),
#                           ncol=cntr_orig_params$n_age)
#   interpol_births <- approx(x=1:length(n_birth_hist),y=n_birth_hist,
#                             xout=seq.default(0,length(n_birth_hist),by=t_step))$y
#   for (k_backyr in t_span) {
#     current_row_ind <- nrow(back_calc_pop)-k_backyr+1
#     if (k_backyr==1) {
#       last_pop_vect <- cntr_orig_params$m_india_agestruct[1,]*1e3 } else {
#         last_pop_vect <- back_calc_pop[current_row_ind+1,] }
#     # invert matrix
#     back_calc_pop[current_row_ind,] <- solve(diag(cntr_orig_params$n_age) + t_step*K_age - 
#                             t_step*diag(cntr_orig_params$m_india_deaths_by_age[1,]) ) %*% matrix(
#                             last_pop_vect - t_step*c(interpol_births[current_row_ind],
#                                         rep(0,cntr_orig_params$n_age-1)), ncol=1)
#   }
#   # this leads to instabilities...
#   plot(back_calc_pop[nrow(back_calc_pop),],type = "b"); 
#   lapply(nrow(back_calc_pop):(nrow(back_calc_pop)-50), 
#          function(x) lines(back_calc_pop[x,],col="blue"))
#   
# }

## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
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
