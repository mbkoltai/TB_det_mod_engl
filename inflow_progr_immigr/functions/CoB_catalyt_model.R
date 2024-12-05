########################## ########################## ##########################
# optimisation

tic(); ll <- fcn_calc_joint_params_all_groups(
  joint_params=joint_CoB_UK_params,
  fit_params=l_singlerun_params,
  list_cntr_spec_params=l_cntr_spec_params,
  list_ets_all_cntrs=l_data$l_ets_plot_multi_cntr, # l_ets_truncated, 
  flag_reshape=F); toc()

# Negative log-likelihood function
fcn_neg_logLLH <- function(fit_params, other_params) {
  # Update parameters in l_params with input params
  
  l_params <- unlist(lapply(other_params$joint_pars$all_adj_params, 
          function(x) if (grepl("foi",x)) {rep(1,4)} else {1}) )
  names(l_params) <- unlist(lapply(other_params$joint_pars$all_adj_params, 
          function(x) if (grepl("foi",x)) {rep(x,4)} else {x}) )
  names(l_params)[grepl("foi",names(l_params))] <- paste0("foi_init.",
                                      names(other_params$l_cntr_spec_params))
  
  l_params[names(fit_params)] <- fit_params
  names_fixed_par <- names(unlist(other_params$joint_pars$fixed_param_vals))
  l_params[names_fixed_par] <- unlist(other_params$joint_pars$fixed_param_vals)
  
  print(signif(fit_params,3))
  
  l_params <- create_named_fit_param_list(
      par_vals = l_params, cntr_names=names(other_params$l_cntr_spec_params))
  
  # Calculate joint parameters
  ll <- fcn_calc_joint_params_all_groups(
          joint_params=other_params$joint_pars,
          fit_params=l_params,
          list_cntr_spec_params=other_params$l_cntr_spec_params,
          list_ets_all_cntrs=other_params$ets_data, # l_ets_truncated, 
          flag_reshape=F)
  # Sum and negate log-likelihoods (for minimization)
  LLH_val <- (-sum(unlist(lapply(ll, `[[`, "LLH"))))
  print(round(LLH_val))
  return(LLH_val)
}

# calc LLH
tic()
fcn_neg_logLLH(fit_params = unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names]),
               other_params = list("joint_pars"=joint_CoB_UK_params, 
                            "l_cntr_spec_params"=l_cntr_spec_params,
                            "ets_data"=l_data$l_ets_plot_multi_cntr) )
toc()

 # Perform optimization
optim_result <- optim(
    par = unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names])[1:2],
    # unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names])
    fn = fcn_neg_logLLH,
    other_params = list("joint_pars"=c(joint_CoB_UK_params[names(joint_CoB_UK_params) != "fixed_param_vals"],
                list("fixed_param_vals"=c(
                  joint_CoB_UK_params$fixed_param_vals,
                  as.list(unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names])[3:4]),
                  list("foi_init"=l_singlerun_params$foi_init)) ) ), 
                            "l_cntr_spec_params"=l_cntr_spec_params,
                            "ets_data"=l_data$l_ets_plot_multi_cntr),
    method = c("BFGS","L-BFGS-B")[2],
    lower = c(p_F=1e-3,sigma_F=1e-3), # ,slowprogr_baseval=1e-5,slow_progr_expdep=1e-5),
    upper = c(p_F=0.99,sigma_F=3), # ,slowprogr_baseval=1,slow_progr_expdep=1),
    control = list(
    maxit = 1000,  # increase max iterations
    trace = 1 # ,     # print optimization progress
    # abstol = 1e-8  # absolute convergence tolerance
  )
  )

# loop
# local({
llh_vals <- list()
for (k_var in 1:50) {
    l_singlerun_params$p_F = seq.default(0.08,0.25,length.out = 50)[k_var]
  llh_vals[[k_var]] <- list(llh=fcn_neg_logLLH(fit_params = 
      unlist(l_singlerun_params[joint_CoB_UK_params$fit_param_names]),
               other_params = list("joint_pars"=joint_CoB_UK_params, 
                            "l_cntr_spec_params"=l_cntr_spec_params,
                            "ets_data"=l_data$l_ets_plot_multi_cntr)), 
    p_F=l_singlerun_params$p_F)
}

llh_vals %>% bind_rows() %>% ggplot(aes(x=p_F,y=llh)) + 
  geom_line() + geom_point() +
  theme_bw()


# FoI time trend
    # if (exists("vect_foi")) {
    #   if (length(vect_foi)>1) {
    #     foi_t = vect_foi[ifelse(t_round<=n_switch_yr,
    #                             1, min(t_round-n_switch_yr,length(vect_foi)))] 
    #   } else { foi_t=1 }
    # } else { foi_t=1 }

########################## ########################## ##########################
########################## ########################## ##########################
# function

# catalytic model
dde_seir_catal_CoB <- function(state_vars, parms,t_round=1) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    # S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds]
    Lf_vect <- state_vars[first_n_inds+n_age]
    I_vect <- state_vars[first_n_inds+2*n_age]
    R_vect <- state_vars[first_n_inds+3*n_age]
    
    # vector of ages-spec death rates
    death_rate=m_death_rates[t_round,]
    # population
    pop_vect <- CoB_pop_dyn[imm_flow_sim_start_yr-CoB_pop_start_year+t_round,]
    # susceptibles
    S_prop <- pop_vect*exp( -(1:n_age)*susc_coeff*(C_M %*% rep(1,n_age)) )
    # vector of new infections
    new_infects <- foi_init*S_prop*(C_M %*% rep(1,n_age) ) # %*% (vect_infness*I_vect/pop_vect)
    # print(round(new_infects))
    
    # derivatives
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # message(c(ann_births_before_1950[t_round]))
    # output
    c(dLs_dt,dLf_dt,dI_dt,dR_dt)
  })
}

# dynamic susceptibles but no feedback
dde_seir_CoB_no_FB <- function(t_round, state_vars, parms) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect

    # vector of new infections
    new_infects <- foi_init*S_vect*(C_M %*% rep(1,n_age)) # (vect_infness*I_vect/pop_vect)
    # vector of ages-spec death rates
    death_rate=m_death_rates[t_round,]
    
    # derivatives
    dS_dt <- c(birth_rate[t_round],rep(0,n_age-1)) - new_infects + 
      (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # message(c(ann_births_before_1950[t_round]))
    # output
    c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
  })
}


# param list
l_dde_seir_catal_CoB <- c(joint_CoB_UK_params[c("d_age","n_age","vect_infness")],
                          joint_CoB_UK_params$fixed_param_vals[c("k_TB_death","k_recov")],
                          l_singlerun_params[setdiff(joint_CoB_UK_params$fit_param_names,
                            c("sigma_S","foi_init"))],
                          list(sigma_S=with(l_singlerun_params,
                                      slowprogr_baseval*exp(
                                        slow_progr_expdep*(0:(joint_CoB_UK_params$n_age-1)))),
                            susc_coeff=0.1,
                            foi_init=0.1,
                            birth_rate=l_cntr_spec_params$India$ann_births_from_1950,
                            m_death_rates=l_cntr_spec_params$India$m_CoB_deaths_by_age,
                            CoB_pop_dyn=l_cntr_spec_params$India$CoB_pop_dyn,
                            C_M=l_cntr_spec_params$India$cont_matr,
                            imm_flow_sim_start_yr=joint_CoB_UK_params$imm_flow_sim_start_yr,
                            CoB_pop_start_year=joint_CoB_UK_params$CoB_pop_start_year) )

# initial guess
l_dde_seir_catal_CoB$init_guess_exp <- with(
  c(joint_CoB_UK_params,foi_init=l_dde_seir_catal_CoB$foi_init),
  list(S=exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[1]),    # S
       Ls=1-exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[2]), # Ls
       Lf=rep(foi_init*scaling_fact_initguess[3],n_age),            # Lf
       I=rep(foi_init*scaling_fact_initguess[4],n_age),             # I
       R=1-exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[5]))) # R
# proportions should sum to 1 for all age groups
l_dde_seir_catal_CoB$k_pop_norm <- unlist(lapply(1:joint_CoB_UK_params$n_age, 
            function(k) sum(unlist(lapply(l_dde_seir_catal_CoB$init_guess_exp, 
              function(x) x[k])) )))
    # print(unlist(lapply(1:n_age, function(k) sum(unlist(lapply(init_guess_exp, function(x) x[k]))))))
l_dde_seir_catal_CoB$init_guess_exp <- lapply(l_dde_seir_catal_CoB$init_guess_exp, 
  function(x) x/l_dde_seir_catal_CoB$k_pop_norm)
# PLOT init cond
par(mfrow=c(2,3)); sapply(1:5, function(k) 
  plot(l_dde_seir_catal_CoB$init_guess_exp[[k]],ylab="pop"))    

###
# stationary popul
if (F) {
stat_pop_init <- c( -solve(l_alg_sol$K_age_CoB + diag(-l_alg_sol$death_rate)) %*% c(
      l_alg_sol$birth_rate, rep(0,n_age-1)) )
}

# try dde fcn
xx = dde_seir_catal_CoB(# t_round = 1,
  state_vars = unlist(l_dde_seir_catal_CoB$init_guess_exp[2:5])*rep(l_cntr_spec_params$India$CoB_pop_dyn[
                    with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4), 
  parms = l_dde_seir_catal_CoB)
# alg sol
# l_dde_seir_catal_CoB$foi_init=0.1
l_dde_seir_catal_CoB$susc_coeff=1/10
l_dde_seir_catal_CoB$foi_init=1/100
round(nleqslv(
        x=round(unlist(l_dde_seir_catal_CoB$init_guess_exp[2:5])*rep(l_cntr_spec_params$India$CoB_pop_dyn[
                    with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4)), 
        fn=dde_seir_catal_CoB, jac=NULL,
        parms=l_dde_seir_catal_CoB)$x,2)

# matrix of solutions
dde_sol <- matrix(0,
  nrow=1+with(joint_CoB_UK_params,sim_end_yr-imm_flow_sim_start_yr)/joint_CoB_UK_params$t_step_CoB,
  ncol=4*joint_CoB_UK_params$n_age)
dde_sol[1,] <- unlist(l_dde_seir_catal_CoB$init_guess_exp[c("Ls","Lf","I","R")])*
                  rep(l_cntr_spec_params$India$CoB_pop_dyn[
                    with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4)
dde_sol_stat <- matrix(0,  nrow=2e3,  ncol=4*joint_CoB_UK_params$n_age)
dde_sol_stat[1,] <- dde_sol[1,] 
# run at one time-point
for (t_k in 2:nrow(dde_sol_stat)) {
  dde_sol_stat[t_k,] = dde_sol_stat[t_k-1,] + 
    joint_CoB_UK_params$t_step_CoB*dde_seir_catal_CoB(
              t_round = 2,
              state_vars = dde_sol_stat[t_k-1,],
              parms = l_dde_seir_catal_CoB )
}

matplot(1:nrow(dde_sol_stat),dde_sol_stat[,(1:36)+36*0]/1e6,type="l",lty=1,ylab="mill")
par(mfrow=c(2,2)); with(joint_CoB_UK_params, sapply(1:4, function(x) 
  plot(tail(round(dde_sol_stat),1)[(1:n_age)+n_age*(x-1)]/1e6,ylab="pop",type="b")))

# run catalyt model fwd in time
l_dde_seir_catal_CoB$susc_coeff=1/100
l_dde_seir_catal_CoB$foi_init=1
for (t_k in 2:nrow(dde_sol)) {
  dde_sol[t_k,] = dde_sol[t_k-1,] + joint_CoB_UK_params$t_step_CoB*dde_seir_catal_CoB(
              t_round = ceiling(t_k*joint_CoB_UK_params$t_step_CoB),
              state_vars = dde_sol[t_k-1,],
              parms = l_dde_seir_catal_CoB )
}

# plot abs numbers
if (F) {
par(mfrow=c(2,2)); sapply(1:4, function(i) 
  plot(tail(round(dde_sol),1)[(36*(i-1)+1):(36*i)],ylab="pop"))
}

# calc prevalence
local({
nn <- dde_sol[seq(1, nrow(dde_sol), by=4),] / do.call(cbind, 
  replicate(4, tail(l_cntr_spec_params$India$CoB_pop_dyn,1+with(joint_CoB_UK_params,
                            sim_end_yr-imm_flow_sim_start_yr)), simplify=FALSE)) 
# %>%  as.data.frame() %>% 
do.call(rbind,
  with(joint_CoB_UK_params, lapply(1:4, function(x) nn[,(x-1)*n_age+(1:n_age)] %>%
      as.data.frame() %>% mutate(time=1950:2020, var=c("Ls","Lf","I","R")[x]) ))) %>%
  pivot_longer(!c(time,var),names_to = "agegr") %>% 
  mutate(agegr=as.numeric(gsub("V","",agegr))) %>%
ggplot(aes(x=time,y=value,group=agegr,colour = agegr)) + 
  facet_wrap(~var,scales = "free_y") +
  geom_line() + 
  theme_bw() + joint_CoB_UK_params$standard_theme
})

# run linear model in time
dde_sol_no_FB <- matrix(0,
  nrow=1+with(joint_CoB_UK_params,sim_end_yr-imm_flow_sim_start_yr)/joint_CoB_UK_params$t_step_CoB,
  ncol=5*joint_CoB_UK_params$n_age)
dde_sol_no_FB[1,] <- unlist(l_dde_seir_catal_CoB$init_guess_exp)*
                  rep(l_cntr_spec_params$India$CoB_pop_dyn[
                    with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],5)

for (t_k in 2:nrow(dde_sol_no_FB)) {
  dde_sol_no_FB[t_k,] = dde_sol_no_FB[t_k-1,] + 
    joint_CoB_UK_params$t_step_CoB*dde_seir_CoB_no_FB(
              t_round = ceiling(t_k*joint_CoB_UK_params$t_step_CoB),
              state_vars = dde_sol_no_FB[t_k-1,],
              parms = l_dde_seir_catal_CoB )
}

if (F) {
par(mfrow=c(2,3)); with(joint_CoB_UK_params, sapply(1:5, function(x) 
  plot(tail(dde_sol_no_FB,1)[(1:n_age)+(x-1)*n_age]/1e6,ylab="pop",type="b")))
}

# PLOT
local({
nn <- dde_sol_no_FB[seq(1, nrow(dde_sol_no_FB), by=4),] / do.call(cbind, 
  replicate(5, tail(l_cntr_spec_params$India$CoB_pop_dyn,1+with(joint_CoB_UK_params,
                            sim_end_yr-imm_flow_sim_start_yr)), simplify=FALSE)) 
# %>%  as.data.frame() %>% 
do.call(rbind,
  with(joint_CoB_UK_params, lapply(1:5, 
    function(x) nn[,(x-1)*n_age+(1:n_age)] %>%
      as.data.frame() %>% 
      mutate(time=1950:2020,
             var=names(l_dde_seir_catal_CoB$init_guess_exp)[x]) ))) %>%
  pivot_longer(!c(time,var),names_to = "agegr") %>% 
  mutate(agegr=as.numeric(gsub("V","",agegr))) %>%
ggplot(aes(x=time,y=value,group=agegr,colour = agegr)) + 
  facet_wrap(~var,scales = "free_y") +
  geom_line() + 
  theme_bw() + joint_CoB_UK_params$standard_theme

par(mfrow=c(2,3)); with(joint_CoB_UK_params, sapply(1:5, function(x) 
  plot(100*tail(nn,1)[(1:n_age)+(x-1)*n_age],
      main=names(l_dde_seir_catal_CoB$init_guess_exp)[x],
    ylab="% pop",type="b")))
})

# do they sum to 1?
plot(sapply(1:36, 
  function(x) sum(c(tail(dde_sol_no_FB[seq(1, nrow(dde_sol_no_FB), by=4),] / do.call(cbind, 
  replicate(5, tail(l_dde_seir_catal_CoB$CoB_pop_dyn,1+with(joint_CoB_UK_params,
                sim_end_yr-imm_flow_sim_start_yr)),simplify=F)),1))[x+(0:4)*36]) ),
  type="b",ylim=c(0.9,1.1))
abline(h=1,col="red")

matrix(unlist(lapply(lapply(1:36, function(x) x+(0:4)*36), 
    function(n_cols) rowSums(
( dde_sol_no_FB[seq(1,nrow(dde_sol_no_FB),by=4),] / do.call(cbind, 
  replicate(5, tail(l_dde_seir_catal_CoB$CoB_pop_dyn,1+with(joint_CoB_UK_params,
                sim_end_yr-imm_flow_sim_start_yr)),simplify=F)) )[,n_cols]))), ncol=36, byrow=FALSE) %>%
  as.data.frame() %>% 
  rownames_to_column(var="year") %>% pivot_longer(!year,names_to = "age") %>%
  mutate(year=as.numeric(year),age=as.numeric(gsub("V","",age))) %>%
ggplot(aes(x=year,y=value,group=age,color=age)) + 
  geom_line() + theme_minimal()



# do.call(cbind, replicate(5, 
#   matrix(unlist(lapply(lapply(1:36, function(x) x+(0:4)*36), 
#     function(n_cols) rowSums(dde_sol_no_FB[seq(1,nrow(dde_sol_no_FB),by=4),n_cols]))),
#     ncol=36, byrow=FALSE),simplify=F))