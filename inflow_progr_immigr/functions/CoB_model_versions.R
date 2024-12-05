# linearising the CoB model


# dynamic susceptibles but no feedback by [I], 
# so rate of new infections is proportional to S_i*(number of contacts of age group i)
dde_seir_CoB_linear <- function(t_round, state_vars, parms) {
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
    new_infects <- foi_init*S_vect*(C_M %*% (rep(1,n_age)*vect_infness) ) # (vect_infness*I_vect/pop_vect)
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
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - 
                (1/d_age + death_rate)*R_vect

    # output
    c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
  })
}

# algebr solver
solve_algebr_CoB_lin <- function(state_vars, parms) {
  
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I;R]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
    # vector of new infections
    new_infects <- foi_init*S_vect*(cont_matr %*% (vect_infness*rep(1,n_age)))
    # derivatives
    dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
      (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # output
    c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
  })
}

# param list
# shld infectiousness be uniform or age-dep?
if (F) {
joint_CoB_UK_params$vect_infness <- list(
  rep(1,36),
  with(list( xval=0:(joint_CoB_UK_params$n_age-1), ymin=1/20,x_half=8,k=4),
      ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k)) )[[1]]
}


# concat parameters into a list
l_dde_simplif_CoB <- with(list(l_singlerun_params=create_named_fit_param_list(
  par_vals = c(0.21,0.25,0.002,0.04,
               0.5, 0,  # k_recov, k_TB_death
               0.5,0.2,0.18,0.3), 
  par_names = joint_CoB_UK_params$all_adj_params,
  cntr_names=names(l_cntr_spec_params))), 
  c(joint_CoB_UK_params[c("d_age","n_age","vect_infness")],
                       joint_CoB_UK_params$fixed_param_vals[c("k_TB_death","k_recov")],
                          l_singlerun_params[setdiff(joint_CoB_UK_params$fit_param_names,
                            c("sigma_S","foi_init"))],
                          list(sigma_S=with(l_singlerun_params,
                                      slowprogr_baseval*exp(
                                        slow_progr_expdep*(0:(joint_CoB_UK_params$n_age-1)))),
                            susc_coeff=0.1,
                            foi_init=0.02,
                            birth_rate=l_cntr_spec_params$India$ann_births_from_1950,
                            m_death_rates=l_cntr_spec_params$India$m_CoB_deaths_by_age,
                            CoB_pop_dyn=l_cntr_spec_params$India$CoB_pop_dyn,
                            C_M=l_cntr_spec_params$India$cont_matr,
                            imm_flow_sim_start_yr=joint_CoB_UK_params$imm_flow_sim_start_yr,
                            CoB_pop_start_year=joint_CoB_UK_params$CoB_pop_start_year) )
)

# initial guess
# l_dde_simplif_CoB$foi_init=0.01
l_dde_simplif_CoB$init_guess_exp <- fcn_init_guess_from_FoI(
  joint_pars = joint_CoB_UK_params,foi_init_val = l_dde_simplif_CoB$foi_init)
# # PLOT init guess
par(mfrow=c(2,3)); sapply(1:5, function(k)
  plot(100*l_dde_simplif_CoB$init_guess_exp[[k]],ylab="% pop",type="b",
       main=names(l_dde_simplif_CoB$init_guess_exp)[[k]]) )


### ### ### ### ### ### ### 
# solve for stationary sol algebrly
# stationary popul (matrix inversion)
l_dde_simplif_CoB$stat_pop_init <- with(joint_CoB_UK_params, c(
  -solve(K_age_CoB + diag(-l_dde_simplif_CoB$m_death_rates[1,])) %*% c(
    l_cntr_spec_params$India$ann_births_from_1950[1], rep(0,n_age-1)) ) )
# SOLVE
l_dde_simplif_CoB$nonlin_stat_sol <- nleqslv(
  x=with(l_dde_simplif_CoB,unlist(init_guess_exp)*rep(stat_pop_init,length(init_guess_exp))), 
  fn=solve_algebr_CoB_nonlin, jac=NULL, 
  c(l_dde_simplif_CoB[!grepl("C_M|foi_init|birth_rate|m_death_rates|CoB_pop_dyn",names(l_dde_simplif_CoB))],
    list(foi_init=5,
    death_rate=l_dde_simplif_CoB$m_death_rates[1,],
    birth_rate=l_dde_simplif_CoB$birth_rate[1],
    cont_matr=l_dde_simplif_CoB$C_M)) )$x # %>% round(.,1)
# linear
l_dde_simplif_CoB$lin_stat_sol <- nleqslv(
  x=with(l_dde_simplif_CoB,unlist(init_guess_exp)*rep(stat_pop_init,length(init_guess_exp))), 
  fn=solve_algebr_CoB_lin, jac=NULL, 
  c(l_dde_simplif_CoB[!grepl("C_M|foi_init|birth_rate|m_death_rates",names(l_dde_simplif_CoB))],
    list(foi_init=l_dde_simplif_CoB$foi_init,
         death_rate=l_dde_simplif_CoB$m_death_rates[1,],
         birth_rate=l_dde_simplif_CoB$birth_rate[1],
         cont_matr=l_dde_simplif_CoB$C_M)) )$x # %>% round(.,1)
# as % of each age group' (tota)'s total popul
l_dde_simplif_CoB$lin_stat_sol_prop_pop <- with(l_dde_simplif_CoB,unlist(lapply(1:5, function(k) 
  lin_stat_sol[(k-1)*36+(1:36)]/colSums( matrix(lin_stat_sol,ncol=36,byrow=T)))) )


# PLOT stationary sol (% of each age group pop)
par(mfrow=c(2,3)); sapply(1:5, function(k)
  plot(100*l_dde_simplif_CoB$lin_stat_sol[(k-1)*36+(1:36)]/colSums(
              matrix(l_dde_simplif_CoB$lin_stat_sol,ncol=36,byrow=T)),
       ylab="% pop",type="b",
       main=names(l_dde_simplif_CoB$init_guess_exp)[[k]]) )

par(mfrow=c(2,3)) # Arrange plots in a 2x3 grid
with(joint_CoB_UK_params,
     sapply(1:5, function(x) {
       # Plot the first row of data
       plot(100*unlist(l_dde_simplif_CoB$init_guess_exp)[(1:n_age)+(x-1)*n_age],
            xlab="Age Groups", ylab="% pop", # 
            main=names(l_dde_simplif_CoB$init_guess_exp)[x],
            ylim=range(100*c(l_dde_simplif_CoB$lin_stat_sol[(1:n_age)+(x-1)*n_age]/colSums(
              matrix(l_dde_simplif_CoB$lin_stat_sol,ncol=36,byrow=T)),
                         unlist(l_dde_simplif_CoB$init_guess_exp)[(1:n_age)+(x-1)*n_age])))
       # Add the last row of data as red lines
       lines(100*l_dde_simplif_CoB$lin_stat_sol[(1:n_age)+(x-1)*n_age]/colSums(
         matrix(l_dde_simplif_CoB$lin_stat_sol,ncol=36,byrow=T)),col="blue")
     })   )


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dynamic simulation

# create empty matrix
dde_sol_lin <- with(joint_CoB_UK_params,matrix(0,
                        nrow=1+(sim_end_yr-imm_flow_sim_start_yr)/t_step_CoB,
                        ncol=length(l_dde_simplif_CoB$init_guess_exp)*n_age))
# 1st row: init cond
dde_sol_lin[1,] <- with(joint_CoB_UK_params,l_dde_simplif_CoB$lin_stat_sol_prop_pop*
            rep(l_cntr_spec_params$India$CoB_pop_dyn[imm_flow_sim_start_yr-CoB_pop_start_year,],
                            length(var_types)))

# RUN linear model
# for (t_k in 2:nrow(dde_sol_lin)) { # }
tic()
walk(2:nrow(dde_sol_lin), ~ {
  dde_sol_lin[.x,] <<- dde_sol_lin[.x-1,] + 
    joint_CoB_UK_params$t_step_CoB*dde_seir_CoB_linear(
      t_round=ceiling(.x*joint_CoB_UK_params$t_step_CoB),
      state_vars=dde_sol_lin[.x-1,],
      parms = l_dde_simplif_CoB ) }   )
toc()

# run nonlin model
dde_sol_nonlin <- dde_sol_lin
tic()
walk(2:nrow(dde_sol_lin), ~ {
  dde_sol_nonlin[.x,] <<- dde_sol_nonlin[.x-1,] + 
    joint_CoB_UK_params$t_step_CoB*dde_seir_CoB(
      t_round=ceiling(.x*joint_CoB_UK_params$t_step_CoB),
      state_vars=dde_sol_nonlin[.x-1,],
      parms = c(l_dde_simplif_CoB[!grepl("foi",names(l_dde_simplif_CoB))],
                foi_init=5) ) }   )
toc()

# plot 1st/last time point of dynamic sol
if (F) {
par(mfrow=c(2,3)) # Arrange plots in a 2x3 grid
with(joint_CoB_UK_params,
    sapply(1:5, function(x) {
    # Plot the first row of data
    plot(head(dde_sol_lin, 1)[(1:n_age)+(x-1)*n_age]/1e6,
           xlab="Age Groups", ylab="Population", # 
        main=names(l_dde_simplif_CoB$init_guess_exp)[x],
        ylim=range(dde_sol_lin[c(1,nrow(dde_sol_lin)),(1:n_age)+(x-1)*n_age]/1e6) )
    # Add the last row of data as red lines
    lines(tail(dde_sol_lin, 1)[(1:n_age)+(x-1)*n_age]/1e6,col="blue")
    lines(tail(dde_sol_nonlin, 1)[(1:n_age)+(x-1)*n_age]/1e6,col="red")
    })   )
}

# PLOT prevalence of each compartm by ageg groups
local({
df_age_prev_lin <- fcn_calc_agespec_prev_comp_model(
              df_input = dde_sol_lin,n_comp=5,n_age=36,
              row_inds = seq(1,nrow(dde_sol_lin),by=4))

# plot dyn
if (F) {
do.call(rbind,
  with(joint_CoB_UK_params, lapply(1:5, 
    function(x) df_age_prev_lin[,(x-1)*n_age+(1:n_age)] %>%
      as.data.frame() %>% 
      mutate(time=1950:2020,
             var=names(l_dde_simplif_CoB$init_guess_exp)[x]) ))) %>%
  pivot_longer(!c(time,var),names_to = "agegr") %>% 
  mutate(agegr=as.numeric(gsub("V","",agegr))) %>%
ggplot(aes(x=time,y=value,group=agegr,colour = agegr)) + 
  facet_wrap(~var,scales = "free_y") +
  geom_line() + 
  theme_bw() + joint_CoB_UK_params$standard_theme
}

par(mfrow=c(2,3))
with(joint_CoB_UK_params, sapply(1:5, function(x)
  plot(100*tail(df_age_prev_lin,1)[(1:n_age)+(x-1)*n_age],
      main=names(l_dde_simplif_CoB$init_guess_exp)[x],
    ylab="% pop",type="b")))
})

# do they sum to 1? (at last timepoint)
plot(sapply(1:36, 
  function(x) sum(c(tail(fcn_calc_agespec_prev_comp_model(
    df_input = dde_sol_lin,n_comp=5,n_age=36,
    row_inds = seq(1,nrow(dde_sol_lin),by=4)),1))[x+(0:4)*36]) ),
  type="b",ylim=c(0.75,1.25),ylab="of total")
abline(h=1,col="red")

# dynamically, compared to hist estimates
matrix(unlist(lapply(lapply(1:36, function(x) x+(0:4)*36), 
    function(n_cols) rowSums(
( dde_sol_lin[seq(1,nrow(dde_sol_lin),by=4),] / do.call(cbind, 
  replicate(5, tail(l_dde_simplif_CoB$CoB_pop_dyn,1+with(joint_CoB_UK_params,
                sim_end_yr-imm_flow_sim_start_yr)),simplify=F)) )[,n_cols]))),
                ncol=36, byrow=FALSE) %>%
  as.data.frame() %>% 
  rownames_to_column(var="year") %>% pivot_longer(!year,names_to = "age") %>%
  mutate(year=as.numeric(year),age=as.numeric(gsub("V","",age))) %>%
ggplot(aes(x=year,y=value,group=age,color=age)) + 
  geom_line() + theme_minimal()

# sum by age groups
# do.call(cbind, replicate(5,
#   matrix(unlist(lapply(lapply(1:36, function(x) x+(0:4)*36),
#     function(n_cols) rowSums(dde_sol_lin[seq(1,nrow(dde_sol_lin),by=4),n_cols]))),
#     ncol=36, byrow=FALSE),simplify=F))


# try dde fcn
# catalytic model
# dde_seir_catal_CoB <- function(state_vars, parms,t_round=1) {
#   with(parms,{
#     # state variable indices stacked: [S;Ls;Lf;I]
#     first_n_inds <- 1:n_age
#     # S_vect <- state_vars[first_n_inds]
#     Ls_vect <- state_vars[first_n_inds]
#     Lf_vect <- state_vars[first_n_inds+n_age]
#     I_vect <- state_vars[first_n_inds+2*n_age]
#     R_vect <- state_vars[first_n_inds+3*n_age]
#     
#     # vector of ages-spec death rates
#     death_rate=m_death_rates[t_round,]
#     # population
#     pop_vect <- CoB_pop_dyn[imm_flow_sim_start_yr-CoB_pop_start_year+t_round,]
#     # susceptibles
#     S_prop <- pop_vect*exp( -(1:n_age)*susc_coeff*(C_M %*% rep(1,n_age)) )
#     # vector of new infections
#     new_infects <- foi_init*S_prop*(C_M %*% rep(1,n_age) ) # %*% (vect_infness*I_vect/pop_vect)
#     # print(round(new_infects))
#     
#     # derivatives
#     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#       (sigma_S + (1/d_age) + death_rate)*Ls_vect
#     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#       (sigma_F + (1/d_age) + death_rate)*Lf_vect
#     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#       (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
#     dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
#     # message(c(ann_births_before_1950[t_round]))
#     # output
#     c(dLs_dt,dLf_dt,dI_dt,dR_dt)
#   })
# }

# xx = dde_seir_catal_CoB(# t_round = 1,
#   state_vars = unlist(l_dde_simplif_CoB$init_guess_exp[2:5])*rep(l_cntr_spec_params$India$CoB_pop_dyn[
#                     with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4), 
#   parms = l_dde_simplif_CoB)
# # alg sol
# # l_dde_simplif_CoB$foi_init=0.1
# l_dde_simplif_CoB$susc_coeff=1/10
# l_dde_simplif_CoB$foi_init=1/100
# round(nleqslv(
#         x=round(unlist(l_dde_simplif_CoB$init_guess_exp[2:5])*rep(l_cntr_spec_params$India$CoB_pop_dyn[
#                     with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4)), 
#         fn=dde_seir_catal_CoB, jac=NULL,
#         parms=l_dde_simplif_CoB)$x,2)
# 
# # matrix of solutions
# dde_sol <- matrix(0,
#   nrow=1+with(joint_CoB_UK_params,sim_end_yr-imm_flow_sim_start_yr)/joint_CoB_UK_params$t_step_CoB,
#   ncol=4*joint_CoB_UK_params$n_age)
# dde_sol[1,] <- unlist(l_dde_simplif_CoB$init_guess_exp[c("Ls","Lf","I","R")])*
#                   rep(l_cntr_spec_params$India$CoB_pop_dyn[
#                     with(joint_CoB_UK_params,imm_flow_sim_start_yr-CoB_pop_start_year),],4)
# dde_sol_stat <- matrix(0,  nrow=2e3,  ncol=4*joint_CoB_UK_params$n_age)
# dde_sol_stat[1,] <- dde_sol[1,] 
# # run at one time-point
# for (t_k in 2:nrow(dde_sol_stat)) {
#   dde_sol_stat[t_k,] = dde_sol_stat[t_k-1,] + 
#     joint_CoB_UK_params$t_step_CoB*dde_seir_catal_CoB(
#               t_round = 2,
#               state_vars = dde_sol_stat[t_k-1,],
#               parms = l_dde_simplif_CoB )
# }
# 
# matplot(1:nrow(dde_sol_stat),dde_sol_stat[,(1:36)+36*0]/1e6,type="l",lty=1,ylab="mill")
# par(mfrow=c(2,2)); with(joint_CoB_UK_params, sapply(1:4, function(x) 
#   plot(tail(round(dde_sol_stat),1)[(1:n_age)+n_age*(x-1)]/1e6,ylab="pop",type="b")))
# 
# # run catalyt model fwd in time
# l_dde_simplif_CoB$susc_coeff=1/100
# l_dde_simplif_CoB$foi_init=1
# for (t_k in 2:nrow(dde_sol)) {
#   dde_sol[t_k,] = dde_sol[t_k-1,] + joint_CoB_UK_params$t_step_CoB*dde_seir_catal_CoB(
#               t_round = ceiling(t_k*joint_CoB_UK_params$t_step_CoB),
#               state_vars = dde_sol[t_k-1,],
#               parms = l_dde_simplif_CoB )
# }
# 
# # plot abs numbers
# if (F) {
# par(mfrow=c(2,2)); sapply(1:4, function(i) 
#   plot(tail(round(dde_sol),1)[(36*(i-1)+1):(36*i)],ylab="pop"))
# }
# 
# # calc prevalence
# local({
# nn <- dde_sol[seq(1, nrow(dde_sol), by=4),] / do.call(cbind, 
#   replicate(4, tail(l_cntr_spec_params$India$CoB_pop_dyn,1+with(joint_CoB_UK_params,
#                             sim_end_yr-imm_flow_sim_start_yr)), simplify=FALSE)) 
# # %>%  as.data.frame() %>% 
# do.call(rbind,
#   with(joint_CoB_UK_params, lapply(1:4, function(x) nn[,(x-1)*n_age+(1:n_age)] %>%
#       as.data.frame() %>% mutate(time=1950:2020, var=c("Ls","Lf","I","R")[x]) ))) %>%
#   pivot_longer(!c(time,var),names_to = "agegr") %>% 
#   mutate(agegr=as.numeric(gsub("V","",agegr))) %>%
# ggplot(aes(x=time,y=value,group=agegr,colour = agegr)) + 
#   facet_wrap(~var,scales = "free_y") +
#   geom_line() + 
#   theme_bw() + joint_CoB_UK_params$standard_theme
# })

########################## ########################## ##########################
########################## ########################## ##########################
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

