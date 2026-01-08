l_fit_params$l_joint_fit_captions$x_sel="India"

ll = c(list(birth_rate=l_cntr_spec_params$India$ann_births_from_1950[1975-1950],
          death_rate=l_cntr_spec_params$India$m_CoB_deaths_by_age[1975-1950,],
          n_age=joint_CoB_UK_params$n_age, d_age=joint_CoB_UK_params$d_age,
          cont_matr=l_cntr_spec_params$India$cont_matr,
          foi_init=l_fit_params$foi_init$India,
          sigma_S=fcn_create_progr_vect_matr(
                      l_params=l_fit_params,
                      default_params=joint_CoB_UK_params)$sigma_S_vals),
       l_fit_params[1:5])
# change manually
ll$sigma_F

# stat pop
ll$stat_pop <- with(joint_CoB_UK_params, 
        c( -solve(K_age_CoB + 
             diag(-l_cntr_spec_params$India$m_CoB_deaths_by_age[data_start_year-agestr_data_start_yr,])) %*% c(
             l_cntr_spec_params$India$ann_births_from_1950[data_start_year-agestr_data_start_yr], rep(0,n_age-1)) ))
# INIT GUESS
ll$exp_init_guess <- lapply(with(joint_CoB_UK_params,list(
  exp(-(0:(n_age-1))*ll$foi_init*scaling_fact_initguess[1]), # S
  1 - exp(-(0:(n_age-1))*ll$foi_init*scaling_fact_initguess[2]), # Ls
  rep(ll$foi_init*scaling_fact_initguess[3],n_age), # Lf
  rep(ll$foi_init*scaling_fact_initguess[4],n_age), # I
  1 - exp(-(0:(n_age-1))*ll$foi_init*scaling_fact_initguess[5]))), function(x)  x) 
#
ll$k_pop_norm <- unlist(lapply(1:36, function(k) sum(unlist(lapply(ll$exp_init_guess, function(x) x[k]))  )))
# print(unlist(lapply(1:n_age, function(k) sum(unlist(lapply(init_guess_exp, function(x) x[k]))))))
ll$init_guess <- lapply(1:length(ll$exp_init_guess), function(x) ll$stat_pop*ll$exp_init_guess[[x]]/ll$k_pop_norm)
plot(unlist(ll$init_guess)) # lines(unlist(ll$init_guess),col="blue")
# l_cntr_spec_params$India$CoB_pop_dyn[95,]

# solve ODE
tic(); ll$sol_runsteady <- runsteady(y=unlist(ll$init_guess), func=deriv_seir_CoB_static_pop,time = c(0,1e3),ll); toc()
# solve algebr
tic(); ll$sol_alg <- nleqslv(x=unlist(ll$init_guess), fn=solve_algebr_CoB_static_pop,jac=NULL, ll)$x; toc()
# PLOT
plot(ll$sol_alg); lines(ll$sol_runsteady$y,col="blue")

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # solve for steady state algebraically
# algebr_CoB_static_pop <- function(state_vars, parms) {
#   with(parms,{
#     # state variable indices stacked: [S;Ls;Lf;I]
#     first_n_inds <- 1:n_age
#     S_vect <- state_vars[first_n_inds]
#     Ls_vect <- state_vars[first_n_inds+n_age]
#     Lf_vect <- state_vars[first_n_inds+2*n_age]
#     I_vect <- state_vars[first_n_inds+3*n_age]
#     R_vect <- state_vars[first_n_inds+4*n_age]
#     # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
#     pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
#     # vector of new infections
#     new_infects <- foi_init*S_vect*(contact_matr %*% (I_vect/pop_vect))
#     # derivatives
#     dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
#       (1/d_age + death_rate)*S_vect
#     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#       (sigma_S + (1/d_age) + death_rate)*Ls_vect
#     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#       (sigma_F + (1/d_age) + death_rate)*Lf_vect
#     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#       (k_recov + (1/d_age) + death_rate)*I_vect
#     dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
#     # output
#     c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
#   })
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # ODE with constant birth/death rate
# # deriv_seir_CoB_ODE_const_birth_death <- function(time, state_vars, parms) {
# #   with(parms,{
# #     # state variable indices stacked: [S;Ls;Lf;I]
# #     first_n_inds <- 1:n_age
# #     S_vect <- state_vars[first_n_inds]
# #     Ls_vect <- state_vars[first_n_inds+n_age]
# #     Lf_vect <- state_vars[first_n_inds+2*n_age]
# #     I_vect <- state_vars[first_n_inds+3*n_age]
# #     R_vect <- state_vars[first_n_inds+4*n_age]
# #     # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
# #     pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
# #     # vector of new infections
# #     new_infects <- foi_init*S_vect*(contact_matr %*% (I_vect/pop_vect))
# #     # derivatives
# #     dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
# #       (1/d_age + death_rate)*S_vect
# #     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
# #       (sigma_S + (1/d_age) + death_rate)*Ls_vect
# #     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
# #       (sigma_F + (1/d_age) + death_rate)*Lf_vect
# #     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
# #       (k_recov + (1/d_age) + death_rate)*I_vect
# #     dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
# #     # output
# #     list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))   })
# # }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# dde_seir_CoB_ODE <- function(t_round, state_vars, parms) {
#   with(parms,{
#     # state variable indices stacked: [S;Ls;Lf;I]
#     first_n_inds <- 1:n_age
#     S_vect <- state_vars[first_n_inds]
#     Ls_vect <- state_vars[first_n_inds+n_age]
#     Lf_vect <- state_vars[first_n_inds+2*n_age]
#     I_vect <- state_vars[first_n_inds+3*n_age]
#     R_vect <- state_vars[first_n_inds+4*n_age]
#     # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
#     pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
#     # FoI time trend
#     if (exists("vect_foi")) {
#     if (length(vect_foi)>1) {
#       foi_t = vect_foi[ifelse(t_round<=n_switch_yr,
#                 1, min(t_round-n_switch_yr,length(vect_foi)))] } 
#       } else { foi_t=1 }
#     
#     # vector of new infections
#     new_infects <- foi_init*foi_t*S_vect*(C_M %*% (I_vect/pop_vect))
#     # vector of ages-spec death rates
#     death_rate=m_death_rates[t_round,]
#     
#     # derivatives
#     dS_dt <- c(birth_rate[t_round],rep(0,n_age-1)) - new_infects + 
#       (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/d_age + death_rate)*S_vect
#     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#       (sigma_S + (1/d_age) + death_rate)*Ls_vect
#     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#       (sigma_F + (1/d_age) + death_rate)*Lf_vect
#     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#       (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
#     dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
#     # message(c(birth_rate_pre1950[t_round]))
#     # output
#     c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt)
#   })
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # RUN JOINT MODEL for ONE ETHN GROUP ---------------------
# # CoB solved as algebraic, then ODE/discrete, domestic dynamics as discrete system
# 
# run_joint_alg_dde_model <- function(l_pop_params) {
#   
#   # CoB dynamics
#   with(l_pop_params,{
#     # order of variables: S_vect, Ls_vect, Lf_vect, I_vect, R_vect
#     # solve for steady state in 1975
#     init_guess_exp <- list(
#       exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[1]), # S
#       1 - exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[2]), # Ls
#       rep(foi_init*scaling_fact_initguess[3],n_age), # Lf
#       rep(foi_init*scaling_fact_initguess[4],n_age), # I
#       1 - exp(-(0:(n_age-1))*foi_init*scaling_fact_initguess[5])) # R
#     
#     
#     # solve for steady state algebraically
#     # list for algebr solver
#     l_alg_sol <- l_pop_params[c("n_age","contact_matr","foi_init",
#                                 "k_recov","sigma_F","sigma_S","p_F","d_age")]
#     l_alg_sol$birth_rate <- ann_births_from1950[data_start_year-agestr_data_start_yr]
#     l_alg_sol$death_rate  <- c(m_CoB_deaths_by_age[data_start_year-agestr_data_start_yr,])
#     l_alg_sol$K_age = -diag(rep(1/d_age,n_age))
#     l_alg_sol$K_age[row(l_alg_sol$K_age) == col(l_alg_sol$K_age) + 1] <- 1/l_alg_sol$d_age
#     
#     stat_pop_1975 <- c( -solve(l_alg_sol$K_age + diag(-l_alg_sol$death_rate)) %*% c(
#                                       l_alg_sol$birth_rate, rep(0,n_age-1)) )
#     init_guess <- unlist( lapply(1:length(init_guess_exp), function(x) stat_pop_1975*init_guess_exp[[x]]) )
#     # this is the solution for stationary pop struct, but we need to re-apply it as %s to 1975 age structure
#     alg_sol <- nleqslv(x=init_guess, fn=algebr_CoB_static_pop,jac=NULL, l_alg_sol)$x
#     
#     # run ODE
#     if (CoB_model_type %in% "ode") {
#     CoB_dyn_sol <- ode(y=sum(pop_struct_1975)*alg_sol/sum(alg_sol),
#                    times=1:length(data_start_year:sim_end_yr), 
#                    func=deriv_seir_CoB_ODE, 
#                    parms=list(n_age=n_age, 
#                               d_age=d_age,
#                               foi_init=foi_init, 
#                               sigma_F=sigma_F,
#                               sigma_S=sigma_S,
#                               p_F=p_F,
#                               k_recov=k_recov,
#                               k_TB_death=k_TB_death,
#                               m_death_rates=m_CoB_deaths_by_age[-(1:(data_start_year-agestr_data_start_yr-1)),],
#                               birth_rate=ann_births_from1950[-(1:(data_start_year-agestr_data_start_yr-1))],
#                               C_M=contact_matr) )[,-1]
#     } else {
#       
#       dde_sol <- matrix(0,nrow = t_res*length(data_start_year:sim_end_yr), ncol=n_age*5)
#       dde_sol[1,] = sum(pop_struct_1975)*alg_sol/sum(alg_sol)
#       for (t_k in 2:nrow(dde_sol) ) {
#         deriv_dde <- (1/t_res)*dde_seir_CoB_ODE(t_round = ceiling(t_k/t_res),
#                     state_vars = dde_sol[t_k-1,],
#                     parms = list(n_age=n_age, d_age=d_age,
#                           foi_init=foi_init, 
#                           p_F=p_F, sigma_F=sigma_F, sigma_S=sigma_S,
#                           k_recov=k_recov,
#                           k_TB_death=k_TB_death,
#                           m_death_rates=m_CoB_deaths_by_age[-(1:(data_start_year-agestr_data_start_yr-1)),],
#                           birth_rate=ann_births_from1950[-(1:(data_start_year-agestr_data_start_yr-1))],
#                           C_M=contact_matr) )
#         dde_sol[t_k,] = dde_sol[t_k-1,] + deriv_dde
#       }
#       
#       CoB_dyn_sol = dde_sol[seq.default(1,nrow(dde_sol),t_res),]
#         
#     }
#     
#     # order of variables: 1) S_vect, 2) Ls_vect, 3) Lf_vect, I_vect, R_vect
#     m_cob_pop_age_struct <- matrix(unlist(lapply(1:n_age, function(x) 
#       rowSums(CoB_dyn_sol[,x+(0:4)*n_age]))),nrow=nrow(CoB_dyn_sol)) # 1+
#     # prevalence matrices
#     Ls_preval = CoB_dyn_sol[,n_age+(1:n_age)]/m_cob_pop_age_struct # 
#     Lf_preval = CoB_dyn_sol[,2*n_age+(1:n_age)]/m_cob_pop_age_struct # 1+
#     
#     # discrete time-step model for England (Cntr of immigration/arrival)
#     df_dom = matrix(0,ncol=2*n_dim,nrow=length(seq.default(data_start_year,sim_end_yr,by=t_step)))
# 
#     # RUN
#     for (t_k in 2:nrow(df_dom) ) {
#       # t_val <- floor(t_k/(1/t_step))
#       Lsdom_vect <- df_dom[t_k-1,(1:n_dim)]
#       Lfdom_vect <- df_dom[t_k-1,(1:n_dim)+n_dim]
#       # volume inflows: L_s, L_f
#       # total_inflow_t <- t_step*c(m_inflow_total_volumes[t_k,])
#       inflow_Ls_volume <- c(t_step*c(m_inflow_total_volumes[t_k,])*Ls_preval[t_k,],rep(0,n_dim-n_age))
#       inflow_Lf_volume <- c(t_step*c(m_inflow_total_volumes[t_k,])*Lf_preval[t_k,],rep(0,n_dim-n_age))
#       # dLsdom_dt <- inflow_Ls_volume + c( (K_progr_slow+K_age_dom+K_emigr+K_death) %*% Lsdom_vect)
#       # dLfdom_dt <- inflow_Lf_volume + c( (K_progr_fast+K_age_dom+K_emigr+K_death) %*% Lfdom_vect)
#       # use sparse matrices!
#       dLsdom_dt <- inflow_Ls_volume + as.numeric( K_sum_slow %*% Lsdom_vect)
#       dLfdom_dt <- inflow_Lf_volume + as.numeric( K_sum_fast %*% Lfdom_vect)
#       # increment
#       df_dom[t_k,] <- df_dom[t_k-1,] + t_step*c(dLsdom_dt,dLfdom_dt)
#     }
#     
#     # OUTPUT
#     # list("init_guess"=init_guess,"stat_pop_1975"=stat_pop_1975,"alg_sol"=alg_sol,
#     #      "CoB_dyn_sol"=CoB_dyn_sol, "Ls_preval"=Ls_preval,"Lf_preval"=Lf_preval,"df_dom"=df_dom)
#     list("CoB_dyn_sol"=CoB_dyn_sol,"df_dom"=df_dom)
#     
#   })
# }
