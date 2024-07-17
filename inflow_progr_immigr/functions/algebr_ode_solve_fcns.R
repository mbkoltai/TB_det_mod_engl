# algebraically
algebr_CoB_ODE_static_pop <- function(state_vars, parms) {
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
    new_infects <- foi_init*S_vect*(C_M %*% (I_vect/pop_vect))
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

# ODE
deriv_seir_CoB_ODE_static_pop <- function(time, state_vars, parms) {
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
    new_infects <- foi_init*S_vect*(C_M %*% (I_vect/pop_vect))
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
    list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))   })
}
