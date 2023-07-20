# Define the ODE system
ode_system <- function(time, state, parameters) {
  with(as.list(c(state, parameters)), {
    # Flows
    dL <- -sigma_EP * L - sigma_P * L - eta_L * L
    dD_PC_EP <- sigma_EP * L - eta_PC_EP * D_PC_EP - zeta_EP * D_PC_EP
    dD_PC_P <- sigma_P * L - eta_PC_P * D_PC_P - zeta_P * D_PC_P
    dL_tr <- eta_L * L - chi_L * L_tr
    dR <- chi_L * L_tr + chi_PC_EP * D_PC_EP_tr + chi_PC_P * D_PC_P_tr +
      chi_A_EP * D_A_EP_tr + chi_A_P * D_A_P_tr
    dD_PC_EP_tr <- eta_PC_EP * D_PC_EP - chi_PC_EP * D_PC_EP_tr
    dD_PC_P_tr <- eta_PC_P * D_PC_P - chi_PC_P * D_PC_P_tr
    dD_A_EP <- zeta_EP * D_PC_EP - eta_A_EP * D_A_EP
    dD_A_P <- zeta_P * D_PC_P - eta_A_P * D_A_P
    dD_A_EP_tr <- eta_A_EP * D_A_EP - chi_A_EP * D_A_EP_tr
    dD_A_P_tr <- eta_A_P * D_A_P - chi_A_P * D_A_P_tr
    
    # Return the derivatives as a list
    list(c(dL, dD_PC_EP, dD_PC_P, dL_tr, dR, dD_PC_EP_tr, dD_PC_P_tr,
           dD_A_EP, dD_A_P, dD_A_EP_tr, dD_A_P_tr))
  })
}

# SPCmod <- function(t, x, parms) {
#   with(as.list(c(parms, x)), {
#     import <- input(t)   # <---- here
#     dS <- import - b * S * P + g * C
#     dP <- c * S * P - d * C * P
#     dC <- e * P * C - f * C
#     res <- c(dS, dP, dC)
#     list(res, signal = import)
#   })
# }


# Set the initial conditions and parameter values
initial_state <- c(L = 1, D_PC_EP = 0, D_PC_P = 0, L_tr = 0, R = 0,
                   D_PC_EP_tr = 0, D_PC_P_tr = 0, D_A_EP = 0, D_A_P = 0,
                   D_A_EP_tr = 0, D_A_P_tr = 0)

parameters <- c(sigma_EP = 0.1, sigma_P = 0.2, eta_L = 0.3, chi_L = 0.4,
                eta_PC_EP = 0.5, eta_PC_P = 0.6, chi_PC_EP = 0.7, chi_PC_P = 0.8,
                zeta_EP = 0.9, zeta_P = 1.0, eta_A_EP = 1.1, eta_A_P = 1.2,
                chi_A_EP = 1.3, chi_A_P = 1.4)

# Set the time grid
times <- seq(0, 15, 0.1)  # Example time points

# Solve the ODE system
solution <- ode(initial_state, times, ode_system, parameters)

# Access the results
as.data.frame(solution) %>% pivot_longer(!time) %>%
  ggplot() +  facet_wrap(~name,scales = "free_y") + geom_line(aes(x=time,y=value)) + 
  theme_bw() + standard_theme

