library(deSolve)

# Define the ODE system function
ode_system <- function(time, state, parameters) {
  # Unpack state variables
  I_F <- state[1];   I_S <- state[2];   D_S <- state[3];   D_C <- state[4]

  # Unpack parameter values
  omega <- parameters["omega"]
  theta <- parameters["theta"]
  sigma <- parameters["sigma"]
  zeta <- parameters["zeta"]
  eta <- parameters["eta"]
  chi <- parameters["chi"]
  phi_F <- parameters["phi_F"]
  phi_S <- parameters["phi_S"]
  
  # Define the flows between variables
  dI_F <- -(phi_F + theta + omega)*I_F
  dI_S <- omega*I_F - (sigma+phi_S)*I_S
  dD_S <- theta*I_F + sigma*I_S - (zeta+chi)*D_S
  dD_C <- zeta*D_S # - eta * D_C
  # incid_D_C <- zeta*D_S
  
  # Return the derivatives
  return(list(c(dI_F, dI_S, dD_S, dD_C)))
}

# Define the initial conditions
initial_state <- c(I_F = 1e3, I_S = 0, D_S = 0, D_C = 0)

# Define the parameter values
parameters <- c(omega = c(0.0289,1/2)[2], phi_F = 1.4e-6, phi_S = 0.036, chi=0.148,
                theta = 0.1, sigma = 9.84e-4, zeta = 1.06, eta = 0.501)

# Define the time span
times <- seq(0, 10, by = 1/52)

# Solve the ODE system
solution <- ode(y = initial_state, times = times, func = ode_system, parms = parameters)

solution %>% as.data.frame() %>% mutate(incid_D_C=D_C-lag(D_C)) %>%
  rename(`D_C (cumulative, no outflow)`=D_C) %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value/sum(initial_state))) + facet_wrap(~name,scales = "free_y") + 
  xlab("years") + ylab("proportion of I_f(t=0)") + theme_bw() + standard_theme
# save
ggsave("output/cumul_DC_minimodel_flows.png",width=33,height=22,units="cm")

