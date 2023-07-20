# library(deSolve)
source("fcns/fcns.R")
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
times <- seq(0, 40, by = 1/52)

# Solve the ODE system
solution <- ode(y = initial_state, times = times, func = ode_system, parms = parameters)

solution %>% as.data.frame() %>% mutate(incid_D_C=D_C-lag(D_C)) %>%
  rename(`D_C (cumulative, no outflow)`=D_C) %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value/sum(initial_state))) + facet_wrap(~name,scales = "free_y") + 
  xlab("years") + ylab("proportion of I_f(t=0)") + theme_bw() + standard_theme
# save
save_flag=F
if (save_flag){
ggsave("output/cumul_DC_minimodel_flows.png",width=33,height=22,units="cm")
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# WAIFW matrix
# from "~/Desktop/research/papers/Epidemics%20Bjornstad%20978-3-031-12056-5.pdf"

library("epimdr2")

data(polymod)
head(polymod)


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# linear model with births, deaths, ageing

# dx/dt = b + K*x
# b is column vector with only first element nonzero (positive) = births/year
# ageing is 1/(size of age group)
death_rates <- c(3.85, 0.1, 0.1, 0.1, 0.25, 0.35, 0.45, 0.7, 1.05, 1.6, 2.5, 3.65, 5.4, 
                 8.4, 12.9, 20, 33.8, 60.95, 108.4, 220.75)/1e3
age_groups <- c("0-1", "1-4", "5-9", "10-14", "15-19", "20-24", "25-29", "30-34", "35-39", "40-44",
                "45-49", "50-54", "55-59", "60-64", "65-69", "70-74", "75-79", "80-84", "85-89", "90-100")
names(death_rates) <- age_groups
# Extract ageing rates
aging_rates <- c(1/diff(sapply(strsplit(age_groups, "-"), function(x) as.numeric(x))))
# matrix of transitions
K_trans <- matrix(0,nrow=length(death_rates),ncol=length(death_rates))
diag(K_trans) <- -(aging_rates+death_rates)
# off-diagonal ageing terms (x_i -> x_j in K[j,i])
for (k in 2:length(death_rates)) {   K_trans[k,k-1] <- aging_rates[k-1] } 
# births
birth_vect <- t(t(c(0.01/0.6516961,rep(0,length(death_rates)-1))))
# stationary population
stat_sol = (-solve(K_trans) %*% birth_vect)
# check if ODE evaluate to 0
t(birth_vect + K_trans %*% stat_sol)
all(round(birth_vect + K_trans %*% stat_sol,6)==0)