# packages we will need ---------------------------------------------------
library(deSolve)    # for ode solvers
library(socialmixr) # for population data
#> 
#> Attaching package: 'socialmixr'
#> The following object is masked from 'package:utils':
#> 
#>     cite
library(ggplot2)    # for plotting
library(zoo)        # for plotting
#> 
#> Attaching package: 'zoo'
#> The following objects are masked from 'package:base':
#> 
#>     as.Date, as.Date.numeric
library(patchwork)  # for plotting


# prepare the data --------------------------------------------------------
contact_data <- contact_matrix(
  polymod,
  countries = "United Kingdom",
  age.limits = c(0,20,65),
  symmetric = TRUE )
#> Using POLYMOD social contact data. To cite this in a publication, use the 'cite' function
#> Removing participants that have contacts without age information. To change this behaviour, set the 'missing.contact.age' option

contact_matrix <- t(contact_data$matrix)
demography_vector <- contact_data$demography$population

initial_conditions <- matrix(
  c(S = 0.999999, E = 0, I = 0.000001, R = 0),
  nrow = nrow(contact_matrix),
  ncol = 4L,
  byrow = TRUE
)

vac_start_times <- rep(100, nrow(contact_matrix))
vac_end_times <- rep(250, nrow(contact_matrix))
# vac_start_times <- vac_start_times
# vac_end_times <- vac_end_times
nu <- rep(0.0001, nrow(contact_matrix))

alpha <- 1/3
beta <- 1.5/7
gamma <- 1/7


time_end <- 600
increment <- 1

# Basic R version ---------------------------------------------------------
seirv_r <- function(
    initial_conditions,
    alpha,
    beta,
    gamma,
    vac_start_times,
    vac_end_times,
    nu,
    contact_matrix,
    demography_vector,
    time_end,
    increment = 1 ) {
  # scale the contact matrix
  cm <- contact_matrix / max(Re(eigen(contact_matrix)$values))
  cm <- cm / demography_vector
  
  # pull out the number of age categories
  n_age <- nrow(contact_matrix)
  
  # scale the initial conditions to the population level and convert to vector
  init <- c(initial_conditions * demography_vector)
  
  # pull out the indices that will be used for the odes
  s_index <- 1:n_age
  e_index <- s_index + n_age
  i_index <- e_index + n_age
  r_index <- i_index + n_age
  
  # pull out the
  .ode <- function(t, y, params, ...) {
    
    S <- y[s_index]
    E <- y[e_index]
    I <- y[i_index]
    R <- y[r_index]
    
    idx <- vac_start_times <= t & t < vac_end_times
    StoV <- nu * idx * S
    
    StoE <- beta * S * cm %*% I
    EtoI <- alpha * E
    ItoR <- gamma * I
    
    dS <- -StoE - StoV
    dE <- StoE - EtoI
    dI <- EtoI - ItoR
    dR <- ItoR
    
    list(c(dS, dE, dI, dR))
  }
  
  deSolve::ode(
    y = init,
    times = seq(from = 0, to = time_end, by = increment),
    func = .ode,
    params = NULL  )
  
}
### end of function


out_r <- seirv_r(
  initial_conditions,
  alpha,
  beta,
  gamma,
  vac_start_times = vac_start_times,
  vac_end_times = vac_end_times,
  nu = nu,
  contact_matrix,
  demography_vector,
  time_end,
  increment )

(p1 <- autoplot(zoo(out_r[,c(8,9,10)]), facets = NULL))

