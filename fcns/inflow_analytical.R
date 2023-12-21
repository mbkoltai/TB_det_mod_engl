# analytical inflow model

# inflow of newly arrived: ---> L_FD(i), by rate lambda(i)
# ageing of someone newly arrived: L_FD(i) ---> L_DD(i+1), by rate delta
# ageing of someone already in country: L_DD(i) ---> L_DD(i+1), by rate delta
# rate of progression to disease: sigma

sigma_val = 1/10
max_age=80
n_ag = 10
delta_val=n_ag/max_age # 5-year age groups
lambda_vals = (1:n_ag)*(n_ag:1)/64 # rep(1,n_ag) # 
D_delta = delta_val/(delta_val+sigma_val)
  
L_FD = lambda_vals/(sigma_val+delta_val)
L_DD = (1/(sigma_val+delta_val))*unlist(lapply(
  1:n_ag, function(x) ifelse(x<2,0,sum(lambda_vals[1:(x-1)]*D_delta^((x-1):1))) ))

if (max(L_FD)>max(L_DD)) {
  plot(L_FD,type = "b",col="blue",ylim=c(0,1.01*max(L_FD))); lines(L_DD,col="red",type="b")
} else {
  plot(L_DD,col="red",type="b",ylim=c(0,1.01*max(L_DD))); lines(L_FD,type="b",col="blue")
}

# the prob here is that we don't have history beyond new immigr vs already in country
# for this we need an ODE where we have both absolute age and time since immigr
#
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# create a matrix

fcn_create_matrix <- function(max_age,max_t_fromimmigr,time_step) {
  
  n_age_compartm <- length(seq.default(from=0,to=max_age,by=time_step))-1
  n_timefromimmigr_compartm <- length(seq.default(from=0,to=max_t_fromimmigr,by=time_step))-1
  n_age_compartm*n_timefromimmigr_compartm
}


n_dim=sys_sizes[k_dim]; K_matr <- matrix(0,nrow = n_dim, ncol = n_dim)
# add edges (flows)
for (n_c in 1:n_dim) {
  nonzero_rows <- sort(unique(sample(1:n_dim, size = sample(0:(0.1*n_dim),size = 1), replace = F)))
  K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min = 0, max = 1)
  K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
}

### ### ### ### ### ### ### ###
# linear system test
# Define the initial conditions
n_dim=6e2; initial_state <- runif(n_dim, min=0,max=1); initial_state=initial_state/sum(initial_state)
K_matr <- matrix(0,nrow = n_dim, ncol = n_dim)
# add edges (flows)
for (n_c in 1:n_dim) {
  nonzero_rows <- sample(1:n_dim, size=sample(0:(0.1*n_dim),size=1),replace=F) %>% unique %>% sort
  K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min=0, max=1)
  K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
}
# ODE system
lin_ode_system <- function(time, state, parameters) {
  K <- parameters$K # omega <- parameters["omega"]
  # Return the derivatives
  dX = K %*% state; return(list(dX)) }
# Define the time span
times <- seq(0, 3, by = 1/100)
solution <- ode(y=initial_state, times=times, func=lin_ode_system, parms=list(K=K_matr))
### ### ### ### ### ### ### ###

linear_age_timefromimmigr_ODE <- function(time, state_vars, param_vals) { 
  # other functions
  with(as.list(c(state_vars,param_vals)),{
# output derivatives
return(list(d_pop,all_proc)[n_out])
})
}