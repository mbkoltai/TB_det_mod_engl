tic();
for (k in 1:1e3) {
  unlist(pop_linear_age_timefromimmigr_deriv(
    time=n_t-1,state_vars=pop_dyn[n_t-1,2:ncol(pop_dyn)],params=params) )
  # ,  forcing_LT_prop=params$forcing_LT_prop,
  # fcn_inflow_byage_volumes=params$fcn_inflow_byage_volumes
  }
toc();
# 4.6-5.5

tic(); for (k in 1:1e5) { with(params, forcing_LT_prop[[2]](0:10)) }; toc()
# 'with' is slower
tic(); for (k in 1:1e5) { forcing_prop_LT_smooth[[2]](0:10) }; toc()

tic(); for (k in 1:2e4) { unlist(lapply(1:18, function(x) params$fcn_inflow_byage_volumes[[x]](10))) }; toc()
tic(); for (k in 1:2e4) { sapply(1:18, function(x) params$fcn_inflow_byage_volumes[[x]](10)) }; toc()

# lapply faster
tic(); for (k in 1:2e4) { sapply(1:18,  function(x) params$forcing_LT_prop[[x]](1)) }; toc()
tic(); for (k in 1:2e4) { unlist(lapply(1:18,  function(x) params$forcing_LT_prop[[x]](1))) }; toc()

### ### ### ### ### ### ### ### ### 
# using 'with' vs local arguments in function

pop_linear_progr_LOCAL <- function(time, state_vars, params,K_age, K_emigr, K_death,
                                   fcn_inflow_byage_volumes,forcing_LT_prop,
                                   fast_emigr_dur,age_resol,n_age) {
      # inflow_vect <- matrix(0,nrow = nrow(K_age),ncol = 1) 
      ndim=nrow(K_age)
      n_fast <- fast_emigr_dur/age_resol
      diag(K_emigr)[1:(n_fast*n_age)] <- rep(log(unlist(lapply(1:n_age, 
               function(x) forcing_LT_prop[[x]](time))) )/fast_emigr_dur,n_fast)
    # output derivatives
    dx_dt <- c(unlist(lapply(1:n_age, function(x) fcn_inflow_byage_volumes[[x]](time)) ),
               rep(0,ndim-n_age)) + (K_age+K_emigr+K_death) %*% state_vars
    return(dx_dt)
}

pop_dyn <- matrix(0,ncol=params$n_dim,nrow=params$max_t+1)
# RUN with local arguments only
for (k in 1:10) {
tic()
for (n_t in 1:100) {
  pop_linear_progr_LOCAL(time=n_t-1,state_vars=pop_dyn[11,],
    K_age=params$K_age, K_emigr=params$K_emigr, K_death=params$K_death,
    fcn_inflow_byage_volumes=params$fcn_inflow_byage_volumes,
    forcing_LT_prop=params$forcing_LT_prop,fast_emigr_dur=params$fast_emigr_dur,
    age_resol=params$age_resol, n_age=params$n_age) 
} 
toc()
}

for (k in 1:10) {
tic()
for (n_t in 1:100) {
  pop_linear_age_timefromimmigr_deriv(time=n_t-1,state_vars=pop_dyn[11,],params = params)  } 
toc()
}

# these are the same
tic(); for (k in 1:5e3) {params$K_age %*% matrix(1:720)}; toc()
tic(); for (k in 1:5e3) {params$K_age %*% c(1:720)}; toc()

# create approxfun in Rcpp
library(Rcpp)
sourceCpp("ODEs/inflow_progr_immigr/approxfun_test.cpp")

# Example usage
# x=0:params$max_t
# y=params$tot_imm*params$forcing_immigr_tot_prop_lastval(
#   0:params$max_t)*params$forcing_age_distr[[18]](0:params$max_t)*( immigr_scaling_reps[[18]]^exp_series)
# x <- 0:100
# y <- some_array_of_data
# xout <- seq(0, 100, length.out = 50)


y_vals <- params$tot_imm*params$forcing_immigr_tot_prop_lastval(
  0:params$max_t)*params$forcing_age_distr[[18]](0:params$max_t)*( immigr_scaling_reps[[18]]^exp_series)

tic()
for (k in 1:1e5) {
  approxfun_cpp(
    x=0:params$max_t, y=y_vals, xout = 0:params$max_t,rule = 2) 
 }
toc()

# R function
# ff <- approxfun(
#   x=0:params$max_t, 
#   y=params$tot_imm*params$forcing_immigr_tot_prop_lastval(0:params$max_t)*params$forcing_age_distr[[18]](
#     0:params$max_t)*( immigr_scaling_reps[[18]]^exp_series), rule=2 )

yy <- params$fcn_inflow_byage_volumes[[18]](0:params$max_t)
# calling a value from an array
tic()
for (k in 1:1e4) {
  for (t_v in 1:100) yy[t_v] # params$fcn_inflow_byage_volumes[[18]](0:params$max_t) 
  }
toc()

# call function
tic()
for (k in 1:1e4) {
  for (t_v in 1:100) params$fcn_inflow_byage_volumes[[18]](t_v)  # 
}
toc()

