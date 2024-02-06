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

