# adaptive MCMC
l_adapt <- list()
l_adapt$scaling = 1
l_adapt$scaling_max=10
l_adapt$n_accept=0; l_adapt$accept_rate=0
l_adapt$threshold=0.2
l_adapt$it_ct=0
l_adapt$length=1e5
l_adapt$thinning_const=l_adapt$length/100
l_adapt$thin=l_adapt$length/l_adapt$thinning_const
l_adapt$offset_const=l_adapt$threshold*2.5
l_adapt$exp_base=1-1/l_adapt$thinning_const

for (i in 1:l_adapt$length) {
  if (runif(1,min = 0,max = 1)>(1-l_adapt$threshold)) {
  l_adapt$n_accept=l_adapt$n_accept+1 }
# thinning
if( (i %% l_adapt$thin)==0){
  l_adapt$it=i/l_adapt$thin
  l_adapt$it_ct=l_adapt$it_ct+1
  # psav[it,]=p_curr
  # adaptive MCMC
  if(i>l_adapt$thin*2){
    # covariance_matrix=cov(psav[1:it,])
    l_adapt$accept_rate <- l_adapt$n_accept/i
    l_adapt$offset[l_adapt$it_ct] = l_adapt$accept_rate-l_adapt$offset_const
    # l_adapt$scaling = exp( log(l_adapt$scaling) + (0.9999)^(i)*(acceptance/(i)-0.234))
    l_adapt$scaling = l_adapt$scaling*exp( (l_adapt$exp_base^i)*l_adapt$offset[l_adapt$it_ct] )
    l_adapt$scaling = min(l_adapt$scaling, l_adapt$scaling_max)
    l_adapt$scaling_vect[l_adapt$it_ct] = l_adapt$scaling
  }
}
}

plot(l_adapt$scaling_vect[1:(l_adapt$thinning_const/10)],ylim=c(0,1),cex=1/3,type="b")
abline(h=c(0,1),col="red")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# truncated distrib in mcmc

m_prop_distr <- matrix(NA,ncol = length(unlist(l_mcmc_loop$priors$means)),nrow = 1e3)

for (k_t in 1:nrow(m_prop_distr)) {
  tic(); m_prop_distr[k_t,] <- fcn_prop_distrib_covar(list_mcmc_loop = l_mcmc_loop,list_int_mcmc=l_int_mcmc); toc()
  print(k_t)
}

colnames(m_prop_distr) <- names(unlist(l_mcmc_loop$priors$means))
# k_recov
hist(m_prop_distr[,"k_recov"],breaks = 20)
hist(df_mcmc_params$k_recov,breaks = 20)
#
hist(m_prop_distr[,"slowprogr_baseval"],breaks=20)
hist(df_mcmc_params$slowprogr_baseval,breaks = 20)
