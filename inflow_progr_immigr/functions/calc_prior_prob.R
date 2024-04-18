# probability calc from prior
prior_prob <- function(prop_par,prior_means,prior_SD,param_up_lims) {
  alpha_par=2
  # return probabilities
  c(
    # (1) p_F
    dbeta(x=prop_par[1],shape1=alpha_par,
          shape2=alpha_par*(1-prior_means["p_F"])/prior_means["p_F"]),
    # (2) sigma_F ~ exp(log(1/5) + rnorm(1,mean=0,sd=1/3))
    dnorm(x=log(prop_par[2]),mean=log(prior_means["sigma_F"]),
          sd=prior_SD["sigma_F"]),
    # (3) sigma_S (baseline) ~ exp(-log(300)+rnorm(1,mean=0,sd=1/2))
    dnorm(x=log(prop_par[3]),mean=log(prior_means["sigma_S_baseval"]),
          sd=prior_SD["sigma_S_baseval"] ), # abs(log(prior_means["sigma_S_baseval"]))/3
    # (4) age dependence of slow progression over the age of 60
    dunif(prop_par[4],min=0,max=param_up_lims["slow_progr_expdep"]),
    # (5) initial foi_init
    dunif(prop_par[5],min = 0,max=param_up_lims["foi_init"]) # ,
    # (6) initial foi_exp_last_yrs
    # dnorm(x=log(prop_par[6]),mean=log(prior_means["foi_exp_last_yrs"]),
    #       sd=prior_SD["foi_exp_last_yrs"] ) 
    )
}
