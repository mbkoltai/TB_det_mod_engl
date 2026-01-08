# probability calc from prior
prior_prob <- function(prop_par,prior_means,prior_SD,param_up_lims) {
  alpha_par=2
  # return probabilities
  c(
    # (1) p_F
    p_F=dbeta(x=prop_par["p_F"],shape1=alpha_par,
              shape2=alpha_par*(1-prior_means["p_F"])/prior_means["p_F"]),
    # (2) sigma_F ~ exp(log(1/5) + rnorm(1,mean=0,sd=1/3))
    sigma_F=dnorm(x=log(prop_par["sigma_F"]),mean=log(prior_means["sigma_F"]),
                  sd=prior_SD["sigma_F"]),
    # (3) sigma_S (baseline) ~ exp(-log(300)+rnorm(1,mean=0,sd=1/2))
    sigma_S_baseval=dnorm(x=log(prop_par["sigma_S_baseval"]),
                          mean=log(prior_means["sigma_S_baseval"]),
                          sd=prior_SD["sigma_S_baseval"] ), # abs(log(prior_means["sigma_S_baseval"]))/3
    # (4) age dependence of slow progression over the age of 60
    slow_progr_expdep=dunif(prop_par["slow_progr_expdep"],min=0,max=param_up_lims["slow_progr_expdep"]),
    # (5) initial foi_init
    foi_init.India=dunif(prop_par["foi_init.India"],min = 0,max=param_up_lims["foi_init.India"]),
    foi_init.Pakistan=dunif(prop_par["foi_init.Pakistan"],min = 0,max=param_up_lims["foi_init.Pakistan"]),
    foi_init.Bangladesh=dunif(prop_par["foi_init.Bangladesh"],min = 0,max=param_up_lims["foi_init.Bangladesh"]),
    foi_init.Sub_Saharan_Africa=dunif(prop_par["foi_init.Sub_Saharan_Africa"],
                                      min=0,max=param_up_lims["foi_init.Sub_Saharan_Africa"])     )
}

# (6) initial foi_exp_last_yrs
# dnorm(x=log(prop_par[6]),mean=log(prior_means["foi_exp_last_yrs"]),
#       sd=prior_SD["foi_exp_last_yrs"] )