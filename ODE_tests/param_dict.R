# PARAMETERs

# description of parameters
param_dict <- c(
  "birth"="number of births per year",
  "tot_immigr"="number of immigrants per year",
  "tot_pop"="stationary population size (from births and deaths)",
  "beta"="transmissibility", 
  "alpha"="relative infectiousness of preclin. pulm. cases compared to clinical",
  "preval_immigr"="prevalence of LTBI amongst immigrants",
  "mu"="baseline mortality rate per year", 
  "mu_TB_P_u"="mortality of untreated clin. pulm.", 
  "mu_TB_EP_u"="mortality of untreated clin. extrapulm.",
  "mu_TB_P_t"="mortality of treated clin. pulm.", 
  "mu_TB_EP_t"="mortality of treated clin. extrapulm.",
  "prop_L_f"="proportion of fast progressors",
  "sigma_S"="slow progression from latent to preclin.",
  "sigma_F"="fast progression from latent to preclin.",
  "d_Lf_Ls"="progression from L_f to L_s",
  "prop_pulm"="proportion pulmonary cases",
  "r_test_L"="testing rate of preclinical and latent cases",
  "zeta_P"="preclin. to clin. progression rate for pulm. cases",
  "zeta_EP"="preclin. to clin. progression rate for extrapulm. cases",
  "phi_pre"="rate of natural recovery from preclin.",
  "phi_P"="rate of natural recovery from clin. pulm.", 
  "phi_EP"="rate of natural recovery from clin. extrapulm.",
  "delta_P"="diagnostic rate of clin. pulm. cases",
  "delta_EP"="diagnostic rate of clin. extrapulm. cases",
  "tau_A"="rate of treatment for clinical cases",
  "tau_L"="rate of treatment for latent cases",
  "theta"="relative susceptibility to reinfection (compared to fully susceptible)",
  "rho"="rate of relapse from relapse-prone recovered",
  "p_relapse"="proportion of relapse-prone recovered" )

