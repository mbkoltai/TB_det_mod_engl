# PARAMETERs
# input parameters
mort_rate <- 0.01; birth_rate <- 1e4; tot_imm_rate <- 0; N_t <- (birth_rate+tot_imm_rate)/mort_rate
params_TB_nonlin_noagestruct_ODE <- c(
  "birth"=birth_rate,
  "tot_immigr"=tot_imm_rate,
  # target pop size
  "tot_pop"=N_t,
  # FoI terms
  "beta"=1.1, "alpha"=1/2,
  # prevalence of latent TB in immigrants
  "preval_immigr"=1/5,
  # mortality rates
  "mu"=mort_rate, 
  "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
  "mu_TB_P_t"=2/10, "mu_TB_EP_t"=2/10,
  # proportion fast progressor
  "prop_L_f"=0.1,
  # Latent -> preclin progr rate
  "sigma_S"=1/1e3,"sigma_F"=1/10,
  # prop pulmonary disease
  "prop_pulm"=0.65,
  # testing rate of preclinical and latent
  "r_test_L"=0,
  # preclin -> clin disease progression rate
  "zeta_P"=1/10, "zeta_EP"=1/10,
  # natural recovery rates from preclin and clin disease
  "phi_pre"=1/1e4, "phi_P"=1/1e4, "phi_EP"=1/1e4,
  # diagnosis rate (1/4 yr)
  "delta_P"=3, "delta_EP"=3,
  # treatment
  "tau_A"=2, "tau_L"=3,
  # suscept to reinfection
  "theta"=1/3,
  # relapse
  "rho"=1/2,
  # % relapse-prone of recoveries
  "p_relapse"=5/100)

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