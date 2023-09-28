# PARAMETERs
params_TB_nonlin_noagestruct <- c(
  "birth"=birth_rate,
  "tot_immigr"=tot_imm_rate,
  # target pop size
  "tot_pop"=N_t,
  # FoI terms
  "beta"=3, "alpha"=1/2,
  # proportion fast progressors (set to 100% bc model struct is that first always L_F)
  "prop_L_f"=1,
  # prevalence of latent TB in immigrants
  "preval_immigr"=1/5,
  # mortality rates
  "mu"=mort_rate,
  "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
  "mu_TB_P_tr"=2/10, "mu_TB_EP_tr"=2/10,
  # Latent -> preclin progr rate
  "sigma_S"=5/1e4,"sigma_F"=0.08,
  # L_f -> L_s transition
  "d_Lf_Ls"=0.87,
  # proportion pulmonary disease
  "prop_pulm"=0.65,
  # testing rate of preclinical and latent
  "r_test_L"=0,
  # preclin -> clin disease progression rate
  "zeta_P"=1/10, "zeta_EP"=1/10,
  # natural recovery rates from preclin and clin disease
  "phi_pre"=1/1e4, "phi_P"=1/1e4, "phi_EP"=1/1e4,
  # symptoms to treatment rate (3 months = 1/4 yr)
  "delta_tr_P"=4, "delta_tr_EP"=4,
  # dropout from treatment rate (3 months = 1/4 yr)
  "delta_do_P"=0.05, "delta_do_EP"=0.05,
  # treatment
  "tau_A"=2, "tau_L"=3,
  # suscept to reinfection
  "theta"=1/3,
  # relapse timescale (~2 years)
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
  "d_Lf_Ls"="progression from L_f to L_s",
  "prop_pulm"="proportion pulmonary cases",
  "r_test_L"="testing rate of preclinical and latent cases",
  "zeta_P"="preclin. to clin. progression rate for pulm. cases",
  "zeta_EP"="preclin. to clin. progression rate for extrapulm. cases",
  "phi_pre"="rate of natural recovery from preclin.",
  "phi_P"="rate of natural recovery from clin. pulm.", 
  "phi_EP"="rate of natural recovery from clin. extrapulm.",
  "delta_tr_P"="symptoms to treatment rate of clin. pulm. cases",
  "delta_tr_EP"="symptoms to treatment rate of clin. extrapulm. cases",
  "delta_do_P"="dropout from treatment rate of clin. pulm. cases",
  "delta_do_EP"="dropout from treatment rate of clin. extrapulm. cases",
  "tau_A"="rate of treatment for clinical cases",
  "tau_L"="rate of treatment for latent cases",
  "theta"="relative susceptibility to reinfection (compared to fully susceptible)",
  "rho"="rate of relapse from relapse-prone recovered",
  "p_relapse"="proportion of relapse-prone recovered" )

