# PARAMETERs

params_TB_agestruct_ROB_ODE <- c(
  list(
    "init_year"=2011,
    "uniform_birth"=uniform_birth,
    "births_per_yr"=ifelse(uniform_birth,birth_rate,NA),
    "birth_vect"=matrix(0,nrow=n_age*n_subgrp),
    # immigration parameters
    # "tot_immigr"=0,
    "matr_age_distrib_visatype"=as.matrix(age_distrib_visatype[,c("FamilyAgg","Study","Work")]),
    # target pop size
    "pop_size_ROB_age"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                           function(x) (ethn_demogr)*x))),
    "pop_size_only_age"=ethn_demogr,
    "pop_size_only_ROB"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                            function(x) sum(ethn_demogr*x)))),
    "pop_prop_only_ROB"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
                                            function(x) sum(ethn_demogr*x))))/sum(ethn_demogr),
    # FoI terms
    "beta"=rep(0,n_age*n_subgrp), 
    "alpha"=1/2,
    # contact matrix
    cont_matr=cont_matr_eth,
    # proportion fast progressors
    "prop_L_f"=0.086,
    # prevalence of latent TB in immigrants
    "preval_immigr"=1/5,
    # mortality rates
    "mu"=mort_rates,
    "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
    "mu_TB_P_tr"=2/10, "mu_TB_EP_tr"=2/10,
    # Latent -> preclin progr rate
    "sigma_S"=6/1e4,"sigma_F"=0.086,
    # L_f -> L_s transition
    # "d_Lf_Ls"=0.87,
    # proportion pulmonary disease
    "prop_pulm"=0.65,
    # testing rate of preclinical and latent
    "r_test_L"=0,
    # preclin -> clin disease rate
    "zeta_P"=1/10, "zeta_EP"=1/10,
    # natural recovery rates from preclin
    "phi_pre"=1/10, 
    # and clin disease
    "phi_P"=1/10, "phi_EP"=1/10,
    # symptoms to treatment rate (3 months = 1/4 yr)
    "delta_tr_P"=4, "delta_tr_EP"=4,
    # dropout from treatment rate (3 months = 1/4 yr)
    "delta_do_P"=0, "delta_do_EP"=0,
    # treatment
    "tau_A"=2, "tau_L"=3,
    # suscept to reinfection
    "theta"=1/3,
    # relapse timescale (~2 years)
    "rho"=1/2,
    # % relapse-prone of recoveries
    "p_relapse"=5/100,
    # no aging from last group, instead higher deaths!
    "aging_coeffs"=rep(rep(1/diff(c(0,age_cutpoints,100)),n_subgrp),length(varnames_all)),
    # emigr rates
    "emigr_coeffs"=c(rep(uk_emigr_coeff_per_year,n_age*2),rep(nonuk_emigr_coeff_per_yr,n_age)),
    "n_age_dem"=n_subgrp*n_age),
  state_var_inds,
  list_uk_nonuk_inds)
