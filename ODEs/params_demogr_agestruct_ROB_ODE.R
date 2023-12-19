# PARAMETERs

list_uk_nonuk_inds <- split(1:(n_age*n_subgrp),rep(1:n_subgrp, each = n_age)); 
names(list_uk_nonuk_inds) <- c("ukb_inds","nonukb_LT_inds","nonukb_ST_inds")

params_demogr_agestruct_ROB_ODE <- c(
  list(
    "init_year"=NA,
    "uniform_birth"=uniform_birth,
    "births_per_yr"=ifelse(uniform_birth,birth_rate,NA),
    "birth_vect"=matrix(0,nrow=n_age*n_subgrp),
    # immigration parameters
    "matr_age_distrib_visatype"=as.matrix(age_distrib_visatype[,c("FamilyAgg","Study","Work")]),
    "mu"=mort_rates,
    "aging_coeffs"=rep(rep(1/diff(c(0,age_cutpoints,100)),n_subgrp),length(varnames_all)),
    # emigr rates
    "emigr_coeffs"=emig_rates_ukborn_nonukbLT_nonukb_ST,
    "n_age_dem"=n_subgrp*n_age,
    "reimm_age_distr"=reimm_age_distrib,
    "flag_imm_scale"=immigr_scaleup_other_source_cntrs),
  # state_var_inds,
  list_uk_nonuk_inds
  )

if(immigr_scaleup_other_source_cntrs) {
  
  params_demogr_agestruct_ROB_ODE[["imm_scale"]] <- immigr_scaling$scaling_fact
  }