# PARAMETERs

list_uk_nonuk_inds <- split(1:(n_age*n_subgrp),rep(1:n_subgrp, each = n_age)); 
names(list_uk_nonuk_inds) <- c("ukb_inds","nonukb_LT_inds","nonukb_ST_inds")

params_demogr_agestruct_ROB_ODE <- c(
  list(
    "init_year"=2011,
    "uniform_birth"=uniform_birth,
    "births_per_yr"=ifelse(uniform_birth,birth_rate,NA),
    "birth_vect"=matrix(0,nrow=n_age*n_subgrp),
    # immigration parameters
    # "tot_immigr"=0,
    "matr_age_distrib_visatype"=as.matrix(age_distrib_visatype[,c("FamilyAgg","Study","Work")]),
    "mu"=mort_rates,
    "aging_coeffs"=rep(rep(1/diff(c(0,age_cutpoints,100)),n_subgrp),length(varnames_all)),
    # emigr rates
    "emigr_coeffs"=emig_rates_ukborn_nonukbLT_nonukb_ST,
    "n_age_dem"=n_subgrp*n_age),
  # state_var_inds,
  list_uk_nonuk_inds
  )

# target pop size
# "pop_size_ROB_age"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
#                                        function(x) (ethn_demogr)*x))),
# "pop_size_only_age"=ethn_demogr,
# "pop_size_only_ROB"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
#                                         function(x) sum(ethn_demogr*x)))),
# "pop_prop_only_ROB"=array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, 
#                                         function(x) sum(ethn_demogr*x))))/sum(ethn_demogr),
