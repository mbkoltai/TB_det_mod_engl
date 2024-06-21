# this is a model with the demographic processes only, no TB

demogr_agestruct_ROB_ODE <- function(time, state_vars, param_vals,
                                 forcing_immigr_num,forcing_immigr_prob_LT,
                                 forcing_births,forcing_reimm,forcing_imm_settle) {
  with(as.list(c(state_vars,param_vals)),{

    # indexing # variable indices
    n_agegr <- length(nonukb_LT_inds)
    
    
    # vector of births: only to the FIRST age-group of the UK-born group
    if (uniform_birth) {
      birth_vect[1] <- births_per_yr } else {
        birth_vect[1] <- forcing_births(v = time+init_year) # fcn_interp_births
      }
    # rates of baseline (not TB) deaths
    death_rates <- mu[1:(n_agegr*3)]*state_vars
    
    # forcing functions: forcing_immigr_num,forcing_immigr_prob_LT
    # IMMIGRATION into susceptible/latent compartments
    # LT immigr
    visa_type_LT <- c( 
      forcing_immigr_num$FamilyAgg(time+init_year)*forcing_immigr_prob_LT$FamilyAgg(time+init_year),
      forcing_immigr_num$Study(time+init_year)*forcing_immigr_prob_LT$Study(time+init_year),
      forcing_immigr_num$Work(time+init_year)*forcing_immigr_prob_LT$Work(time+init_year) ) 
    # multiply by age distrib
    inflow_LT <- matr_age_distrib_visatype %*% visa_type_LT
    
    # ST immigr numbers
    visa_type_ST <- c( 
      forcing_immigr_num$FamilyAgg(time+init_year)*(1-forcing_immigr_prob_LT$FamilyAgg(time+init_year)),
      forcing_immigr_num$Study(time+init_year)*(1-forcing_immigr_prob_LT$Study(time+init_year)),
      forcing_immigr_num$Work(time+init_year)*(1-forcing_immigr_prob_LT$Work(time+init_year)) ) 
    # multiply by age distrib
    inflow_ST <- matr_age_distrib_visatype %*% visa_type_ST
    # scale up to account for eg. Indians coming from other countries than India
    # (same for Bangl., Pakistan etc)
    if (flag_imm_scale) {
      inflow_ST <- inflow_ST*imm_scale
      inflow_LT <- inflow_LT*imm_scale
      }
    
    all_immigr_inflow <- rbind(matrix(0,n_agegr),inflow_LT,inflow_ST)

    # re-immigration
    reimm_rates <- c(forcing_reimm$UKborn(time+init_year)*reimm_age_distr$UKborn,
                     forcing_reimm$foreignborn(time+init_year)*reimm_age_distr$foreignborn,
                     rep(0,n_agegr) )
    
    imm_settle_rates <- c(rep(0,n_agegr),
                          forcing_imm_settle(time+init_year)*matr_age_distrib_visatype[,"FamilyAgg"],
                          rep(0,n_agegr))
    
    # print(round(reimm_rates))
    # print(forcing_reimm$UKborn(time+init_year))
    # print(forcing_reimm$foreignborn(time+init_year) )
    
    # rates of ageing (per year)
    aging_out_rates <- aging_coeffs[1:(n_agegr*3)]*state_vars
    # aging INFLOW indices, this is from age group 1->2 ... (n-1) -> n
    ukb_inds_aging <- ukb_inds[1:(n_agegr-1)]
    nonukb_LT_inds_aging <- nonukb_LT_inds[1:(n_agegr-1)]
    nonukb_ST_inds_aging <- nonukb_ST_inds[1:(n_agegr-1)]
    # aging "in" rates
    aging_in_rates <- c(0,aging_out_rates[ukb_inds_aging],
                        0,aging_out_rates[nonukb_LT_inds_aging],
                        0,aging_out_rates[nonukb_ST_inds_aging])
    
    # print(emigr_coeffs*state_vars)
    #
    all_proc <- cbind(
          birth=c(birth_vect),
          immigr=c(all_immigr_inflow),
          death=-death_rates,
          emigr=-emigr_coeffs*state_vars,
          reimmigr=reimm_rates,
          immed_settle=imm_settle_rates,
          age_out=-aging_out_rates,
          age_in=aging_in_rates)
    
    # time derivatives
    d_pop <- c(birth_vect) + c(all_immigr_inflow) + reimm_rates + imm_settle_rates - 
      death_rates - emigr_coeffs*state_vars - aging_out_rates + aging_in_rates
    
    # print(paste0("age-out: ",round(aging_out_rates[6]),", age-in: ",round(aging_in_rates[7])))
    # print(paste0("dx_7/dt: ",round(d_pop[7])))
    # print(length(d_pop))
    
    # output derivatives
    return(list(d_pop,all_proc)[n_out])
    
  })
}
