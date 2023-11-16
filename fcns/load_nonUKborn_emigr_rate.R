# emigration coefficients for foreign-born people

joint_estimates_cntr_visacat <- read_csv(
  "output/demogr_migration_data_plots/migrant_journey/fits/joint_estimates_cntr_visacat.csv")
nonuk_emigr_coeff_per_yr <- as.numeric(joint_estimates_cntr_visacat %>% 
                                         filter(nationality %in% sel_ethn_group & name %in% fit_type) %>%
                                         mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
                                         summarise(emigr_coeff_per_yr=sum(param_estim*weight)))
