### emigration rates for short-term immigrants people --------------

# global variables for filtering:
# - sel_ethn_group
# - time_dep: are emigration rates for UKborn and longterm immigr time dependent?
# - sel_year_emigr: if not time-dependent, selected year for emigr rate
# - flag_age_trunc: truncate emigration rates data, cutting off values above 72y (implausibly high)

joint_estimates_cntr_visacat <- read_csv(
  "output/demogr_migration_data_plots/migrant_journey/fits/joint_estimates_cntr_visacat.csv",
  show_col_types = FALSE) %>% mutate(nationality=gsub("_","-",nationality))

# nonuk_emigr_coeff_per_yr <- as.numeric(
#           joint_estimates_cntr_visacat %>% 
#             filter(nationality %in% sel_ethn_group & name %in% fit_type) %>%
#             mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
#             summarise(emigr_coeff_per_yr=sum(param_estim*weight)))

### emigration rates for UK-born ppl & LONG-TERM immigrants --------------
baseline_emigr_aggr_SEL <- read_csv(
  "output/demogr_migration_data_plots/IBM/baseline_emigr_aggr.csv",show_col_types=FALSE) %>%
  mutate(agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[as.numeric(factor(age_grp))]) %>% 
  select(!age_grp) %>%
  mutate(Ethnicity=gsub("_","-",Ethnicity)) %>% 
  filter(Ethnicity %in% sel_ethn_group) %>%
  arrange(rev(ROB)) 

# check if UK-born are first rows
if (!unique(baseline_emigr_aggr_SEL$ROB[1:n_age]) %in% "UK") {
       message("first rows should be UK-born population rates")
  }

if (time_dep) {
  # not yet done
  message("Time-dependent emigration rates not yet implemented.")
} else {
  if (flag_age_trunc) {
  ukborn_nonukbornLT_emigr_rates <- (baseline_emigr_aggr_SEL %>% filter(Year==sel_year_emigr))$value_trunc
  # for 75+ group use the rate from the previous (65-75) age group
  message("truncating emigration rates, using values up to age=72y")
  ukborn_nonukbornLT_emigr_rates[n_age] <- ukborn_nonukbornLT_emigr_rates[n_age-1]
    } else {
    ukborn_nonukbornLT_emigr_rates <- (baseline_emigr_aggr_SEL %>% filter(Year==sel_year_emigr))$value
  }

  emig_rates_ukborn_nonukbLT_nonukb_ST <- c(
    ukborn_nonukbornLT_emigr_rates, # UKborn + Non-Ukborn LT
    rep(as.numeric( # non-uk-born, short-term immigrants
          joint_estimates_cntr_visacat %>% 
              filter(nationality %in% sel_ethn_group & name %in% fit_type) %>%
              mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
              summarise(emigr_coeff_per_yr=sum(param_estim*weight)) ),n_age) )
  
  if (ifelse(exists("lt_emigr_rate_to_ukborn"),lt_emigr_rate_to_ukborn,F)) {
    emig_rates_ukborn_nonukbLT_nonukb_ST[(n_age+1):(2*n_age)] <- 
      emig_rates_ukborn_nonukbLT_nonukb_ST[1:n_age]
    message("emigr rates for LT immigrants set to same value as ukborn")
  }
  
}

# plot
emigr_plot_flag <- F
if (emigr_plot_flag) {
  data.frame(matrix(emig_rates_ukborn_nonukbLT_nonukb_ST,nrow=8)) %>% 
    mutate(age=1:8) %>% 
    rename(ukborn=X1,forborn_LT=X2) %>%
    select(!X3) %>%
    pivot_longer(!age) %>%
    ggplot(aes(x=age,y=value,group=name,color=name)) + 
    geom_line(linewidth=1) + theme_bw() + standard_theme
}

rm(list = c("ukborn_nonukbornLT_emigr_rates","baseline_emigr_aggr_SEL"))
