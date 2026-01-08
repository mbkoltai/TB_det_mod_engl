# initial condition for 1975

# immigration in the years 1975-80
l_data$l_ONS_data$init_cond_1975$cumul_imm_1975_1980 <- data.frame(CoB=names(l_cntr_spec_params),
  tot_imm_1975_1980=unlist(lapply(names(l_cntr_spec_params), 
              function(x) sum(rowSums(l_cntr_spec_params[[x]]$m_inflow_total_volumes)[1:6]) )))

# 
l_data$l_ONS_data$init_cond_1975$census_1981_CoB_inferred_age_distr <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1981census/1981_census_CoB_inferred_age_distr.csv")

# split it into 2.5yr brackets
# "Aged 0-4": 2 (brackets)
# "Aged 5-15": 4
# "Aged 16-29": 6
# "Aged 30-44": 6                
# "Aged 45 to pensionable age" -> 45-65 -> 8
# "Pensionable age and over"  -> 65-90 -> 10

l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim <- with(l_data$l_ONS_data$init_cond_1975,
left_join(census_1981_CoB_inferred_age_distr %>%
  group_by(CoB) %>% 
  mutate(prop=value/sum(value),
         CoB=ifelse(grepl("Africa",CoB),"Sub_Saharan_Africa",CoB)),
  cumul_imm_1975_1980 ) %>% ungroup() %>%
  mutate(tot_by_age=tot_imm_1975_1980*prop,
         value_corr=value-tot_by_age,
         n_age_brs=case_when(grepl("Aged 0-4",age) ~ 2,
                             grepl("5-15",age) ~ 4,
                             grepl("16-29",age) ~ 6,
                             grepl("Aged 30-44",age) ~ 6,
                             grepl("45 to pensionable",age) ~ 8,
                             grepl("and over",age) ~ 10) ) )
# distribute to age brackets

ll <- lapply(lapply(names(l_cntr_spec_params), function(x)
  list(val=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
              filter(CoB %in% x) %>% mutate(age_br_val=value_corr/n_age_brs))$age_br_val,
       n_rep=(l_data$l_ONS_data$init_cond_1975$init_cond_1975_estim %>%
                filter(CoB %in% x) %>% mutate(age_br_val=value_corr/n_age_brs))$n_age_brs)  ), 
  function(x) rep(x$val, x$n_rep) )

names(ll) <- names(l_cntr_spec_params)

for (k_cntr in names(l_cntr_spec_params)) {
  l_cntr_spec_params[[k_cntr]]$init_cond_1975 <- ll[[k_cntr]] 
}
