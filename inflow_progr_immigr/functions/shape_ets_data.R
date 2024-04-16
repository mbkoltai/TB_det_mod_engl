# shape ETS data
df_ets_plot <- ETS_time_since_entry_aggr %>% select(!age) %>%
  filter(grepl(ifelse(grepl("Africa",sel_eth_group),"Africa",sel_eth_group),ethgrp)) %>% 
  rename(age=age_grp5,n_t_5yr=yr_since_imm) %>%
  mutate(age=as.character(age),
         age=factor(gsub("-",",",age),
                    levels=levels(incid_age_tfrom_imm$age)) ) %>%
  group_by(year,age,n_t_5yr) %>% summarise(value=sum(n)) 
# row indices
ets_row_inds <- seq.default(
  (min(ETS_time_since_entry_aggr$year)-
     cntr_orig_params$sim_start_yr)/joint_CoB_UK_params$time_step,
  (1/2+max(ETS_time_since_entry_aggr$year)-
     cntr_orig_params$sim_start_yr)/joint_CoB_UK_params$time_step,by=1)
# ETS DATA in matrix format (has years 2006-2018)
# in matrix form, for LLH calculation
matr_ets <- df_ets_plot  %>% 
  mutate(n_t_since_imm=n_t_5yr/5) %>%
  arrange(year,n_t_since_imm,age) %>% ungroup() %>%
  select(!c(n_t_5yr)) %>%
  pivot_wider(names_from=age,names_sort=T)
