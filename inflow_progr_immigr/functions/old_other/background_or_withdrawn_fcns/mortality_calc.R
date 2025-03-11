# per capita annual mortality for foreign-born indian pop (2021)
# file_path_age_sex_pyramid <- "data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv"
# folder_path_surv_rates="data/mortality/"


# plot
if (F) {
  death_rate_per_yr %>% 
    ggplot(aes(x=age,y=log10(rate_per_yr),color=factor(year),group=year)) + 
    geom_line() + 
    scale_x_continuous(breaks=(0:45)*2,expand=expansion(add=c(1/2,1/2))) + 
    scale_y_continuous(breaks=seq.default(-5,0,by=1/2)) +
    theme_bw() + standard_theme
  # save
  ggsave(paste0("output/ODEs/time_since_immigr/model_inputs/deat_rates_byage.png"),
         width=44,height=22,units="cm")
}
# plot
if (F) {
death_rate_per_yr %>% ungroup() %>% 
  select(year,age_group,rate_per_yr_aggr) %>%
  unique() %>%
ggplot(aes(x=age_group,y=rate_per_yr_aggr,group=year,color=factor(year))) + 
  geom_line() + scale_y_log10() + ylab("per capita rate of deaths") +
  theme_bw()
}
