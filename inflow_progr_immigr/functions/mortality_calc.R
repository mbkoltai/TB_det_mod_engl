# per capita annual mortality for foreign-born indian pop (2021)
# file_path_age_sex_pyramid <- "data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv"
# folder_path_surv_rates="data/mortality/"

fcn_load_mort_rates <- function(file_path_age_sex_pyramid,folder_path_surv_rates,sel_eth) {
  
  # age-sex structure
  age_sex_pyramid <- read_csv(file_path_age_sex_pyramid) %>% 
    select(!contains("Code")) %>%
    filter(grepl(
      ifelse(grepl("Afric",sel_eth),"African: African",sel_eth),
      `Ethnic group (20 categories)`) & 
        grepl("outside",`Country of birth (UK) (3 categories)`)) %>%
    mutate(age=as.numeric(str_extract(`Age (91 categories)`, "\\d+"))+
             ifelse(grepl("under",`Age (91 categories)`),-1,0),
           sex=`Sex (2 categories)`) %>%
    group_by(age,sex) %>%
    summarise(value=unique(Observation))
  
  # survival rates (annual per capita deaths) (this is data for EW)
  survival_rates <- bind_rows(
    read_csv(paste0(folder_path_surv_rates,
                    list.files(folder_path_surv_rates,pattern="_male")), skip=6) %>%
      pivot_longer(!`Exact age (years)`) %>% mutate(sex="Male"),
    read_csv(paste0(folder_path_surv_rates,
                    list.files(folder_path_surv_rates,pattern="_female")),skip=6) %>%
      pivot_longer(!`Exact age (years)`) %>% mutate(sex="Female")) %>%
    rename(age=`Exact age (years)`,year=name) %>% 
    mutate(year=as.numeric(year)) %>%
    group_by(sex,year) %>%
    mutate(perc_change=(value-lead(value,n=1))/value) # 
  
  
  # death_rate_per_yr <- 
  return(  left_join(
    survival_rates %>% filter(year>=1980 & !is.na(perc_change)) %>% select(!value), 
    age_sex_pyramid %>% group_by(age) %>% 
          mutate(prop=value/sum(value),n=value) %>% select(!value) ) %>%
    group_by(year,age) %>%
    summarise(rate_per_yr=sum(perc_change*prop),n=sum(n)) %>%
    filter(!is.na(rate_per_yr)) 
    )
  
  
}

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
