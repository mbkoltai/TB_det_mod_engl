### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# short-term emigr rates from data
joint_estimates_cntr_visacat <- read_csv(
  "output/demogr_migration_data_plots/migrant_journey/fits/joint_estimates_cntr_visacat.csv",
  show_col_types=FALSE) %>% 
  filter(nationality %in% sel_eth_group & name %in% "sep_yr") %>%
  mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
  summarise(emigr_coeff_per_yr=sum(param_estim*weight))

# time trend of total immigration volume
south_asian_immigr_1975_2015 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/south_asian_immigr_1975_2015.csv") %>%
  filter(agegroup %in% "All" & type %in% "inflow") %>%
  mutate(year=min(year,na.rm=T):max(year,na.rm=T),
         mean=as.numeric(mean)*1e3)
# plot(south_asian_immigr_1975_2015$year,
#   south_asian_immigr_1975_2015$mean,type="b")

# Migrant Journey data
migrant_journey_totals <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India|Pakis|Bangl|Africa",Country) & EntryYear<2020) %>%
  group_by(EntryYear,Visa,Country) %>%
  summarise(value=unique(I0)) %>%
  group_by(EntryYear,Country) %>%
  summarise(value=sum(value))

# totals from Intern Pass T
India_immigration_1975_2000_datarequest <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/India_immigration_1975_2000_datarequest.csv")
immigration_1964_to_2019 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/immigration_1964_to_2019.csv")

# all immigr sources
if (!exists("all_immigr_sources")) {
  all_immigr_sources <- bind_rows(
    south_asian_immigr_1975_2015 %>% select(year,mean) %>% 
      rename(value=mean) %>% mutate(name="IPS_LTIM",region="South Asia"),
    migrant_journey_totals %>% filter(Country %in% "India") %>% select(!Country) %>%
      rename(year=EntryYear) %>% mutate(region="India",name="MigrantJ"),
    migrant_journey_totals %>% group_by(EntryYear) %>% summarise(value=sum(value)) %>%
      rename(year=EntryYear) %>% mutate(region="South Asia",name="MigrantJ"),
    immigration_1964_to_2019 %>% select(year,Non_EU) %>% 
      mutate(value=Non_EU*1e3) %>% select(!Non_EU) %>% 
      mutate(region="Non-EU",name="IPS_combined"),
    India_immigration_1975_2000_datarequest %>% 
      mutate(value=value*1e3,name="IPS",region="India"),
    read_csv(paste0( "data/demogr_migration_data/ONS_migration_tables/",
                     "International Passenger Survey 4.07, sex by age by citizenship/",
                     "India_2000_2019_IPS_LTIM.csv")) %>% 
      mutate(name="IPS_LTIM",region="India",value=mean*1e3) %>% 
      select(!c(CI,mean)) ) %>% filter(!is.na(value)) %>%
    group_by(name) %>%
    mutate(norm_val=value/value[year==max(year)])
}

### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot
if (plot_flag) {
  # plot
  sel_var <- c("value","norm_val")[1]
  all_immigr_sources %>%
    filter(!grepl("Non",region)) %>%
    ggplot(aes(x=year,y=get(sel_var)/ifelse(grepl("norm",sel_var),1,1e3),color=name)) + 
    geom_line() + geom_point() + facet_wrap(~region) + 
    xlab("") + ylab(ifelse(grepl("norm",sel_var),"normalised value","thousand ppl")) +
    scale_x_continuous(breaks=1964+c(0:11)*5,expand=expansion(0.01,0.01)) +
    theme_bw() + standard_theme
  # save
  ggsave(paste0(folder_path,"immigr_data_sources_",ifelse(grepl("norm",sel_var),
                "normalised value","thousand ppl"),".png"),width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### 

# normalised values
ratio_MigrJ_IPS <- mean((all_immigr_sources %>% filter(region %in% sel_eth_group) %>% 
                           select(!c(norm_val,region)) %>% pivot_wider() %>% 
                           filter(!is.na(MigrantJ)) %>% select(!IPS) %>%
                           mutate(ratio=MigrantJ/IPS_LTIM))$ratio)
# total immigr level as proportion of 2019 value
india_total_immigr <- c(
  India_immigration_1975_2000_datarequest$value*1e3*ratio_MigrJ_IPS/
    migrant_journey_totals$value[migrant_journey_totals$Country %in% sel_eth_group & 
                                   migrant_journey_totals$EntryYear==2019],
  rep(NA,length(2001:2003)),
  migrant_journey_totals$value[migrant_journey_totals$Country %in% sel_eth_group]/
    migrant_journey_totals$value[migrant_journey_totals$EntryYear==2019 & 
                                   migrant_journey_totals$Country %in% sel_eth_group])
# fill
india_total_immigr[is.na(india_total_immigr)] <- approx(
  x=which(!is.na(india_total_immigr)), 
  y=india_total_immigr[!is.na(india_total_immigr)],
  xout=seq_along(india_total_immigr))$y[is.na(india_total_immigr)]

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# immigr age distrib
# immigr_flows_agedistrib <- read_csv(
#   "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
#   filter(grepl(sel_eth_group,Country) & EntryYear<2020)
immigr_agedistrib_aggr <- read_csv(
  "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl(sel_eth_group,Country) & EntryYear<2020) %>%
  group_by(agegroup) %>% 
  summarise(lt=sum(longterm_imm,na.rm=T),
            st=sum(shortterm_imm,na.rm=T),
            total=st+lt, lt_prop=lt/total)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# historical data
if (F) {
  # 1961 CENSUS
  countryofbirth_1961 <- read_csv(
    "data/demogr_migration_data/ONS_demographics/1961census/countryofbirth.csv")
  #
  (countryofbirth_1961 %>% select(geography,date,contains("India")) %>% 
      pivot_longer(!c(date,geography)) %>% filter(grepl("Sex: All",name)) %>% 
      unique() )$value %>% sum(na.rm=T)
  foreignborn_nationality <- read_csv(
    "data/demogr_migration_data/ONS_demographics/1961census/nationality.csv")
  # 
  (foreignborn_nationality %>% select(geography,date,contains("Aliens")) %>% 
      pivot_longer(!c(date,geography)) %>% filter(grepl("Sex: All",name)) %>% 
      unique())$value %>% sum(na.rm=T)
  #
  foreignborn_nationality %>% select(geography,contains("Sex: All")) %>% 
    unique() %>% pivot_longer(!geography) %>% 
    group_by(name) %>% summarise(sum(value,na.rm=T))
}
