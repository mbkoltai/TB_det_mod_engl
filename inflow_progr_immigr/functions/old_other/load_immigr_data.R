### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# short-term emigr rates from data
# joint_estimates_cntr_visacat <- read_csv(
#   "output/demogr_migration_data_plots/migrant_journey/fits/joint_estimates_cntr_visacat.csv",
#   show_col_types=FALSE) %>% 
#   filter(nationality %in% joint_CoB_UK_params$sel_eth_group & name %in% "sep_yr") %>%
#   mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
#   summarise(emigr_coeff_per_yr=sum(param_estim*weight))

# time trend of total immigration volume
south_asian_immigr_1975_2015 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/south_asian_immigr_1975_2015.csv") %>%
  filter(agegroup %in% "All" & type %in% "inflow") %>%
  mutate(year=min(year,na.rm=T):max(year,na.rm=T),
         mean=as.numeric(mean)*1e3)
# plot(south_asian_immigr_1975_2015$year,
#   south_asian_immigr_1975_2015$mean,type="b")

# Migrant Journey data
joint_CoB_UK_params$migrant_journey_totals <- read_csv(
  "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India|Pakis|Bangl|Africa",Country) & EntryYear<2020) %>%
  group_by(EntryYear,Visa,Country) %>%
  summarise(value=unique(I0)) %>%
  group_by(EntryYear,Country) %>%
  summarise(value=sum(value))

# totals from Intern Pass survey
bangl_india_pak_1975_2000_total_migr <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
  "bangl_india_pak_1975_2000_total_migr.csv"))

# totals from IPS LTIM
IPS_LTIM_2000_2019 <- read_csv(paste0(
  "data/demogr_migration_data/ONS_migration_tables/",
  "International Passenger Survey 4.07, sex by age by citizenship/",
  "Bangl_Pakist_India_SubSahAfr_2000_2019_IPS_LTIM.csv")) %>% 
  mutate(name="IPS_LTIM",mean=mean*1e3,CI=CI*1e3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

IPS_1975_2015 <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
         "3.24ipscitizenshipoldandnewcountrygroupings1975to2015_inflow.csv")) %>%
  fill(`Year of Interview`) %>% 
  mutate(mean_thousand=as.numeric(mean_thousand)*1e3) 


# all immigr sources
joint_CoB_UK_params$all_immigr_sources <- bind_rows(
    south_asian_immigr_1975_2015 %>% select(year,mean) %>% 
      rename(value=mean) %>% 
      mutate(name="IPS_LTIM",region="South Asia") %>%
      filter(region %in% ifelse(grepl("Bangl|Pakis|India",joint_CoB_UK_params$sel_eth_group),
                    "South Asia","Sub_Saharan_Africa")),
    # country only
    joint_CoB_UK_params$migrant_journey_totals %>%
      filter(Country %in% joint_CoB_UK_params$sel_eth_group) %>% select(!Country) %>%
      rename(year=EntryYear) %>% mutate(region=joint_CoB_UK_params$sel_eth_group,name="MigrantJ"),
    # whole region
    # joint_CoB_UK_params$migrant_journey_totals %>%
    #   filter(grepl( ifelse(grepl("Bangl|Pakis|India",joint_CoB_UK_params$sel_eth_group),
    #               "Bangl|Pakis|India","Africa"),Country)) %>%
    #   group_by(EntryYear) %>% 
    #   summarise(value=sum(value)) %>%
    #   rename(year=EntryYear) %>% 
    #   mutate(region=ifelse(grepl("Bangl|Pakis|India",joint_CoB_UK_params$sel_eth_group),
    #             "South Asia","Sub_Saharan_Africa(cont)"), name="MigrantJ"),
    # EU/Non-EU categs
    read_csv(
      "data/demogr_migration_data/ONS_migration_tables/immigration_1964_to_2019.csv") %>% 
      select(year,Non_EU) %>% 
      mutate(value=Non_EU*1e3) %>% select(!Non_EU) %>% 
      mutate(region="Non-EU",name="IPS_combined"),
    # specific data for South Asian cntrs
    bangl_india_pak_1975_2000_total_migr %>%
      filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>% 
      mutate(value=value*1e3,name="IPS",region=joint_CoB_UK_params$sel_eth_group) %>%
      select(!CI),
    IPS_LTIM_2000_2019 %>% rename(value=mean) %>%
      filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>%
      select(!c(CI)),
    IPS_1975_2015 %>% 
      rename(year=`Year of Interview`,region=Citizenship,value=mean_thousand) %>%
      filter(grepl(ifelse(grepl("Africa",joint_CoB_UK_params$sel_eth_group),"sub-saharan",
                          joint_CoB_UK_params$sel_eth_group),
                   tolower(region))) %>%
      mutate(region=joint_CoB_UK_params$sel_eth_group,name="IPS_1975_2015")
    ) %>% filter(!is.na(value)) %>%
      group_by(name) %>%
      mutate(norm_val=value/value[year==max(year)])

# normalised values
joint_CoB_UK_params$ratio_MigrJ_IPS <- ( joint_CoB_UK_params$all_immigr_sources %>% 
                           filter(region %in% joint_CoB_UK_params$sel_eth_group) %>% 
                           select(!c(norm_val,region)) %>% pivot_wider() %>% 
                           filter(!is.na(MigrantJ)) %>% # select(!contains()) %>%
                           mutate(ratio=MigrantJ/IPS_LTIM) )$ratio %>% median()

# total immigr level as proportion of 2019 value
if (grepl("Africa",joint_CoB_UK_params$sel_eth_group)) {

  joint_CoB_UK_params$norm_total_immigr_array <- c(
    # <2004
    (joint_CoB_UK_params$all_immigr_sources %>% filter(name %in% "IPS_1975_2015" & 
        year<min(joint_CoB_UK_params$migrant_journey_totals$EntryYear)))$value,
    # from 2004 we have migrant journey
    (joint_CoB_UK_params$migrant_journey_totals %>% 
       filter(Country %in% joint_CoB_UK_params$sel_eth_group))$value )/
    (joint_CoB_UK_params$migrant_journey_totals %>% 
       filter(Country %in% joint_CoB_UK_params$sel_eth_group & 
                                         EntryYear==(joint_CoB_UK_params$sim_end_yr-1)))$value  
  names(joint_CoB_UK_params$norm_total_immigr_array) <- c(
    # (bangl_india_pak_1975_2000_total_migr %>% filter(region %in% joint_CoB_UK_params$sel_eth_group))$year,
    # <2004 IPS
    (joint_CoB_UK_params$all_immigr_sources %>% filter(name %in% "IPS_1975_2015" & 
                year<min(joint_CoB_UK_params$migrant_journey_totals$EntryYear)))$year,
    # from 2004 we have migrant journey
    (joint_CoB_UK_params$migrant_journey_totals %>% 
       filter(Country %in% joint_CoB_UK_params$sel_eth_group))$EntryYear )
  
} else {
  
joint_CoB_UK_params$norm_total_immigr_array <- c(
  (bangl_india_pak_1975_2000_total_migr %>%
     filter(region %in% joint_CoB_UK_params$sel_eth_group))$value*1e3, # *joint_CoB_UK_params$ratio_MigrJ_IPS
  # 2001,2002,2003
  (IPS_LTIM_2000_2019 %>% 
     filter(region %in% joint_CoB_UK_params$sel_eth_group & 
            year %in% (max(bangl_india_pak_1975_2000_total_migr$year)+1):(
              min(joint_CoB_UK_params$migrant_journey_totals$EntryYear)-1) ) )$mean, 
  # from 2004 we have migrant journey
  (joint_CoB_UK_params$migrant_journey_totals %>% 
     filter(Country %in% joint_CoB_UK_params$sel_eth_group))$value )/
  (joint_CoB_UK_params$migrant_journey_totals %>% 
     filter(Country %in% joint_CoB_UK_params$sel_eth_group & EntryYear==2019))$value
# which years?
names(joint_CoB_UK_params$norm_total_immigr_array) <- c(
  (bangl_india_pak_1975_2000_total_migr %>%
     filter(region %in% joint_CoB_UK_params$sel_eth_group))$year,
  # 2001,2002,2003
  (IPS_LTIM_2000_2019 %>% filter(region %in% joint_CoB_UK_params$sel_eth_group & 
      year %in% (max(bangl_india_pak_1975_2000_total_migr$year)+1):(
                 min(joint_CoB_UK_params$migrant_journey_totals$EntryYear)-1) ))$year,
  # from 2004 we have migrant journey
  (joint_CoB_UK_params$migrant_journey_totals %>% 
     filter(Country %in% joint_CoB_UK_params$sel_eth_group))$EntryYear )
}



# fill (we don't need this bc we have `IPS_LTIM_2000_2019` for the years 2001 to 2003)
if (F) {
joint_CoB_UK_params$norm_total_immigr_array[is.na(joint_CoB_UK_params$norm_total_immigr_array)] <- approx(
  x=which(!is.na(joint_CoB_UK_params$norm_total_immigr_array)), 
  y=joint_CoB_UK_params$norm_total_immigr_array[!is.na(joint_CoB_UK_params$norm_total_immigr_array)],
  xout=seq_along(joint_CoB_UK_params$norm_total_immigr_array))$y[
    is.na(joint_CoB_UK_params$norm_total_immigr_array)]
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# immigr age distrib
# immigr_flows_agedistrib <- read_csv(
#   "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
#   filter(grepl(joint_CoB_UK_params$sel_eth_group,Country) & EntryYear<2020)
joint_CoB_UK_params$immigr_agedistrib_aggr <- read_csv(
  "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl(joint_CoB_UK_params$sel_eth_group,Country) & EntryYear<2020) %>%
  group_by(agegroup) %>% 
  summarise(lt=sum(longterm_imm,na.rm=T),
            st=sum(shortterm_imm,na.rm=T),
            total=st+lt, lt_prop=lt/total)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot
if (F) {

sel_var <- c("value","norm_val")[1]
joint_CoB_UK_params$all_immigr_sources %>%
    filter(!grepl("Non",region)) %>%
ggplot(aes(x=year,y=get(sel_var)/ifelse(grepl("norm",sel_var),1,1e3),color=name)) + 
    facet_wrap(~region,scales="free") + geom_line() + geom_point() + 
    xlab("") + ylab(ifelse(grepl("norm",sel_var),"normalised value","thousand ppl")) +
    scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(0.3,0.3))) +
    scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
    theme_bw() + joint_CoB_UK_params$standard_theme
  # save
  ggsave(paste0(folder_path,"immigr_data_sources_",ifelse(grepl("norm",sel_var),
         "normalised value","thousand ppl"),".png"),
         width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# historical data
if (F) {
  # 1961 CENSUS
  countryofbirth_1961 <- read_csv(
    "data/demogr_migration_data/ONS_demographics/1961census/countryofbirth.csv")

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

if (F) {
  IPS_1975_2015 %>%
    rename(year=`Year of Interview`,region=Citizenship,value=mean_thousand) %>%
    filter(grepl(
      ifelse(grepl("Africa",joint_CoB_UK_params$sel_eth_group),"sub-saharan",
             joint_CoB_UK_params$sel_eth_group),
      tolower(region))) %>%
    mutate(region=joint_CoB_UK_params$sel_eth_group) %>%
    ggplot(aes(x=year,y=value)) + geom_line() + 
    scale_y_continuous(limits = c(0,NA)) + standard_theme + theme_bw()
}

rm(IPS_1975_2015)
rm(south_asian_immigr_1975_2015)
rm(bangl_india_pak_1975_2000_total_migr)
rm(IPS_LTIM_2000_2019)

