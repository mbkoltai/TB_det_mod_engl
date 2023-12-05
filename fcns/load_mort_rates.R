# read in mortality data 

# mort_2011_2060_L_6c_Ext <- fcn_readin_or_downloadgithub(
#   url_path=url_list[grepl("mort_",url_list)],
#   folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
#   filename="mort_2011_2060_L_6c_Ext.csv")

# aggregate mortality # sel_ethn_group
mort_percap_rate_2011 <- left_join(
  fcn_readin_or_downloadgithub(
    url_path=url_list[grepl("mort_",url_list)],
    folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
    filename="mort_2011_2060_L_6c_Ext.csv") %>% 
    filter(Year==2011 & Age<101), 
  starting_pop_2011_L_6c %>% rename(pop_size=Value)) %>% 
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F),
         agegrp=unique(ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(agegrp,Ethnicity,ROB) %>% mutate(prop_tot_pop=pop_size/sum(pop_size)) %>%
  group_by(agegrp,Ethnicity,ROB) %>% summarise(value=sum(Value*prop_tot_pop)) %>%
  rowwise() %>% 
  mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                   data_col_dict$num_value==ROB],
         Ethnicity=gsub("_","-",Ethnicity))
  
# set mortality rates
mort_rates <- rep(unlist(
  lapply(c("UK-born","foreign-born","foreign-born"), function(x)
    (mort_percap_rate_2011 %>% filter(Ethnicity %in% sel_ethn_group & ROB %in% x))$value)),
  length(varnames_all))
