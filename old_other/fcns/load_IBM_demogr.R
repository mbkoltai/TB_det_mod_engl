# read in IBM
IBM_demogXsections <- "output/demogr_migration_data_plots/IBM/IBM_demogXsections_sent20June2023.txt" %>% 
  read_tsv() %>% rowwise() %>%
  mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                     data_col_dict$num_value==ROB],
         Ethnicity=data_col_dict$meaning[data_col_dict$name %in% "Ethnicity" & 
                                           data_col_dict$num_value==Ethnicity],
         Sex=data_col_dict$meaning[data_col_dict$name %in% "Sex" & 
                                     data_col_dict$num_value==Sex]) 

# aggregate to our age groups (sum separate sexes)
IBM_demogr <- IBM_demogXsections %>% ungroup() %>% 
  mutate(agegroup = cut(Age,breaks=c(0,age_cutpoints,121),right=F)) %>%
  group_by(agegroup,ROB,Ethnicity,Year) %>%
  summarise(value=sum(Value)) %>%
  mutate(agegroup=unique(ons_2011_ethn_age_ROB$agegroup)[as.numeric(agegroup)],
         Ethnicity=gsub("deshi","desh",Ethnicity))