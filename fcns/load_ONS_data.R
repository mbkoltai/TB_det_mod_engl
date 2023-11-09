# LOAD ONS data

# number of subgroups PER age group (UKborn, nonUK-longterm, nonUK-shortterm)
n_subgrp <- 3

# ONS 2021 data
# select ethn groups, aggregate all white groups into one

# sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White")
# ons_2021_orig_ethn <- fcn_ons_census_agegr_ethn(
#     ons_custom_filtered_2021,
#     sel_ethn_grps_ins_code=c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White: ")) 
# # all White groups
# ons_custom_filtered_2021 %>% filter(grepl("White",`Ethnic group (20 categories)`)) %>% 
#   group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))
# # Africans
# ons_custom_filtered_2021 %>% filter(grepl("African",`Ethnic group (20 categories)`)) %>% 
#   group_by(`Ethnic group (20 categories)`) %>% summarise(sum(Observation))

ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(
  read_csv(
    "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-11-01T12 27 58Z.csv") ,
  sel_ethn_grps_ins_code=c("African: African","Bangladeshi",
                           "Chinese","Indian","Pakistani","White: ")) %>%
  group_by(Ethnicity,ROB,agegroup) %>%
  summarise(value=sum(Observation))
# cut points for age brackets
age_cutpoints <- as.numeric(gsub(".*?([0-9]+).*", "\\1", 
                                 unique(ons_2021_ethn_age_ROB$agegroup))[-1])
n_age <- length(unique(ons_2021_ethn_age_ROB$agegroup))

# ONS 2011 data (as read in by IBM)
# mapping for IBM input files
data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv")
# read in 2011 ONS data
starting_pop_2011_L_6c <- fcn_readin_or_downloadgithub(url_path = url_list[1],
                                                       folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
                                                       filename="starting_pop_2011_L_6c.csv")
# aggregate
ons_2011_ethn_age_ROB <- left_join(
  starting_pop_2011_L_6c,
  data_col_dict %>% filter(name %in% "ROB") %>% 
    select(num_value,meaning) %>% rename(ROB=num_value)) %>% 
  select(!ROB) %>% rename(ROB=meaning) %>%
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F),
         agegroup=unique(ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(Ethnicity,ROB,agegroup) %>% summarise(value=sum(Value))

# totals (merging all age groups)
# ons_2011_total_pops <- ons_2011_ethn_age_ROB %>% group_by(Ethnicity,ROB) %>%
#     summarise(value=sum(value))

# proportion UK-born in 2011
prop_ukborn_ons2011 <- (ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% sel_ethn_group) %>%
                          group_by(agegroup) %>% summarise(prop_uk=value[ROB %in% "UK"]/sum(value)))$prop_uk
names(prop_ukborn_ons2011) <- unique(ons_2011_ethn_age_ROB$agegroup)

