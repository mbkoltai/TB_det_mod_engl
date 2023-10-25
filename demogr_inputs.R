### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# demographic inputs
# ONS 2021 census: 6 ethnicity of interest, foreign-born/UK-born
#  (White, Indian, Bangl, Pakistani, Black-Afr, Chinese)
sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","White: Other White","White: English")
# 10-15 yr age groups
custom_filtered_2023_10_24T16_38_41Z <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-10-24T16 38 41Z.csv") 
ons2021_age_groups <- gsub("15 and under","0-15",
                           gsub(" to ","-",
                                gsub(" years","",gsub(" years and over","+",
                                  gsub("Aged ","",
                                       unique(custom_filtered_2023_10_24T16_38_41Z$`Age (D) (8 categories)`)) ) )))
# ons2021_age_groups <- c("[0-16)","[16-25)","[25-35)","[35-50)","[50-65)","65+") 
# filtering / aggregating...
ons_2021_ethn_cob <- custom_filtered_2023_10_24T16_38_41Z %>%
  filter(grepl(paste0(sel_ethn_code,collapse="|"),`Ethnic group (20 categories)`) & 
           !`Country of birth (UK) (3 categories)` %in% "Does not apply") %>%
  mutate(ROB=ifelse(grepl("in the UK",`Country of birth (UK) (3 categories)`),
                    "UK-born","foreign-born"),
         agegroup=factor(ons2021_age_groups[`Age (D) (8 categories) Code`],
                         levels=ons2021_age_groups)) %>% 
  rowwise() %>% 
  mutate(ethnicity=sel_ethn_code[unlist(lapply(sel_ethn_code, grepl, `Ethnic group (20 categories)`))],
         ethnicity=case_when(grepl("African",ethnicity) ~ "Black African",
                                           grepl("English",ethnicity) ~ "White British",
                                           .default = ethnicity )) %>% 
  # relocate(ethnicity,ROB,agegroup,Observation,.before = `Countries Code`) %>%
  group_by(ethnicity,ROB,agegroup,`Ethnic group (20 categories)`) %>% summarise(Observation=sum(Observation)) %>%
  group_by(ethnicity,ROB) %>% mutate(perc_pop=Observation/sum(Observation))

# PLOT
sel_var <- c("Observation","perc_pop")[2]
xx <- ons_2021_ethn_cob %>% 
  group_by(ethnicity,ROB) %>% summarise(max_obs=max(Observation),tot_pop=sum(Observation)) %>% rowwise() %>%
  mutate(x_val=ifelse(grepl("foreign",ROB),-1,1)*ifelse(grepl("perc",sel_var),10,3/4*max_obs)/ifelse(grepl("perc",sel_var),1,1e3),
         y_val=ifelse(grepl("foreign",ROB),1,length(ons2021_age_groups)),lab_val=paste0(round(tot_pop/1e3),"K"))
# PLOT
ons_2021_ethn_cob %>% ggplot() +
  geom_bar(aes(x=ifelse(grepl("foreign",ROB),-get(sel_var),get(sel_var))/ifelse(grepl("perc",sel_var),1/100,1e3),
               y=agegroup,fill=ROB),color="black",stat="identity",linewidth=1/4) + 
  facet_wrap(~ethnicity,scales="free_x") +
  geom_text(data=xx,aes(x=x_val,y=y_val,label=lab_val)) +
  xlab(ifelse(sel_var %in% "perc_pop","% popul","thousand ppl")) + ylab("") + theme_bw() + standard_theme
# save
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/ethnicity_",
              ifelse(sel_var %in% "perc_pop","perc_pop","abs_num"),".png"), width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
