# create lists of params

joint_CoB_UK_params <- list()
  joint_CoB_UK_params$max_agelim <- 90
    # this is when immigr inflows shld start in the model. we have data from 1975, but need
  # earlier inflows in the model
  # extra params
# before 1950 we have no death rates, 
# we use the rates to result in 1950 distribution
  joint_CoB_UK_params$CoB_pop_start_year <- 1881
  joint_CoB_UK_params$agestr_data_start_yr <- 1950
  joint_CoB_UK_params$sim_end_yr <- 2020
  joint_CoB_UK_params$imm_data_start_year <- 1975
  joint_CoB_UK_params$imm_flow_sim_start_yr <- 1950
  joint_CoB_UK_params$assumed_imm_flow <- list(
    India="grad",
    Pakistan="grad",
    Bangladesh="grad", # "grad_buildup"
    Sub_Saharan_Africa="grad")
  
  joint_CoB_UK_params$max_t_fromimmigr <- with(joint_CoB_UK_params,sim_end_yr-imm_flow_sim_start_yr)
  joint_CoB_UK_params$age_resol <- 2.5
  joint_CoB_UK_params$fitting_age_res <- 5
  joint_CoB_UK_params$n_init_infect <- 1e3
  # scale up to account for immigr from other countries?
  joint_CoB_UK_params$flag_imm_scaling=F
  joint_CoB_UK_params$scale_start_yr=ifelse(joint_CoB_UK_params$flag_imm_scaling,2000,NA)
  joint_CoB_UK_params$age_rep_struct <- c(6,rep(4,6),6)
  # years after immigration during which there is fast emigration
  joint_CoB_UK_params$fast_emigr_dur <- 7.5
  # before 2004 we have no data on how long ppl stayed, shld we assume the same as after
  # OR set a uniform value (across ages) manually
  joint_CoB_UK_params$fast_emigr_pre2004_manual <- T
  joint_CoB_UK_params$fast_emigr_pre2004_scalefact <- 1/5
  joint_CoB_UK_params$migr_journ_data_start_yr <- 2004
    
  joint_CoB_UK_params$LT_emigr <- 2 # if set to 2 -> no LT emigration
  # DDE (discrete model) parameters
  joint_CoB_UK_params$t_step_CoB=1/2
  joint_CoB_UK_params$CoB_model_type=c("ode","dde")[2]
  joint_CoB_UK_params$scaling_fact_initguess=c(1,1/2,1/5,1/4,1/3)
  
  # ETS data
  l_input$l_ets_plot_multi_cntr  <- lapply(
    c("India","Pakistan","Bangladesh","Sub_Saharan_Africa"), function(k_cntr)
  fcn_df_ETS_plot(
    ETS_file_path = "data/ETS files/ETS_time_since_entry.csv",
    sel_eth = k_cntr, 
    joint_params = joint_CoB_UK_params,
    age_res = 2, 
    tse_res = 2) )
  names(l_input$l_ets_plot_multi_cntr) <- c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS data
# aggregate
l_input <- list()
l_input$l_ONS_data = list()
l_input$l_ONS_data$ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(ons_custom_data=read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-15T22 02 47Z.csv"),
  sel_ethn_grps_ins_code = c("African: African","Bangladeshi",
                             "Chinese","Indian","Pakistani","White"),
  extra_cols="") %>%
  group_by(Ethnicity,ROB,agegroup) %>%
  summarise(value=sum(Observation))

# mapping for IBM input files
joint_CoB_UK_params$data_col_dict <- read_csv(
  "data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv",
                          show_col_types=F)
# age_cutpoints <- as.numeric(gsub(".*?([0-9]+).*", "\\1",
#       unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB$agegroup))[-1])

# read in 2011 ONS data
l_input$l_ONS_data$ons_2011_ethn_age_ROB <- left_join(
  fcn_readin_or_downloadgithub(url_path = url_list[1],
                               folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
                               filename="starting_pop_2011_L_6c.csv"),
  joint_CoB_UK_params$data_col_dict %>% filter(name %in% "ROB") %>% 
    select(num_value,meaning) %>% rename(ROB=num_value)) %>% 
  select(!ROB) %>% rename(ROB=meaning) %>%
  mutate(age_grp=cut(Age,breaks=c(0,as.numeric(gsub(".*?([0-9]+).*", "\\1",
                  unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB$agegroup))[-1]),121),right=F),
         agegroup=unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(Ethnicity,ROB,agegroup) %>% summarise(value=sum(Value)) %>%
  mutate(Ethnicity=gsub("_","-",Ethnicity))
# ROB=paste0(ifelse(grepl("Non",ROB),"foreign",ROB),"-born"),

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS 2021 data by year of arrival

l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrarriv <- fcn_ons_census_agegr_ethn(
  ons_custom_data=read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-17T15 55 27Z.csv"),
  sel_ethn_grps_ins_code = c("African: African","Bangladeshi",
                             "Chinese","Indian","Pakistani","White"),
  extra_cols = "Year of arrival in the UK (11 categories)") %>%
  filter(!(grepl("Born|Does not",`Year of arrival in the UK (11 categories)`) | 
             grepl("UK-born",ROB)) ) %>%
  group_by(Ethnicity,ROB,agegroup,`Year of arrival in the UK (11 categories)`) %>%
  summarise(value=sum(Observation)) %>%
  mutate(yrs_since_arr_min=2021-
           as.numeric(
             str_extract(`Year of arrival in the UK (11 categories)`, "\\b\\d+\\b$")),
         yrs_since_arr_max=2021-
           as.numeric(
             str_extract(`Year of arrival in the UK (11 categories)`, "\\b\\d+\\b")),
         yrs_since_arr_max=ifelse(
           yrs_since_arr_max==50 & yrs_since_arr_min==50,
                                  80,yrs_since_arr_max),
         yrs_since_arr_min=ifelse(yrs_since_arr_min==50,51,yrs_since_arr_min),
         yrs_since_arr_bracket=paste0(yrs_since_arr_min,"-",yrs_since_arr_max),
         yrs_since_arr_bracket=reorder(yrs_since_arr_bracket,yrs_since_arr_min))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ons_2021_ethn_age_ROB_yrly_res

l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2025-02-14T14_28_01Z.csv") %>% 
  select(!contains("Code")) %>%
  filter(grepl("outside",`Country of birth (UK) (3 categories)`) &
         grepl("India|Bang|Pakis|African: African",`Ethnic group (20 categories)`)) %>%
  rename(ethn=`Ethnic group (20 categories)`,
        age=`Age (91 categories)`,
        ROB=`Country of birth (UK) (3 categories)`,
        value=Observation) %>%
  mutate(ROB="foreign-born",
        age=as.numeric(factor(age,levels=unique(age))),
    ethn=case_when(grepl("India",ethn) ~ "India",
                   grepl("Bangl",ethn) ~ "Bangladesh",
                   grepl("Africa",ethn) ~ "Sub_Saharan_Africa",
                   grepl("Pak",ethn) ~ "Pakistan" ))

# ons_2021_ethn_age_ROB_2.5yr_res
if (F) {
l_input$l_ONS_data$ons_2021_ethn_age_ROB_2yr_res <- with(l_input$l_ONS_data,
  ons_2021_ethn_age_ROB_yrly_res %>%
  mutate(age=ifelse(age>90,90,age) ) %>%
  group_by(ethn,ROB,age) %>%
  summarise(value=sum(value)) %>%
  mutate(age_br=ceiling(age/2)) %>%
  group_by(ethn,ROB,age_br) %>%
  summarise(value=sum(value)) )
}
  # uncount(2,.id = "id") %>%
  # mutate(value=value/2,
  #        age_split=age+(1-id)*0.5,
  #       age_br=ceiling(age_split/2.5)) %>%
  # group_by(ethn,ROB,age_br) %>%
  # summarise(value=sum(value)) )




# ons data age structure
if (F) {
l_input$l_ONS_data$ons_ethn_age_res <- with(l_input$l_ONS_data,
      bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
                ons_2021_ethn_age_ROB %>% mutate(year=2021))) %>%
  filter(grepl("Ban|India|Pakis|Africa",Ethnicity) &
           grepl("foreign",ROB)) %>%
  uncount(2) %>%  # Duplicate each row, creating two rows for each agegroup
  group_by(Ethnicity,year,agegroup) %>%
  mutate(value=value/2,  # Split the value column in half
         agegroup_plus=paste0(agegroup, "_",row_number())) %>%
  group_by(Ethnicity,year) %>%
  mutate(age_num=row_number(),
         prop_pop=value/sum(value))
}

# EW_age_by_single_year (entire EW popul)
l_input$l_ONS_data$EW_2021_2yr_age_res <- read_csv(paste0("data/demogr_migration_data/ONS_demographics/",
"TS007-2021-3-filtered-2025-01-23T17_56_40Z_age_by_single_year.csv")) %>%
group_by(`Age (101 categories) Code`) %>%
summarise(age=`Age (101 categories) Code`,value=Observation) %>%
select(!`Age (101 categories) Code`) %>%
mutate(age_cat=ifelse(age>=89,89,age),
       age_br=ceiling((age_cat+1)/2)) %>%
group_by(age_br) %>%
summarise(value=sum(value))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# positivity data from TB-predict

l_input$TB_predict <- list()
l_input$TB_predict$raw <- read_csv("data/TB_PREDICT_data/PREDICT_data_for_NG_2020-11-30_JET.csv")

# columns:
# ethnicity, countryofbirth, dateofentry, yearssinceentry,
# tspot_result
# Negative            Positive            <NA> 
# 6293                1580                1551 
#
# qfngit_result
# indeterminate negative  positive          <NA> 
#   124          6678          2153         915 
#
# pos_either
# Negative Positive     <NA> 
#   6643     2540      687 

# extract positivity data 
l_input$TB_predict$positivity <- l_input$TB_predict$raw %>%
  # mutate(yearsinuk=round(yearsinuk)) %>%
  filter(ukborn %in% "No" & yearsinuk>=0 & reasonforscreening %in% "Migrant") %>%
  mutate(dateofentry=dmy(dateofentry),
          dateofentry=if_else( as.numeric(format(dateofentry, "%Y")) > 2015, 
      as.Date(format(dateofentry, "19%y-%m-%d")), 
      dateofentry ),
    yearoftest=year(dateofentry + days(round(yearsinuk*365))),
    yearsinuk=round(yearsinuk)) %>%
  group_by(ethnicity,age,yearsinuk,yearoftest) %>%
  summarise(tspot_pos_prop=sum(tspot_result %in% "Positive")/
              sum(tspot_result %in% c("Positive","Negative")),
            n_tspot_def=sum(tspot_result %in% c("Positive","Negative")),
            qfn_pos_prop=sum(qfngit_result %in% "positive")/
              sum(qfngit_result %in% c("positive","negative")),
            n_qfn_def=sum(qfngit_result %in% c("positive","negative")) ) %>%
  pivot_longer(!c(ethnicity,age,yearsinuk,yearoftest)) %>%
  mutate(test_type=ifelse(grepl("qfn",name),"qfn","tspot"),
         data_type=ifelse(grepl("pos_prop",name),"prop_pos","n_test")) %>%
  select(!name) %>% 
  pivot_wider(names_from=data_type) %>%
  mutate(n_pos=prop_pos*n_test)

l_input$TB_predict$yrs_in_uk_cutoff <- 5
l_input$TB_predict$ntest_cutoff <- 2
l_input$TB_predict$average_lag <- mean(l_input$TB_predict$positivity$yearsinuk[
                grepl("India|Bangl|Pakis|Afric",l_input$TB_predict$positivity$ethnicity) & 
                l_input$TB_predict$positivity$yearsinuk<=5])
l_input$TB_predict$average_testyear <- round(mean(l_input$TB_predict$positivity$yearoftest[
                              grepl("India|Bangl|Pakis|Afric",l_input$TB_predict$positivity$ethnicity)]))

# aggregated
l_input$TB_predict$df_aggreg <- l_input$TB_predict$positivity %>%
  filter(grepl("India|Bangl|Pakis|Afric",ethnicity) & 
          yearsinuk<=l_input$TB_predict$yrs_in_uk_cutoff) %>%
  mutate(n_pos=ifelse(is.nan(n_pos),NA,n_pos)) %>%
  group_by(ethnicity,test_type,age) %>%
  summarise(n_pos=sum(n_pos,na.rm=T),
            n_test=sum(n_test),
            prop_pos=n_pos/n_test) %>%
  mutate( # trail_NA=rev(cumsum( rev(n_test) >= l_input$TB_predict$ntest_cutoff )) !=0,
         roll_mean=rollmean(prop_pos,fill=NA,k=3))

# aggregate over test types too
l_input$TB_predict$df_aggreg_eth_age <- l_input$TB_predict$df_aggreg %>%
  group_by(ethnicity,age) %>%
  summarise(n_pos=sum(n_pos),
            n_test=sum(n_test),
            prop_pos=n_pos/n_test)

# aggregate into 2 yr brackets
l_input$TB_predict$df_eth_age_2yr <- l_input$TB_predict$df_aggreg_eth_age %>%
  mutate(age_bracket=ceiling((age+1)/2)) %>%
  group_by(age_bracket,ethnicity) %>%
  summarise(n_pos=sum(n_pos), 
            n_test=sum(n_test)) %>%
  mutate(prop_pos=n_pos/n_test,
          age=age_bracket*2,
    ethnicity=case_when(
      grepl("Africa",ethnicity) ~ grep(pattern="Afric",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res$ethn),value=T),
      grepl("India",ethnicity) ~ grep(pattern="India",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res$ethn),value=T),
      grepl("Pak",ethnicity) ~ grep(pattern="Pak",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res$ethn),value=T),
      grepl("Bangl",ethnicity) ~ grep(pattern="Bangl",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age_ROB_yrly_res$ethn),value=T) ))

with(l_data$TB_predict$df_eth_age_2.5yr,plot(age[grepl("Ind",ethnicity)],
  prop_pos[grepl("Ind",ethnicity)],type="b",ylim=c(0,1),ylab="prop posit",xlim=c(0,100)) )

with(l_input$TB_predict$df_eth_age_2yr, lines(age[grepl("Ind",ethnicity)], 
  prop_pos[grepl("Ind",ethnicity)],col="red") )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# contact matrices

# load Prem matrices
load("data/contact_matr/contact_all.rdata")
l_input$l_cont_matr <- list()
l_input$l_cont_matr$UK <- fcn_decr_resol_cont_matr(
  fcn_add_extra_cols_cont_matr(
    fcn_incr_resol_cont_matrix(contact_all$GBR,n_x=5),
    n_add=5),n_merge=2)

# PLOT
with(joint_CoB_UK_params,
fcn_matrix_to_df(mat = l_input$l_cont_matr$UK) %>%
  mutate(norm_val=value/max(value)) %>%
ggplot(aes(factor(row*2),factor(col*2),fill=norm_val)) +
  # facet_wrap(~name,nrow = 2) +
  geom_tile(color="grey") +
  geom_text(aes(label=round(norm_val,2)),color="white",size=3.5) +
  scale_y_discrete(limits = rev(as.character((1:ncol(l_input$l_cont_matr$UK))*2)) ) +
  ggtitle(paste0("UK all contacts, max:",round(max(l_input$l_cont_matr$UK),1))) + 
  xlab("age (contactee)") + ylab("age (contactor)") + 
  theme_bw() )
# SAVE
if (F) {
paste0("output/cont_matr/contact_matr_uk.pdf") %>% 
      ggsave(width=40,height=20,units="cm")
}

# per capita (CONTACTEE) rate
l_input$l_cont_matr$UK_per_cap <- with(l_input, t(t(l_cont_matr$UK)/
              l_ONS_data$EW_2021_2yr_age_res$value ))
# multiply by ethnic populs (scaled by ratio of totals)
l_input$l_cont_matr$immigrs <- with(l_input, 
  lapply(unique(l_ONS_data$ons_2021_ethn_age_ROB_2yr_res$ethn), function(x)
  t(t(l_cont_matr$UK_per_cap)*(l_ONS_data$ons_2021_ethn_age_ROB_2yr_res %>% 
    filter(grepl(x,ethn)))$value)*sum(l_ONS_data$EW_2021_2yr_age_res$value)/
            sum( (l_ONS_data$ons_2021_ethn_age_ROB_2yr_res %>% 
                filter(grepl(x,ethn)))$value)  )  )
names(l_input$l_cont_matr$immigrs) <- names(l_cntr_spec_params)

# assign
for (k_ct in names(l_data$l_cont_matr$immigrs)) {
  l_cntr_spec_params[[k_ct]]$cont_matr_uk <- l_data$l_cont_matr$immigrs[[k_ct]]
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# migration data sources
l_migr<-list()
l_migr$south_asian_immigr_1975_2015 <- read_csv(
  "data/demogr_migration_data/ONS_migration_tables/south_asian_immigr_1975_2015.csv") %>%
  filter(agegroup %in% "All" & type %in% "inflow") %>%
  mutate(year=min(year,na.rm=T):max(year,na.rm=T),
         mean=as.numeric(mean)*1e3)
# plot(south_asian_immigr_1975_2015$year,
#   south_asian_immigr_1975_2015$mean,type="b")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Migrant Journey data
l_migr$migrant_journey_totals <- read_csv(
  "data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  filter(grepl("India|Pakis|Bangl|Africa",Country) & EntryYear<2020) %>%
  group_by(EntryYear,Visa,Country) %>%
  summarise(value=unique(I0)) %>%
  group_by(EntryYear,Country) %>%
  summarise(value=sum(value))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# totals from Intern Pass survey
l_migr$bangl_india_pak_1975_2000_total_migr <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
  "bangl_india_pak_1975_2000_total_migr.csv"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# totals from IPS LTIM
l_migr$IPS_LTIM_2000_2019 <- read_csv(paste0(
  "data/demogr_migration_data/ONS_migration_tables/",
  "International Passenger Survey 4.07, sex by age by citizenship/",
  "Bangl_Pakist_India_SubSahAfr_2000_2019_IPS_LTIM.csv")) %>% 
  mutate(name="IPS_LTIM",mean=mean*1e3,CI=CI*1e3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

l_migr$IPS_1975_2015 <- read_csv(
  paste0("data/demogr_migration_data/ONS_migration_tables/",
         "3.24ipscitizenshipoldandnewcountrygroupings1975to2015_inflow.csv")) %>%
  fill(`Year of Interview`) %>% 
  mutate(mean_thousand=as.numeric(mean_thousand)*1e3) 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# aggregate all
l_input$l_migr <- with(l_migr,
bind_rows(
    south_asian_immigr_1975_2015 %>% 
      select(year,mean) %>% 
      rename(value=mean) %>% 
      mutate(name="IPS_LTIM",region="South Asia"),
      # %>% filter(grepl("South Asia|Sub_Saharan_Africa",region)),
    # country only
    migrant_journey_totals %>%
    # filter(Country %in% joint_CoB_UK_params$sel_eth_group) %>% 
    # select(!Country) %>%
    rename(region=Country,year=EntryYear) %>% 
    mutate(name="MigrantJ"), # region=joint_CoB_UK_params$sel_eth_group,
    # EU/Non-EU categs
    read_csv("data/demogr_migration_data/ONS_migration_tables/immigration_1964_to_2019.csv") %>% 
      select(year,Non_EU) %>% 
      mutate(value=Non_EU*1e3) %>% 
      select(!Non_EU) %>% 
      mutate(region="Non-EU",name="IPS_combined"),
    # specific data for South Asian cntrs
    bangl_india_pak_1975_2000_total_migr %>%
      mutate(value=value*1e3,name="IPS") %>%
      select(!CI),
      # filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>% 
      # region=joint_CoB_UK_params$sel_eth_group
    IPS_LTIM_2000_2019 %>% rename(value=mean) %>%
      # filter(grepl(joint_CoB_UK_params$sel_eth_group,region)) %>%
      select(!CI),
    IPS_1975_2015 %>% 
      rename(year=`Year of Interview`,
      region=Citizenship,
      value=mean_thousand) %>%
      mutate(name="IPS_1975_2015") %>% 
      filter(!is.na(value)) %>%
      group_by(name) ) )

rm(l_migr)

if (F) {
  l_data$l_migr %>%
  mutate(region=gsub("_","-",ifelse(grepl("SUB-SAHARAN",region),
          "Sub_Saharan_Africa",region)),
        source_type=ifelse(grepl("IPS",name),"IPS",name)) %>%
  filter(region %in% gsub("_","-",names(l_cntr_spec_params))) %>%
  mutate(source_type=gsub("MigrantJ","Migrant Journey",source_type)) %>%
ggplot(aes(x=year,y=value/1e3,color=source_type,group=name)) + # 
    facet_wrap(~region,scales="free") + geom_line() + geom_point() + 
    xlab("") + ylab("number of immigrants (1000s)") +
    labs(color="data source") +
    scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
    scale_y_continuous(limits=c(0,NA)) + # ,expand=expansion(add=c(0.3,0.3))
    theme_bw() + joint_CoB_UK_params$standard_theme +
    theme(legend.position="top",legend.title=element_blank(),
      legend.text=element_text(size=24))
# save
ggsave(paste0("output/demogr_migration_data_plots/immigr_data_sources_thousand_ppl.pdf"),
         width=48,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# country specific input list

l_cntr_spec_params$India$