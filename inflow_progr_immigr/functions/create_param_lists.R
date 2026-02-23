# create lists of params

joint_params <- list()

# name of cntrs
joint_params$cntr_names <- c("India","Pakistan","Bangladesh","Sub_Saharan_Africa")
# plotting theme
joint_params$standard_theme <- theme( # for publ plots
                        plot.title=element_text(hjust=0.5,size=22),
                        axis.text.x=element_text(size=15,angle=90,vjust=1/2),
                        axis.text.y=element_text(size=15),
                        axis.title.x=element_text(size=20),
                        axis.title.y=element_text(size=20),
                        strip.text=element_text(size=22),
                        legend.text=element_text(size=20),
                        legend.title=element_text(size=22),
                        text=element_text(family="sans") )

  joint_params$CoB_pop_start_year <- 1881
  joint_params$agestr_data_start_yr <- 1950
  joint_params$sim_end_yr <- 2020
  # we have immigr data from 1975
  joint_params$imm_data_start_year <- 1975
  joint_params$migr_journ_start_year <- 2004
  # this is when immigr inflows start in the model
  joint_params$imm_flow_sim_start_yr <- 1950
  joint_params$assumed_imm_flow <- list(
                  India="grad",
                  Pakistan="grad",
                  Bangladesh="grad",
                  Sub_Saharan_Africa="grad")
  # if CoB model needs to be solved as ODE, max runtime
  joint_params$t_max_ODE <- 200
  
  # max time-since-entry for immigrants
  joint_params$max_t_fromimmigr <- with(joint_params,sim_end_yr-imm_flow_sim_start_yr)
  # age resol
  joint_params$d_age <- 2
  # upper age limit
  joint_params$max_agelim <- 90
  # number age groups
  joint_params$n_age <- with(joint_params,max_agelim/d_age)
  joint_params$n_dim <- with(joint_params,n_age*max_t_fromimmigr/d_age)
  
  # joint_params$fitting_age_res <- 2
  joint_params$n_init_infect <- 1e3
  # scale up to account for immigr from other countries?
  joint_params$flag_imm_scaling$truthval <- F
  if (joint_params$flag_imm_scaling) {
    
  joint_params$flag_imm_scaling$start_yr <- 2000
  # load data
  l_input$immigr_scaling <- lapply(joint_params$cntr_names, function(x)
    (read_csv(
      file="data/demogr_migration_data/immigr_other_cntrs_scaling.csv") %>%
    mutate(Ethnicity=ifelse(grepl("Sahara",Ethnicity),
                grep("Sahara",joint_params$cntr_names,value=T),Ethnicity)) %>%
    filter(Ethnicity %in% joint_params$cntr_names) %>%
    rowwise() %>%
    mutate(
    age_min = case_when(str_detect(agegroup,"under") ~ 0,  # "Aged 14 years and under" -> min = 0
      TRUE ~ as.numeric(str_extract(agegroup, "\\d+")) ),   # Extract first number
    age_max = case_when(
      str_detect(agegroup,"over") ~ 90,  # "Aged 75 years and over" -> max = 90
      str_detect(agegroup,"under") ~ 15,
      TRUE ~ as.numeric(unlist(str_extract_all(agegroup,"\\d+"))[2])+1)) %>% # Extract 2nd number 
    uncount(weights=age_max-age_min) %>%
    group_by(Ethnicity,agegroup) %>%
    mutate(age=seq(from=unique(age_min),by=1,length.out=n())) %>%
    ungroup() %>%
    mutate(age_br=ceiling((age+1)/2)) %>%
    group_by(Ethnicity,age_br) %>%
    summarise(value=mean(scaling_fact)) %>%
      filter(Ethnicity %in% x))$value )
  
  names(l_input$immigr_scaling) <- joint_params$cntr_names
    message("scaling up immigration numbers (bc of immigr. from other countries)")

  }
  # joint_params$age_rep_struct <- c(6,rep(4,6),6)
  # years after immigration during which there is fast emigration
  # joint_params$fast_emigr_dur <- 7.5
  
  # before 2004 we have no data on how long ppl stayed, shld we assume the same as after
  # OR set a uniform value (across ages) manually
  joint_params$assumed_imm_flow <- list(
    India="grad",
    Pakistan="grad",
    Bangladesh="grad", # "grad_buildup"
    Sub_Saharan_Africa="grad")
  
  # joint_params$fast_emigr_pre2004_manual <- F
  # if (joint_params$fast_emigr_pre2004_manual) {
  #       joint_params$fast_emigr_pre2004_scalefact <- 1/5
  #       joint_params$migr_journ_data_start_yr <- 2004
  #   }
  # joint_params$LT_emigr <- 2 # if set to 2 -> no LT emigration
  
  # DDE (discrete model) parameters
  joint_params$t_step_CoB <- 1/2
  joint_params$t_step_uk <- 1/4
  joint_params$CoB_model_type <- c("ode","dde")[2]
  # init guesses when solving CoB SEIR model algebraically
  joint_params$scaling_fact_initguess <- c(1,1/2,1/5,1/4,1/3)
  joint_params$var_types <- c("S","Ls","Lf","I","R")
  joint_params$flag_init_cond <- F
  
  # variable infectiousness by age (uniform by default)
  joint_params$vect_infness <- list(
    1, # rep(1,joint_params$n_age)
    with(list( xval=0:(joint_params$n_age-1), 
               ymin=1/20,x_half=8,k=4), 
         ymin + (1-ymin)*((max(xval)^k+x_half^k)/max(xval)^k)*(xval^k)/(xval^k+x_half^k))
  )[[1]]

  # ageing matrix for CoB
  joint_params$K_age_CoB <- matrix(0,joint_params$n_age,joint_params$n_age)
  diag(joint_params$K_age_CoB) <- (-1/joint_params$d_age)
  # diag(joint_params$K_age_CoB)[joint_params$n_age] <- 0
  joint_params$K_age_CoB[with(joint_params,cbind(1:n_age,1:n_age-1))] <- 1/joint_params$d_age  
  # ageing matrix for UK
#   joint_params$K_age <- matrix(0,nrow=joint_params$n_dim,ncol=joint_params$n_dim)
#   # diag(joint_params$K_age) <- (-1/joint_params$d_age)
# for (k_tse in 2:with(joint_params,n_dim/n_age)) {
#   for (k_age in 2:joint_params$n_age) {
#     n_row_target <- (k_tse-1)*joint_params$n_age+k_age
#     n_col_source <- (k_tse-1-1)*joint_params$n_age + (k_age-1)
#       joint_params$K_age[n_row_target,n_col_source] <- 1/joint_params$d_age
#     }
#   }
#   rm(k_age,k_tse)
  
  ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
  # fixed and fitting params
  joint_params$all_adj_params <- c("p_F","sigma_F",
                                   "slowprogr_baseval","slow_progr_expdep",
                                   "k_recov","k_TB_death",
                                   "foi_cob","foi_uk",
                                    "cob_trend_coeff", "uk_trend_coeff", 
                                    "cob_trend_yr", "uk_trend_yr")
  # joint_params$fit_param_names <- c("p_F","sigma_F",
  #                                   "slow_progr_expdep",
  #                                   "foi_uk","foi_cob")
  
  # fixed params
  # joint_params$fixed_param_vals <- as.list(grep(pattern="foi",
  #   with(joint_params,setdiff(all_adj_params,fit_param_names)),value=T,invert=T))
  # names(joint_params$fixed_param_vals) <- grep(pattern="foi",
  #                            with(joint_params,setdiff(all_adj_params,fit_param_names)),
  #                            value=T,invert=T)
  # fix_param_values <- c("slowprogr_baseval"=1e-6,"k_recov"=0.5,"k_TB_death"=0)
  # Assign the corresponding values to joint_params$fixed_param_vals
  joint_params$fixed_param_vals <- c("slowprogr_baseval"=1e-6,"k_recov"=0.5,"k_TB_death"=0)
  # [intersect(names(fix_param_values),
  #                   names(joint_params$fixed_param_vals))] <- fix_param_values[
  #                     intersect( names(fix_param_values),
  #                                names(joint_params$fixed_param_vals) )]
  rm(fix_param_values)
  
  # SET FOI by CoBs
  # if (any( grepl("foi", names(joint_params$fixed_param_vals) ) )) {
  #   joint_params$fixed_param_vals$foi_cob <- as.list(
  #     rep(0.1,length(l_cntr_spec_params)) )
  #   names(joint_params$fixed_param_vals$foi_cob) <- names(l_cntr_spec_params)
  # }
  
  # ORDER list elements by class and name
  joint_params <- joint_params[order(vapply(joint_params, 
    function(x) if (is.list(x)) {"list"} else {class(x)[1]}, character(1)), 
    names(joint_params))]
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# ETS data

l_input <- list()
l_input$l_ets_plot_multi_cntr  <- fcn_create_ets_data_struct(
  ETS_file_path = "data/ETS files/ETS_timesinceent_ukentyr_100226_v2_NEW_TSE.csv",
  joint_pars = joint_params)
  
#   lapply(
#     joint_params$cntr_names, function(k_cntr)
#   fcn_df_ETS_plot(
#     ETS_file_path = "data/ETS files/ETS_time_since_entry.csv",
#     sel_eth = k_cntr, 
#     joint_params = joint_params,
#     age_res=2,
#     tse_res=2) ) #  %>% rename(n_tse=n_t_5yr)
# 
# names(l_input$l_ets_plot_multi_cntr) <- c("India","Pakistan",
#                                           "Bangladesh","Sub_Saharan_Africa")

# check plot
# lapply(names(l_input$l_ets_plot_multi_cntr),
#   function(x) l_input$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
#     mutate(country=x)) %>%
#   bind_rows() %>%
#   group_by(n_tse,country) %>%
#   summarise(value=sum(value,na.rm=T)) %>%
# ggplot(aes(x=n_tse,y=value,group=1)) + facet_wrap(~country) +
#   geom_line() + theme_bw() + joint_params$standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS data

# mapping for IBM input files
joint_params$data_col_dict <- read_csv(
  "data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv",
                          show_col_types=F)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS 2021 data by year of arrival

if (F) {
l_input$l_ONS_data$ons_2021_ethn_age_yrarriv <- fcn_ons_census_agegr_ethn(
  ons_custom_data=read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-17T15 55 27Z.csv"),
  sel_ethn_grps_ins_code = c("African: African",
                             "Bangladeshi",
                             "Indian","Pakistani","White"),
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
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# 2021 census age res
l_input$l_ONS_data$ons_2021_ethn_age <- read_csv(
  # by country of birth
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2025-04-14T13_16_55Z.csv") %>%
  select(!contains("Code")) %>%
  rename(country_of_birth=`Country of birth (extended) (190 categories)`,
        age=`Age (91 categories)`) %>%
  filter(grepl("Africa|India|Bangladesh|Pakistan",country_of_birth)) %>%
  filter(!grepl("North Africa|not otherwise|St Helena",country_of_birth)) %>%
  mutate(ethn=ifelse(grepl("Africa",country_of_birth),
                grep("Afr",l_params$joint$cntr_names,value=T),country_of_birth),
         ethn=sub(".*: ","",ethn),
         age=case_when(
                grepl("under",age) ~ 0,
                grepl("over",age) ~ 89,
                TRUE ~ as.numeric(str_extract(age, "\\d+"))),
        year=2021 ) %>%
  group_by(ethn,age) %>%
  summarise(value=sum(Observation))
  
  # by etnicity
  # read_csv(
  # "data/demogr_migration_data/ONS_demographics/custom-filtered-2025-03-25T17_18_56Z.csv") %>%
  # rename(ethn=`Ethnic group (20 categories)`,
  #       age=`Age (91 categories)`,
  #       COB=`Country of birth (UK) (3 categories)`,
  #       value=Observation) %>%
  # select(ethn,age,COB,value) %>%
  # mutate(ethn=case_when(grepl("White",ethn) ~ "White",
  #                              grepl("Bangl",ethn) ~ "Bangladesh",
  #                              grepl("Indian",ethn) ~ "India",
  #                              grepl("Pakistani",ethn) ~ "Pakistan",
  #                              grepl("African: African",ethn) ~ 
  #                                   grep(pattern="Afric",joint_params$cntr_names,value=T),
  #                              .default = ethn ) ) %>%
  # filter(ethn %in% joint_params$cntr_names & grepl("outside",COB)) %>%
  # mutate(age=ifelse(grepl("under",age),
  #           as.numeric(str_extract(age,"\\d+"))-1,
  #           as.numeric(str_extract(age, "\\d+")) ),
  #   age=ifelse(age>=joint_params$max_agelim,joint_params$max_agelim-1,age),
  #   year=2021 ) %>% 
  # group_by(ethn,age,year) %>%
  # summarise(value=sum(value))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# 2011 census
l_input$l_ONS_data$ons_2011_ethn_age <- read_csv(
  "data/demogr_migration_data/ONS_demographics/2011census/CoB_age_detailed_4265481622532287.csv",
  skip=10,n_max=22) %>% select(!contains("All categ")) %>%
  filter(!grepl("All categ",Age)) %>%
  rename(age=Age) %>%
  pivot_longer(!age) %>%
  mutate(age=factor(age,levels=unique(age)),
         ethn=case_when(
            grepl("India",name) ~ "India",
            grepl("Bangl",name) ~ "Bangladesh",
            grepl("Pakist",name) ~ "Pakistan",
            grepl("Africa",name) ~ grep("Africa",joint_params$cntr_names,value=T)) ) %>%
  group_by(ethn,age) %>%
  summarise(value_tot_age_gr=sum(value)) %>%
  mutate(age_min=as.numeric(str_extract(as.character(age), "\\d+")),  # Extract first number
    age_max=as.numeric(str_extract(as.character(age),"(\\d+)$")) + 1,  # Extract last number and add 1
    age_max=ifelse(str_detect(as.character(age),"and over"), NA, age_max),  # Handle "85 and over"
    age_dur=ifelse(is.na(age_max),5,age_max-age_min)) %>%
  uncount(age_dur,.remove = F) %>%  # Expand rows by number of years
  rename(age_group=age) %>%
  group_by(ethn,age_group) %>%
  mutate(age=age_min+row_number()-1) %>%
  left_join(l_input$l_ONS_data$ons_2021_ethn_age %>% 
            rename(value2021=value) %>% select(!year)) %>%
  group_by(ethn,age_group) %>%
  mutate(prop_in_agegr_2021=value2021/sum(value2021)) %>%
  ungroup() %>%
  # distribute numbers equally except for last group
  mutate(value=ifelse(age==joint_params$max_agelim-1,value_tot_age_gr*prop_in_agegr_2021,
                          value_tot_age_gr/age_dur),
         year=2011)
  
# bind to one datafr
l_input$l_ONS_data$ons_2011_2021_eth_age <- with(l_input$l_ONS_data,
  bind_rows(
    ons_2011_ethn_age,
    ons_2021_ethn_age
    ) ) %>%
  mutate(age_br=ceiling((age+1)/joint_params$d_age),
         age_br=ifelse(age_br>joint_params$n_age,joint_params$n_age,age_br)  ) %>%
  group_by(ethn,year,age_br) %>% # ,ROB
  summarise(value=sum(value)) %>%
  ungroup() %>%
  mutate(age=age_br*joint_params$d_age)

# PLOT
# l_input$l_ONS_data$ons_2011_2021_eth_age  %>% 
#   ggplot(aes(x=age,y=value,group=year,color=factor(year))) + facet_wrap(~ethn) + 
#   geom_line() + theme_bw()

# l_input$l_ONS_data[c("ons_2011_ethn_age","ons_2021_ethn_age")] <- NULL

# EW_age_by_single_year (entire EW popul)
l_input$l_ONS_data$EW_2021_2yr_age_res <- with(joint_params, 
                                               read_csv(
  paste0("data/demogr_migration_data/ONS_demographics/",
  "TS007-2021-3-filtered-2025-01-23T17_56_40Z_age_by_single_year.csv")) %>%
  
      group_by(`Age (101 categories) Code`) %>%
  summarise(age=`Age (101 categories) Code`,value=Observation) %>%
  select(!`Age (101 categories) Code`) %>%
  mutate(age_cat=ifelse(age>=(max_agelim-1),
                      max_agelim-1,age),
       age_br=ceiling((age_cat+1)/2)) %>%
  group_by(age_br) %>%
  summarise(value=sum(value)) %>%
  mutate(age=age_br*d_age) )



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
l_input$TB_predict$average_testyear <- round(
                  mean(l_input$TB_predict$positivity$yearoftest[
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
  mutate(age_bracket=ceiling((age+1)/joint_params$d_age)) %>%
  group_by(age_bracket,ethnicity) %>%
  summarise(n_pos=sum(n_pos), 
            n_test=sum(n_test)) %>%
  mutate(prop_pos=n_pos/n_test,
          age=age_bracket*joint_params$d_age,
    ethnicity=case_when(
      grepl("Africa",ethnicity) ~ grep(pattern="Afric",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn),value=T),
      grepl("India",ethnicity) ~ grep(pattern="India",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn),value=T),
      grepl("Pak",ethnicity) ~ grep(pattern="Pak",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn),value=T),
      grepl("Bangl",ethnicity) ~ grep(pattern="Bangl",
                      unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn),value=T) ))

# with(l_data$TB_predict$df_eth_age_2.5yr,plot(age[grepl("Ind",ethnicity)],
#   prop_pos[grepl("Ind",ethnicity)],type="b",ylim=c(0,1),ylab="prop posit",xlim=c(0,100)) )
# 
# with(l_input$TB_predict$df_eth_age_2yr, plot(age[grepl("Ind",ethnicity)],
#   prop_pos[grepl("Ind",ethnicity)],col="red",type="b") )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Latent TB prevalence data from Tuberculosis in England, 2024 report 
# gov.uk/government/publications/tuberculosis-in-england-2024-report/tuberculosis-prevention-england-2023

l_params$data$latent_testing_2019_2023 <- read_csv(
  "data/Tuberculosis-in-England-reports/latent_testing_2019_2023.csv") %>%
  filter(grepl("Number|Positive",name)) %>%
  group_by(categ,year,name) %>%
  summarise(value=sum(value,na.rm = T)) %>%
  pivot_wider(names_from="name") %>%
  mutate(prop_tested=`Number of eligible new entrant migrants tested`/
          `Number of eligible new entrant migrants`,
    positivity=`Positive tests`/
      `Number of eligible new entrant migrants tested`) %>%
  pivot_longer(!c(categ,year)) %>%
  filter(grepl("SSA|India|Pakis|Bangl",categ)) %>%
  mutate(categ=ifelse(categ %in% "SSA","Sub_Saharan_Africa",categ)) %>%
  rename(CoB=categ)

# PLOT
if (F) {
l_params$data$latent_testing_2019_2023 %>%
    mutate(var_categ=ifelse(grepl("migrants tested|Positive",name),"n_test",name),
           var_categ=ifelse(grepl("positivity|prop_tested",name),
             "proportion tested/\npositive",var_categ),
           var_categ=gsub("Number of eligible","Number of eligible\n",var_categ)  ) %>%
ggplot(aes(x=year,y=value,group=name,fill=name)) + # 
  facet_grid(var_categ~CoB,scale="free_y") +
  geom_bar(stat="identity",position="dodge",color="black") + labs(fill="") +
  xlab("") + ylab("") + guides(fill=guide_legend(nrow=2)) +
  scale_x_continuous(breaks=unique(l_params$data$latent_testing_2019_2023$year)) + 
  scale_y_continuous(limits=c(0,NA)) + ggtitle("latent TB testing") +
  theme_bw() + l_params$joint$standard_theme + 
  theme(legend.position="top")
  # SAVE
  "output/demogr_migration_data_plots/Tuberculosis-in-England-reports/latent_testing_2019_2023.pdf" %>% 
      ggsave(width=40,height=30,units="cm")
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# data on CXR+sputum positivity 2005-2019

l_params$data$preentry_cxr_2005_2019 <- with(list(
  preentry_cxr_2005_2019=read_csv(
    "data/Tuberculosis_in_England_data/preentry_screening_reports_extract.csv") ),
bind_rows(
preentry_cxr_2005_2019 %>% 
  filter(year %in% "2005-2013") %>%
  slice(rep(1,length(2005:2013))) %>%
  mutate(across(where(is.numeric), ~ ./length(2005:2013) ),
         rate_per_100k=1e5*n_TB_posit/n_applicants,
         year=2005:2013),
preentry_cxr_2005_2019 %>% 
  mutate(year=as.numeric(year)) %>%
  filter(!is.na(year)) 
  ) ) %>%
  mutate(prop_pos=rate_per_100k/1e5) %>%
  select(!rate_per_100k)

if (F) {
  l_params$data$preentry_cxr_2005_2019 %>%
    ggplot(aes(x=year,y=prop_pos*100)) + 
    geom_bar(stat = "identity") + # geom_point() +
    xlab("") + ylab("% TB positive") +
    scale_x_continuous(breaks=2005:2019) +
    theme_bw() + l_params$joint$standard_theme
    # SAVE
  "output/demogr_migration_data_plots/Tuberculosis-in-England-reports/preentry_cxr_2005_2019.pdf" %>% 
      ggsave(width=40,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# prevalence of positive chest x-rays (CXR)

subsah_afr_list <- c("Nigeria", "South Africa", "Ghana", "Zimbabwe", "Kenya", "Uganda", "Sudan",
  "Zambia", "Cameroon", "Ethiopia", "Botswana", "Malawi",
  "Tanzania, United Republic Of", "Sierra Leone", "Gambia, The", "Namibia",
  "Rwanda", "Angola", "Côte d'Ivoire", "Congo, The Democratic Republic Of",
  "Mozambique", "Senegal", "Madagascar", "Burundi")

l_params$data$cxr_preentry_2021_2023 <- read_csv(
  "data/Tuberculosis-in-England-reports/CXR_tests_positive_2021_2023_by_cntr.csv") %>%
  filter(`Country of screening` %in% c("India","Pakistan","Bangladesh", subsah_afr_list)) %>%
  mutate(CoB=ifelse(`Country of screening` %in% subsah_afr_list,
              "Sub_Saharan_Africa",`Country of screening`)) %>%
  pivot_longer(!c(`Country of screening`,year,CoB,`IOM or non-IOM`)) %>%
  group_by(CoB,year,name) %>%
  summarise(value=sum(value)) %>%
  pivot_wider(names_from = "name") %>%
  mutate(positivity=`Number of people with confirmed TB`/`Number of people screened`)
  
# plot
if (F){
  l_params$data$cxr_preentry_data %>%
    pivot_longer(!c(CoB,year)) %>%
    mutate(categ=ifelse(grepl("confirmed|posit",name),"positive","n_test")) %>%
    mutate(categ=ifelse(grepl("confirmed",name),"n_positive",categ),
           categ=ifelse(grepl("positivity",name),"rate \nper 100k",categ) ) %>%
ggplot(aes(x=year,y=value*ifelse(grepl("positivity",name),1e5,1),group=name,fill=name)) + 
  facet_grid(categ~CoB,scale="free_y") + 
  geom_bar(stat="identity",position="dodge") + labs(fill="") +
  xlab("") + ylab("") + guides(fill=guide_legend(nrow=2)) +
  scale_x_continuous(breaks=unique(l_params$data$cxr_preentry_data$year)) + 
  scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + l_params$joint$standard_theme + ggtitle("pre-entry CXR") +
  theme(legend.position="top")
  # SAVE
  "output/demogr_migration_data_plots/Tuberculosis-in-England-reports/CXR_2021_2023.pdf" %>% 
      ggsave(width=40,height=20,units="cm")
  
}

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
with(joint_params,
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
  lapply(unique(l_ONS_data$ons_2021_ethn_age$ethn), function(x)
  t(t(l_cont_matr$UK_per_cap)*(l_ONS_data$ons_2021_ethn_age %>% 
    filter(grepl(x,ethn)))$value)*sum(l_ONS_data$EW_2021_2yr_age_res$value)/
            sum( (l_ONS_data$ons_2021_ethn_age %>% 
                filter(grepl(x,ethn)))$value)  )  )
names(l_input$l_cont_matr$immigrs) <- joint_params$cntr_names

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
    # filter(Country %in% joint_params$sel_eth_group) %>% 
    # select(!Country) %>%
    rename(region=Country,year=EntryYear) %>% 
    mutate(name="MigrantJ"), # region=joint_params$sel_eth_group,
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
      # filter(grepl(joint_params$sel_eth_group,region)) %>% 
      # region=joint_params$sel_eth_group
    IPS_LTIM_2000_2019 %>% rename(value=mean) %>%
      # filter(grepl(joint_params$sel_eth_group,region)) %>%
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
  filter(region %in% gsub("_","-",joint_params$cntr_names)) %>%
  mutate(source_type=gsub("MigrantJ","Migrant Journey",source_type)) %>%
ggplot(aes(x=year,y=value/1e3,color=source_type,group=name)) + # 
    facet_wrap(~region,scales="free") + geom_line() + geom_point() + 
    xlab("") + ylab("number of immigrants (1000s)") +
    labs(color="data source") +
    scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
    scale_y_continuous(limits=c(0,NA)) + # ,expand=expansion(add=c(0.3,0.3))
    theme_bw() + joint_params$standard_theme +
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

list_cntr_spec_par <- list()
load("data/contact_matr/contact_all.rdata")

# assign contact matrices
for (k_ct in names(l_data$l_cont_matr$immigrs)) {
  # in the UK
  list_cntr_spec_par[[k_ct]]$cont_matr_uk <- l_input$l_cont_matr$immigrs[[k_ct]]
  # in CoB
  # contact_all$NGA # contact_all$PAK # contact_all$IND # contact_all$BGD
  list_cntr_spec_par[[k_ct]]$cont_matr <- contact_all[[c(
    "Bangladesh"="BGD", "India"="IND", "Pakistan"="PAK", 
    "Sub_Saharan_Africa"="NGA")[[k_ct]]]]
  list_cntr_spec_par[[k_ct]]$cont_matr <- fcn_decr_resol_cont_matr(
    fcn_add_extra_cols_cont_matr(
      fcn_incr_resol_cont_matrix(list_cntr_spec_par[[k_ct]]$cont_matr,n_x=5),
      n_add=5),n_merge=2)
    rm(k_ct)
}
rm(contact_all)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# CoB population

data(popF,popM)

l_data$cob_hist_pop <- lapply(
  unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn), function(sel_eth)
  left_join(
    popF %>%
      filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
      select(!country_code) %>%
      pivot_longer(!c(name,age),names_to = "year") %>%
      group_by(name,year) %>%
      summarise(value_F=sum(value)),
    popM %>%
      filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
      select(!country_code) %>%
      pivot_longer(!c(name,age),names_to = "year") %>%
      group_by(name,year) %>%
      summarise(value_M=sum(value))) %>%
      mutate(value=value_F+value_M,year=as.numeric(year)) %>%
      complete(year = seq(min(year), max(year), by = 1)) %>%
  # Interpolate the missing values
  group_by(name) %>%
  mutate(
    value_F = approx(year, value_F, xout=year)$y,
    value_M = approx(year, value_M, xout=year)$y,
    value = approx(year, value, xout = year)$y ) %>%
  rename(country=name) %>%
  filter(country %in% ifelse(grepl("Africa",sel_eth),"Sub-Saharan Africa",sel_eth))
)
names(l_data$cob_hist_pop) <- unique(
  l_input$l_ONS_data$ons_2021_ethn_age$ethn)
rm(list=c("popF","popM"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ANNUAL BIRTH RATE
# historical birth rate

l_data$cob_birth_rate_per1e3 <- lapply(
  unique(l_input$l_ONS_data$ons_2021_ethn_age$ethn), function(sel_eth)
  read_csv(
  "data/demogr_migration_data/crude-birth-rate.csv") %>%
  # filter(grepl("India|Bangl|Pakist|Nigeria",country)) %>%
  # pivot_longer(!country) %>%
  mutate(region=ifelse(grepl("Nigeria",Entity),"Sub_Saharan_Africa",Entity)) %>%
  filter(region %in% sel_eth) %>%
  rename(year=Year,
         value=`Birth rate - Sex: all - Age: all - Variant: estimates`) ) 
  # mutate(year=as.numeric(year)))
names(l_data$cob_birth_rate_per1e3) <- unique(
  l_input$l_ONS_data$ons_2021_ethn_age$ethn)

# assign to list_cntr_spec_par
for (k_eth in names(list_cntr_spec_par)) {
  list_cntr_spec_par[[k_eth]]$ann_births_from_1950 <- with(l_data,
          (cob_birth_rate_per1e3[[k_eth]] %>% 
             filter(year %in% with(joint_params,imm_flow_sim_start_yr:sim_end_yr) ))$value*
            cob_hist_pop[[k_eth]]$value)
  rm(k_eth)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# CoB death rate

# l_cntr_spec_params$India$uk_death_expfit 
# l_cntr_spec_params$India$m_CoB_deaths_by_age # l_cntr_spec_params$India$K_death
data(popF,popM,mxF,mxM)

pp <- bind_rows(
      popF %>%
        filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
        select(!country_code) %>%
        pivot_longer(!c(name,age),names_to="year") %>%
        filter(!age %in% "100+") %>%
        rowwise() %>%
        mutate(age_lowlim=as.numeric(strsplit(age,split="-")[[1]][1])) %>%
        group_by(name,year,age) %>%
        uncount(5) %>%
        group_by(name,year,age) %>%
        mutate(value=value/5,
               age_yr=age_lowlim+row_number(),
               sex="F"),
      popM %>%
        filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
        select(!country_code) %>%
        pivot_longer(!c(name,age),names_to = "year") %>%
        filter(!age %in% "100+") %>%
        rowwise() %>%
        mutate(age_lowlim=as.numeric(strsplit(age,split="-")[[1]][1])) %>%
        group_by(name,year,age) %>%
        uncount(5) %>%
        group_by(name,year,age) %>%
        mutate(value=value/5,
               age_yr=age_lowlim+row_number(),
               sex="M")
      ) %>%
    rename(country=name) %>%
    mutate(year=as.numeric(year)) %>%
    group_by(sex,country,age_yr) %>%
    complete(year=seq(min(year),max(year),by=1)) %>%
    # Interpolate the missing values
    group_by(sex,country,age_yr) %>%
    mutate(value = approx(year, value, xout = year)$y )  

mm <- bind_rows(mxF %>%
      filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
      select(!country_code) %>%
      pivot_longer(!c(name,age),names_to = "year") %>%
      filter(!age %in% 100) %>%
      # rowwise() %>%
      # mutate(age_lowlim=as.numeric(strsplit(age,split="-")[[1]][1])) %>%
      group_by(name,year,age) %>%
      uncount(5) %>%
      mutate(age_yr=age+ifelse(age==0,1,row_number()),
             sex="F") %>%
      filter(!(age==1 & age_yr==6)) %>%
      distinct(),
    mxM %>%
      filter(grepl("India|Bangl|Pakist|Sub-Sahara",name)) %>%
      select(!country_code) %>%
      pivot_longer(!c(name,age),names_to = "year") %>%
      filter(!age %in% 100) %>%
      # rowwise() %>%
      # mutate(age_lowlim=as.numeric(strsplit(age,split="-")[[1]][1])) %>%
      group_by(name,year,age) %>%
      uncount(5) %>%
      mutate(age_yr=age+ifelse(age==0,1,row_number()),
             sex="M") %>%
      filter(!(age==1 & age_yr==6)) %>%
      distinct() 
      ) %>%
      rename(country=name) %>%
      mutate(year=as.numeric(strsplit(year,split = "-")[[1]][1])) %>%
      filter(year %in% with(joint_params,imm_flow_sim_start_yr:sim_end_yr)) %>%
      group_by(sex,country,age_yr) %>%
      complete(year=seq(min(year),max(year),by=1)) %>%
      # Interpolate the missing values
      group_by(sex,country,age_yr) %>%
      mutate(value=approx(year,value,xout=year)$y)

# dim(l_cntr_spec_params$India$m_CoB_deaths_by_age) # 71 36
for (sel_eth in names(list_cntr_spec_par)) {

list_cntr_spec_par[[sel_eth]]$m_CoB_deaths_by_age <- (left_join(
    mm %>% select(country,year,sex,age_yr,value) %>%
      rename(mort_rate=value),
    pp %>% select(country,year,sex,age_yr,value) %>%
      rename(pop_size=value) ) %>%
    mutate(country=ifelse(grepl("Saharan",country),
            grep("Sahar",names(list_cntr_spec_par),value=T),country)) %>%
  group_by(country,year,age_yr) %>%
  mutate(pop_prop=pop_size/sum(pop_size)) %>%
  summarise(mort_rate=sum(mort_rate*pop_prop),
            pop_size=sum(pop_size)) %>%
  mutate(age_yr_cat=ifelse(age_yr>joint_params$max_agelim,
                      joint_params$max_agelim,age_yr)) %>%
  group_by(country,year,age_yr_cat) %>%
  mutate(pop_prop=pop_size/sum(pop_size)) %>%
  summarise(mort_rate=sum(mort_rate*pop_prop),
            pop_size=sum(pop_size)) %>%
  mutate(age_yr_br=ceiling(age_yr_cat/joint_params$d_age)) %>%
  group_by(country,year,age_yr_br) %>%
  mutate(pop_prop=pop_size/sum(pop_size)) %>%
  summarise(mort_rate=sum(mort_rate*pop_prop)) %>%
  filter(country %in% sel_eth) %>%
  ungroup() %>%
  select(year,mort_rate,age_yr_br) %>%
  pivot_wider(values_from = mort_rate,names_from = age_yr_br) )[,-1] %>%
  as.matrix()
rm(sel_eth)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# scaling up immigration flows to account for immigr of given
# ethnicity from countries other than main country

  list_cntr_spec_par <- fcn_assign_immigr_scaling(list_cntr_spec = list_cntr_spec_par,
                            joint_pars = joint_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# population in 1950

# Map(function(x_target,x_source) {
#   x_target$new_par <- x_source 
#   x_target}, list_target,
#   lapply(names(list_target),
#     function(x) list_source %>%
#       filter(... %in% x) )
#   )

list_cntr_spec_par <- Map(function(lst, val) { 
  lst$pop_struct_CoB_sim_start <- val
  lst
  }, list_cntr_spec_par, lapply(names(list_cntr_spec_par), function(x_cntr) 
  (pp %>%
  filter(year %in% joint_params$agestr_data_start_yr) %>%
  mutate(age_yr=ifelse(age_yr>joint_params$max_agelim,
                      joint_params$max_agelim,age_yr),
        country=ifelse(grepl("Saharan",country),
            grep("Sahar",names(list_cntr_spec_par),value=T),country) ) %>%
  group_by(country,age_yr) %>%
  summarise(value=sum(value)) %>%
  mutate(age_br=ceiling(age_yr/joint_params$d_age)) %>%
  group_by(country,age_br) %>%
  summarise(value=sum(value)) %>%
    filter(country %in% x_cntr))$value*1e3 ) )

rm(mm,pp,mxF,mxM,popF,popM)


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# UK death rates by ethnic group

for (sel_eth in names(list_cntr_spec_par)) {
# l_cntr_spec_params$India$K_death  
list_cntr_spec_par[[sel_eth]]$K_death <- (fcn_load_mort_rates(
    sel_eth=sel_eth,
    start_age=joint_params$imm_flow_sim_start_yr,
    file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
    folder_path_surv_rates="data/mortality/") %>%
  group_by(age) %>%
  complete(year=seq(min(year),max(year),by=1)) %>%
      # Interpolate the missing values
  group_by(age) %>%
  mutate(rate_per_yr=approx(year,rate_per_yr,xout=year)$y,
         n=approx(year,n,xout=year)$y) %>%
  ungroup() %>%
  mutate(age=ifelse(age>89,89,age)) %>%
  group_by(age,year) %>%
  mutate(prop_pop=n/sum(n)) %>%
  summarise(rate_per_yr=sum(rate_per_yr*prop_pop)) %>%
  mutate(age_br=ceiling((age+1)/joint_params$d_age) ) %>% # (age+1)/joint_params$d_age
  group_by(year,age_br) %>%
  summarise(rate_per_yr=mean(rate_per_yr)) %>%
  pivot_wider(values_from=rate_per_yr,
              names_from=age_br))[,-1] %>% as.matrix()
  rm(sel_eth)
}

fcn_load_mort_rates(
    sel_eth="India",
    start_age=1950,
    file_path_age_sex_pyramid="data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv",
    folder_path_surv_rates="data/mortality/") %>%
ggplot(aes(x=year,y=rate_per_yr,group = age,color=age)) + 
  geom_line() + geom_point() + theme_bw()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# re-emigration rates

# Migrant Journey data
l_input$migr_journ <- lapply(names(list_cntr_spec_par), function(sel_eth)
  read_csv(
  "data/demogr_migration_data/MigrantJourney/2023_report/migrant-journey-detailed-datasets-2023.csv",
  skip=1) %>%
  filter(!is.na(Year)) %>% 
  filter(grepl("Sub-Saharan",Region) | 
           Nationality %in% c("Bangladesh","India","Pakistan","China")) %>%
  mutate(nationality=ifelse(grepl("Sub-Saharan",Region),
                  "Sub_Saharan_Africa",Nationality)) %>% 
  mutate(visa_cat_broad=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                                  grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                                  grepl("Resettle",`Initial leave type group`) ~ "Asylum",
                                  .default = `Initial leave type group`),
         year_issued=as.numeric(`Year of initial leave`),
         status_year_end=ifelse(`Immigration Status at end of year` %in% "Expired",
           "Expired","Valid visa"),
         year=Year) %>%
  group_by(year,year_issued,nationality,
          visa_cat_broad,status_year_end) %>%
  summarise(value=sum(Journeys)) %>% # mutate(yr_from_issuance=year-year_issued) %>%
  filter(grepl("Valid",status_year_end) ) %>%
  group_by(year_issued,nationality,visa_cat_broad) %>%
  mutate(value_init=value[year_issued==year],
         value_perc_init=value/value[year_issued==year] ) %>%
    filter(nationality %in% sel_eth)
)
names(l_input$migr_journ) <- names(list_cntr_spec_par)

  # asympt_val=value_perc_init[year==max(year)],
  # value_perc_scaled=(value_perc_init-asympt_val)/(1-asympt_val),
  # diff_perc_scaled=lag(value_perc_scaled,order_by = year,n=1)-value_perc_scaled

# AGE DISTRIB OF INFLOWS
l_input$immigr_agedistrib_aggr <- lapply(
  names(list_cntr_spec_par), function(sel_eth) 
  read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv") %>%
  group_by(Country,Visa,agegroup) %>%
  filter(grepl(sel_eth,Country)) %>%
  summarise(age_share=unique(age_share)) %>%
  rowwise() %>%
  mutate(age_min=as.numeric(gsub("\\+","",strsplit(agegroup,split="-")[[1]][1])),
        age_max=as.numeric(strsplit(agegroup,split="-")[[1]][2])+1,
        age_max=ifelse(is.na(age_max),joint_params$max_agelim,age_max),
        t_dur=age_max-age_min) %>%
  uncount(t_dur,.remove=FALSE) %>%
  mutate(age_share=age_share/t_dur) %>%
  group_by(agegroup,Country,Visa) %>%
  mutate(age=row_number()+age_min,
         age_br=ceiling(age/joint_params$d_age),
         Visa=gsub("Agg","",Visa)) %>%
  complete(age=seq(min(age),max(age),by=1)) %>%
  group_by(Country,Visa,age_br) %>%
  summarise(age_share=sum(age_share),
            age=mean(age))  )
names(l_input$immigr_agedistrib_aggr) <- names(list_cntr_spec_par)

# combine `l_input$immigr_agedistrib_aggr` and `l_input$l_migr`
# for age-strat inflows -> l_cntr_spec_params$India$m_inflow_total_volumes
# unique(l_input$re_emigr_coeffs$India$year_issued)

# 2004-2020 Migrant Journey
if (F) {
with(list(df_imm=l_input$migr_journ %>%
  bind_rows() %>%
  group_by(nationality,year_issued,visa_cat_broad) %>%
  summarise(value_init=unique(value_init)) %>%
  filter(year_issued<=2020) %>%
  group_by(nationality,year_issued) %>%
  mutate(prop=value_init/sum(value_init)) ),  
df_imm %>%
ggplot(aes(x=year_issued,y=prop)) + # value_init/1e3
  facet_grid(nationality~visa_cat_broad,scale="free_y") +
  geom_line() + geom_point(shape=21) +
  geom_hline(data=df_imm %>% group_by(nationality,visa_cat_broad) %>%
      summarise(value_init=sum(value_init)) %>% group_by(nationality) %>% 
      mutate(prop_vis=value_init/sum(value_init)),aes(yintercept=prop_vis),col="blue",alpha=1/2) +
  xlab("") + ylab("share of all visas") + # ylab("visas issued (thousand people)") + 
  scale_y_continuous(limits=c(0,NA)) + 
  theme_bw() + joint_params$standard_theme )
if (F) {
"output/demogr_migration_data_plots/migrant_journey/prop_visa_issued_by_type.pdf" %>% 
      ggsave(width=40,height=30,units="cm") }
}

# plot compare Migr Journ to currently used inflows (that didnt have asylum)
local({
  sel_eth="Sub_Saharan_Africa"
plot(1950:2020, rowSums(list_cntr_spec_par[[sel_eth]]$m_inflow_total_volumes),
  type="b",ylab="visas issued",ylim=c(0,1e5))
lines(2004:2020, (l_input$migr_journ[[sel_eth]] %>% 
    filter(year_issued<=2020) %>%
    group_by(year_issued,visa_cat_broad) %>% 
    summarise(value_init=unique(value_init)) %>%
    group_by(year_issued) %>%  
    summarise(value_init=sum(value_init)))$value_init,col="red" )
})

# visa type proportions
l_input$visa_type_proportions <- with(list(
  df_prop=l_input$migr_journ %>%
    bind_rows() %>%
    group_by(nationality,year_issued,visa_cat_broad) %>%
    summarise(value_init=unique(value_init)) %>%
    filter(year_issued<=2020) %>%
    group_by(nationality,year_issued) %>%
    mutate(prop=value_init/sum(value_init)),
  df_pre_MIGR_J=l_input$l_migr %>%
    mutate(region=ifelse(grepl("SUB-SAHARAN",region),
    "Sub_Saharan_Africa",region)) %>%
    filter(year %in% with(joint_params,
    imm_data_start_year:(migr_journ_start_year-1)) & 
    region %in% names(list_cntr_spec_par)) %>%
    group_by(year,region) %>%
    summarise(value_all_visas=mean(value) ) ),
  # join
  left_join(
  bind_rows(
  expand.grid( nationality = unique(df_prop$nationality),
  year_issued=joint_params$imm_data_start_year:min(l_input$migr_journ$India$year),
  visa_cat_broad = unique(df_prop$visa_cat_broad)) %>%
  left_join(df_prop %>% 
            filter(year_issued == min(l_input$migr_journ$India$year)) %>% 
            select(-c(year_issued,value_init)), 
            by = c("nationality", "visa_cat_broad")) %>%
  mutate(value_init=NA) %>%
    rename(source_yr=year_issued.y,year_issued=year_issued.x),
    df_prop) %>%
  arrange(nationality,year_issued) %>%
  rename(region=nationality,year=year_issued),
  df_pre_MIGR_J) %>%
  mutate(value_init=ifelse(is.na(value_init),value_all_visas*prop,value_init))
)

# l_input$visa_type_proportions %>% 
#   group_by(region,year) %>% 
#   summarise(value=sum(value_init,na.rm = T)) %>% 
#   ggplot(aes(x=year,y=value/1e3,color=region)) + 
#   facet_wrap(~region,scale="free_y") + 
#   geom_line() + theme_bw()

# join with age distrib
l_input$inflow_total_volumes <- lapply(names(list_cntr_spec_par), 
  function(sel_eth)
    left_join(
      l_input$visa_type_proportions %>% 
        filter(region %in% sel_eth) %>% #  & visa_cat_broad %in% sel_visa
        select(region,year,visa_cat_broad,value_init),
    l_input$immigr_agedistrib_aggr[[sel_eth]] %>% 
      rename(region=Country,visa_cat_broad=Visa) %>% 
      select(!age) %>% 
      pivot_wider(values_from=age_share,names_from=age_br), #  
      by=c("region","visa_cat_broad") ) %>%
      rename(value_tot_per_visa=value_init) %>%
      pivot_longer(!c(region,year,visa_cat_broad,value_tot_per_visa),
                names_to="age_br",values_to="age_share") %>%
      mutate(value=value_tot_per_visa*age_share,
        age_br=as.numeric(age_br))
)
names(l_input$inflow_total_volumes) <- names(list_cntr_spec_par)

# l_input$inflow_total_volumes %>% bind_rows() %>%
#   group_by(year,region) %>%
#   summarise(value=sum(value,na.rm=T)) %>%
# ggplot(aes(x=year,y=value)) + facet_wrap(~region,scale="free_y") +
#   geom_line() + theme_bw()

# load into list_cntr...
for (sel_eth in names(l_input$inflow_total_volumes)) {
list_cntr_spec_par[[sel_eth]]$m_inflow_total_volumes <- (
  l_input$inflow_total_volume[[sel_eth]] %>%
  group_by(year,age_br) %>%
  summarise(value=sum(value,na.rm=T)) %>%
  pivot_wider(names_from=age_br,values_from=value))[,-1] %>%
  as.matrix()
rm(sel_eth)
}

# for years before 1975 we have to assume as no data
# pre-1975 inflow types
# list_cntr_spec_par <- fcn_append_pre1975yrs_to_m_inflow_total_volumes(
#     cntr_spec_par = list_cntr_spec_par,
#     joint_pars = joint_params)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RE-EMIGRATION RATES

# if we approximate adaptation dynamics by:
# x(t) = x0*exp( -(alpha/beta)*(1-exp(-beta*t)) )
# then alpha/beta = -log(p_LT)
# and
# -(1/t_r)*log(1-log(0.1+0.9*p_LT)/log(p_LT))
# where t_r=#yrs when x(t) reaches x0-(x0-p_LT)*0.9

l_input$re_emigr_coeffs <- lapply(names(list_cntr_spec_par), function(sel_eth)
l_input$migr_journ %>% bind_rows() %>% 
  filter(year_issued<=2015 & grepl(sel_eth,nationality)) %>% 
  # mutate(nationality=fcn_shorten_geogr_names(nationality)) %>%
  group_by(nationality,year,year_issued) %>%
  mutate(value_sum=sum(value)) %>%
  pivot_longer(cols=c(value,value_sum),
    names_to="visa_cat",values_to="value_all") %>%
  mutate(visa_cat=ifelse(grepl("sum",visa_cat),"all",visa_cat_broad)) %>%
  select(!visa_cat_broad) %>% 
  rename(value=value_all) %>% # distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_perc_init=value/value[year==year_issued]) %>%
  distinct() %>% 
  group_by(nationality,visa_cat,year_issued) %>%
  mutate(value_init=value[year==year_issued],
        diff_val=value[year==year_issued]-value[year==max(year)],
        thresh_90=value_init-0.9*diff_val,
        thresh_95=value_init-0.95*diff_val) %>%
  group_by(nationality,visa_cat,year_issued) %>%
  summarise(value_init=unique(value_init),
            t90=min(year[value<thresh_90])-unique(year_issued),
            t95=min(year[value<thresh_95])-unique(year_issued),
            p_LT=value_perc_init[year==max(year)]) %>%
  mutate(beta=(-(1/t90)*log(1-log(0.1+0.9*p_LT)/log(p_LT))),
        alpha=-log(p_LT)*beta)
)
names(l_input$re_emigr_coeffs) <- names(list_cntr_spec_par)

# %>% write_csv(file="output/demogr_migration_data_plots/migrant_journey/re_emigr_coeffs.csv")
# unique(l_input$immigr_agedistrib_aggr$India$Visa)
# names(list_cntr_spec_par)

list_cntr_spec_par <- fcn_create_emigr_matrs(
                       list_cntr_spec_par = list_cntr_spec_par,
                       list_data = l_input,
                        joint_params = joint_params)


if (F) {
# calculate modelled values
left_join(
  l_input$migr_journ %>% bind_rows() %>% 
    filter(year_issued<=2015 & !grepl("Chin",nationality)) %>% 
    group_by(nationality,year,year_issued) %>%
    mutate(value_sum=sum(value)) %>%
    pivot_longer(cols=c(value,value_sum),
                names_to="visa_cat",
                values_to="value_all") %>%
    mutate(visa_cat=ifelse(grepl("sum",visa_cat),
              "all",visa_cat_broad)) %>%
    select(!visa_cat_broad) %>% 
    rename(value=value_all) %>% # distinct() %>% 
    group_by(nationality,visa_cat,year_issued) %>%
    mutate(value_perc_init=value/value[year==year_issued]) %>%
    distinct(), 
  # join with
  l_input$re_emigr_coeffs %>% bind_rows()   ) %>%
    mutate(x_t=exp(-(alpha/beta)*(1-exp(-beta*(year-year_issued))))) %>%
  # pivot_longer(c(value_perc_init,x_t),values_to = "y_val") %>%
    filter(!grepl("all|Asyl",visa_cat)) %>%
ggplot(aes(x=year,group=year_issued)) + # ,y=y_val,color=name
  facet_grid(visa_cat~nationality,scale="free_y") +
  geom_line(aes(y=x_t)) + 
  geom_point(aes(y=value_perc_init),color="red",shape=21,alpha=1/3) +
  geom_line(aes(y=value_perc_init),color="red",alpha=1/3) +
  theme_bw() + joint_CoB_UK_params$standard_theme
}

# joint_params$backgr_emig$truthval <- T
# if (joint_params$backgr_emig$truthval) {
#   joint_params$backgr_emig$year <- 2000:2010
#   list_cntr_spec_par <- fcn_assign_backgr_em_rates(
#               list_cntr_spec=list_cntr_spec_par,
#               em_rate_vals=c("India"=1e-3, "Pakistan"=1e-3,
#                             "Bangladesh"=1e-3,"Sub_Saharan_Africa"=1e-3))
# }

# order cntr spec list elements by type and alphabet.ly
list_cntr_spec_par <- lapply(list_cntr_spec_par, 
  function(sublist) {
      sublist[order(vapply(sublist, 
                       function(x) if (is.list(x)) "list" else class(x)[1], 
                       character(1)), names(sublist))] })

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# data on rollout of pre-entry screening



l_input$pre_entry_screening_rollout <- left_join(
  # screening data
  read_csv("data/E_DETECT_TB/E_DETECT_TB_joined_update_6oct.csv") %>%
    filter(country %in% unname(joint_params$cntr_names) & 
             !(year %in% "missing") ) %>%
    group_by(country,year) %>%
    summarise(n_screened=sum(n_screened,na.rm=T)) %>%
    mutate(year=as.numeric(year)), 
  # imm data
  lapply(names(l_input$inflow_total_volumes), 
         \(x) l_input$inflow_total_volumes[[x]] %>%
           group_by(year) %>% summarise(tot_imm=sum(value,na.rm=T) ) %>%
           mutate(country=x) ) %>%
    bind_rows()
  ) %>%
  group_by(country) %>%
  mutate(r_screen_to_imm_final=n_screened[year==2018]/tot_imm[year==2018],
         r_screen_imm=n_screened/tot_imm,
         r_screen_imm_norm=(n_screened/tot_imm)/max(r_screen_imm)) 


for (k_cntr in unname(joint_params$cntr_names)) {
  list_cntr_spec_par[[k_cntr]]$pre_entry_scr_ind <- setNames(
    object = lapply( unname(joint_params$cntr_names), \(x) 
                     c(l_input$pre_entry_screening_rollout %>%
                         filter(country %in% x & r_screen_imm_norm>0) %>% 
                         ungroup() %>%
                         select(year,r_screen_imm_norm))  ), 
    nm=unname(joint_params$cntr_names))[[k_cntr]]
}

# plot
if (F) {
  l_params$data$pre_entry_screening_rollout %>% 
  group_by(country) %>%           # group by country
  mutate(prop_red=1-ifelse(cummax(r_screen_imm_norm)>=1,1,r_screen_imm_norm) ) %>%
  select(year,country,r_screen_imm_norm,prop_red) %>%
  pivot_longer(!c(country,year)) %>%
ggplot(aes(x=year,y=value,group=name,color=name)) + 
  facet_wrap(~country,scale="free_y") + 
  geom_line() + geom_point(size=3,alpha=1/2) + # 
  xlab("") + ylab("ratio of pre-entry tests to immigrants") + labs(color="r") +
  scale_x_continuous(breaks=seq.default(2004,2018,2)) +
  theme_bw() + l_params$joint$standard_theme

ggsave(paste0("data/E_DETECT_TB/pre_entry_scr_rollout.pdf"),
          width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# put everything into single list

l_params <- list("data"=l_input,
                 "joint"=joint_params,
                 "cntr_spec"=list_cntr_spec_par)

# adding backgr emigration rates
l_params$cntr_spec <- fcn_assign_backgr_em_rates(
              list_pars = l_params,
              start_yr=list("India"=2000,
                            "Pakistan"=2000,
                            "Bangladesh"=2000,
                            "Sub_Saharan_Africa"=2000),
              em_rate_vals=c("India"=5e-2,
                            "Pakistan"=1e-2,
                "Bangladesh"=5e-2,
                "Sub_Saharan_Africa"=1e-2))

rm(joint_params,list_cntr_spec_par,l_input)

# shld infections be nonlin generated in the UK
joint_params$nonlin_flag <- list(CoB=T,UK=T)

# census years 
joint_params$census_years <- c(2011,2021)
joint_params$LLH_age_struct <- list(calc=T,LLH=T)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# aggregate
# l_input$l_ONS_data = list()
# l_input$l_ONS_data$ons_2021_ethn_age <- fcn_ons_census_agegr_ethn(ons_custom_data=read_csv(
#   "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-15T22 02 47Z.csv"),
#   sel_ethn_grps_ins_code = c("African: African","Bangladeshi",
#                              "Chinese","Indian","Pakistani","White"),
#   extra_cols="") %>%
#   group_by(Ethnicity,ROB,agegroup) %>%
#   summarise(value=sum(Observation))
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ons data age structure
# if (F) {
# l_input$l_ONS_data$ons_ethn_age_res <- with(l_input$l_ONS_data,
#       bind_rows(ons_2011_ethn_age_ROB %>% mutate(year=2011),
#                 ons_2021_ethn_age %>% mutate(year=2021))) %>%
#   filter(grepl("Ban|India|Pakis|Africa",Ethnicity) &
#            grepl("foreign",ROB)) %>%
#   uncount(2) %>%  # Duplicate each row, creating two rows for each agegroup
#   group_by(Ethnicity,year,agegroup) %>%
#   mutate(value=value/2,  # Split the value column in half
#          agegroup_plus=paste0(agegroup, "_",row_number())) %>%
#   group_by(Ethnicity,year) %>%
#   mutate(age_num=row_number(),
#          prop_pop=value/sum(value))
# }
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ons 2011 data (old, this is from simulation)
  # left_join(
  # fcn_readin_or_downloadgithub(url_path = url_list[1],
  #                              folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  #                              filename="starting_pop_2011_L_6c.csv"),
  # joint_params$data_col_dict %>% 
  #   filter(name %in% "ROB") %>% 
  #   select(num_value,meaning) %>% 
  #   rename(ROB=num_value)) %>% 
  # select(!ROB) %>% 
  # rename(ROB=meaning,ethn=Ethnicity,age=Age,value=Value) %>%
  # filter(grepl("foreign",ROB) & ethn %in% joint_params$cntr_names) %>%
  # group_by(ethn,age) %>%
  # summarise(value=sum(value)) %>%
  # mutate(age=ifelse(age>joint_params$max_agelim,joint_params$max_agelim,age) ) %>%
  # group_by(ethn,age) %>%
  # summarise(value=sum(value)) %>%
  # mutate(age_br=ceiling((age+1)/joint_params$d_age)) %>%
  # group_by(ethn,age_br) %>% # ,ROB
  # summarise(value=sum(value)) %>%
  # mutate(age=age_br*joint_params$d_age,year=2011)
