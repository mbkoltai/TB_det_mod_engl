### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# compare to ETS data

# all cases
joint_CoB_UK_params$ETS_total_TB_cases_aggr <- read_csv("data/ETS files/ETS_total_TB_cases.csv") %>%
  filter( grepl("born",ukborn) & 
          grepl("Indian|Bangl|Black_Afr|Pakist|White|Chin",ethgrp) & 
          !is.na(age_grp5)) %>%
  mutate(age_grp5_num=as.numeric(gsub("\\D*(\\d+).*", "\\1", age_grp5))/5,
         age_grp5_num=ifelse(age_grp5_num>17,17,age_grp5_num),
         age_grp5=ifelse(age_grp5_num>=17,"85+",age_grp5),
         age_grp5=reorder(age_grp5,age_grp5_num)) %>%
  group_by(year,ethgrp,ukborn,age_grp5,age_grp5_num) %>%
  summarise(n=sum(n)) %>% 
  group_by(year,ukborn,ethgrp) %>%
  mutate(prop_per_yr=n/sum(n),year_tot=sum(n))

# per capita rates by connecting w/ ONS census 2011-2001
# ONS 2021 census: 6 ethnicity of interest, foreign-born/UK-born
#  (White, Indian, Bangl, Pakistani, Black-Afr, Chinese)
# sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani","White")
# "White: Other White","White: English"

# aggregate
l_ONS_data = list()
l_ONS_data$ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(ons_custom_data=read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-15T22 02 47Z.csv"),
  sel_ethn_grps_ins_code = c("African: African","Bangladeshi",
                             "Chinese","Indian","Pakistani","White"),
  extra_cols="") %>%
  group_by(Ethnicity,ROB,agegroup) %>%
  summarise(value=sum(Observation))

# mapping for IBM input files
data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv",
                          show_col_types=F)
# age_cutpoints <- as.numeric(gsub(".*?([0-9]+).*", "\\1",
#                       unique(l_ONS_data$ons_2021_ethn_age_ROB$agegroup))[-1])
# read in 2011 ONS data
l_ONS_data$ons_2011_ethn_age_ROB <- left_join(
  fcn_readin_or_downloadgithub(url_path = url_list[1],
                               folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
                               filename="starting_pop_2011_L_6c.csv"),
  data_col_dict %>% filter(name %in% "ROB") %>% 
    select(num_value,meaning) %>% rename(ROB=num_value)) %>% 
  select(!ROB) %>% rename(ROB=meaning) %>%
  mutate(age_grp=cut(Age,breaks=c(0,as.numeric(gsub(".*?([0-9]+).*", "\\1",
                  unique(l_ONS_data$ons_2021_ethn_age_ROB$agegroup))[-1]),121),right=F),
         agegroup=unique(l_ONS_data$ons_2021_ethn_age_ROB$agegroup)[as.numeric(age_grp)]) %>%
  group_by(Ethnicity,ROB,agegroup) %>% summarise(value=sum(Value)) %>%
  mutate(Ethnicity=gsub("_","-",Ethnicity))
# ROB=paste0(ifelse(grepl("Non",ROB),"foreign",ROB),"-born"),

# join ONS and ETS data
if (F) {
ETS_rates_per_pop <- left_join(
  joint_CoB_UK_params$ETS_total_TB_cases_aggr,
  bind_rows(
    l_ONS_data$ons_2011_ethn_age_ROB %>% mutate(year=2011), # filter(grepl("foreign",ROB)) %>%
    l_ONS_data$ons_2021_ethn_age_ROB %>% mutate(year=2021) ) %>% # filter(grepl("foreign",ROB)) %>%
    arrange(Ethnicity,agegroup,year) %>% # select(!ROB) %>%
    pivot_wider(names_from=year,names_prefix="pop_") %>% 
    mutate(age_grp5_num=as.numeric(agegroup)-1,
           Ethnicity=case_when(grepl("Bangl",Ethnicity) ~ "Bangladeshi",
                               grepl("Pakis",Ethnicity) ~ "Pakistani",
                               grepl("Chin",Ethnicity) ~ "Chinese",
                               grepl("Afric",Ethnicity) ~ "Black_African",
                               grepl("India",Ethnicity) ~ "Indian",
                               .default = Ethnicity),
           ROB=ifelse(grepl("foreign",ROB),"non_uk_born","uk-born")) %>% 
    rename(ethgrp=Ethnicity,ukborn=ROB) %>% select(!agegroup) ) %>% 
  filter(year %in% c(2010:2012,2017:2018)) %>%
  mutate(rate_per_pop=1e5*n/ifelse(year<=2013,pop_2011,pop_2021),
         year_groups=ifelse(year<=2013,"2010-12 (ONS2011)","2017-18 (ONS2021)")) 
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS 2021 data by year of arrival

customfiltered20240117_T15_55_27Z <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2024-01-17T15 55 27Z.csv")

l_ONS_data$ons_2021_ethn_age_ROB_yrarriv <- fcn_ons_census_agegr_ethn(
  ons_custom_data=customfiltered20240117_T15_55_27Z,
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

# sort(as.numeric(unlist( 
#   strsplit(x=unique(l_ONS_data$ons_2021_ethn_age_ROB_yrarriv$yrs_since_arr_bracket),"-"))))
ons_imm_cutpoints <- unique(sort(as.numeric(unlist(strsplit(
  x=as.character(unique(l_ONS_data$ons_2021_ethn_age_ROB_yrarriv$yrs_since_arr_bracket)),"-")))) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ETS data by time since entry

# aggregate (cumulative numbers 2006-2018)
joint_CoB_UK_params$ETS_time_since_entry_aggr <-  with(joint_CoB_UK_params,
  read_csv("data/ETS files/ETS_time_since_entry.csv") %>% 
  filter(!is.na(timesinceent) & !is.na(age) & 
           grepl("Indian|Bangl|Black_Afr|Pakist",ethgrp) & 
      timesinceent <= max_t_fromimmigr ) %>% # 
  mutate(age_grp5_num=floor(age/fitting_age_res),
         age_grp5=paste0("[",age_grp5_num*fitting_age_res,"-",
                  (age_grp5_num+1)*fitting_age_res,")"),
         age_grp5=ifelse(age_grp5_num>16,"85+",age_grp5),
         age_grp5=reorder(age_grp5,age_grp5_num),
         yr_since_imm=(floor(timesinceent/fitting_age_res)+1)*fitting_age_res,
         # yr_since_imm=ifelse(yr_since_imm>60,60,yr_since_imm),
         age_at_immigr=(floor(age/fitting_age_res)-floor(timesinceent/fitting_age_res))*fitting_age_res,
         age_at_immigr=ifelse(age_at_immigr>85,85,age_at_immigr))
      )

# join with time-since-entry brackets of ONS data
joint_CoB_UK_params$ETS_time_since_entry_aggr$yrs_since_arr_bracket <- factor(
  levels(l_ONS_data$ons_2021_ethn_age_ROB_yrarriv$yrs_since_arr_bracket)[
    unlist(lapply(
      joint_CoB_UK_params$ETS_time_since_entry_aggr$timesinceent, 
      function(x_ets) which( unlist( lapply(lapply(1:(length(ons_imm_cutpoints)/2), 
        function(n_ind) (n_ind-1)*2+1:2),
          function(x) findInterval(x_ets,
                      ons_imm_cutpoints[x],rightmost.closed=T)==1 ) )) ))],
  levels=levels(l_ONS_data$ons_2021_ethn_age_ROB_yrarriv$yrs_since_arr_bracket) )

# long-term emigration rates
joint_CoB_UK_params$baseline_emigr_aggr <- ( read_csv(
  "output/demogr_migration_data_plots/IBM/baseline_emigr_aggr.csv") %>% 
    filter(grepl(joint_CoB_UK_params$sel_eth_group,Ethnicity) & grepl("Non",ROB) & Year<2020) %>%
    group_by(age_grp) %>% summarise(value=mean(value_trunc)))$value

rm(ons_imm_cutpoints) 
rm(customfiltered20240117_T15_55_27Z)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# death rates (by age groups)
# uk_death_rate_byage <- read_csv("data/demogr_migration_data/uk_death_rate_byage.csv")
# unlist(lapply(
#   c(sum(uk_death_rate_byage$deaths_per_person[1:2]*c(1/5,4/5)),
#     uk_death_rate_byage$deaths_per_person[3:(nrow(uk_death_rate_byage)-1)],
#     0.06, 0.15),rep, 5/age_resol))
#

# aggregate ETS into these yrs-since-immigr brackets
# unlist(lapply(joint_CoB_UK_params$ETS_time_since_entry_aggr$timesinceent, function(x_ets) which(
#   unlist( lapply(lapply(1:(length(ons_imm_cutpoints)/2), function(n_ind) (n_ind-1)*2+1:2), 
#       function(x)  (findInterval(x_ets,
#           ons_imm_cutpoints[x],rightmost.closed=T)==1) ) )) ))

# joint_CoB_UK_params$ETS_time_since_entry_aggr %>% rowwise() %>%
#   mutate( ons_yrs_since_entr=which(
#     unlist( lapply(lapply(1:(length(ons_imm_cutpoints)/2), function(n_ind) (n_ind-1)*2+1:2), 
#   function(x) 
#       (findInterval(timesinceent,ons_imm_cutpoints[x],rightmost.closed=T)==1) ) )) )


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### OFF


# join ETS with popul estimates to calc rates
if (F) {
  ets_input <- bind_rows(
    ETS_rates_per_pop %>%
      filter(  year %in% c(2010:2012,2017:2018) & 
                 grepl(ifelse(grepl("Afric",joint_CoB_UK_params$sel_eth_group),
                              unique(ETS_rates_per_pop$ethgrp)[grepl("Afric",unique(ETS_rates_per_pop$ethgrp))],
                              joint_CoB_UK_params$sel_eth_group),ethgrp) & 
                 grepl("non",ukborn)) %>%
      mutate(source="ETS",pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>% 
      rename(age=age_grp5,`number of cases`=n,`rate/100k`=rate_per_pop) %>% 
      # filter(age_grp5_num>=2) %>% 
      select(!c(ukborn,age_grp5_num,prop_per_yr,year_tot,
                pop_2011,pop_2021,year_groups)) %>% 
      pivot_longer(c(`rate/100k`,`number of cases`),names_to="vartype"),
    ETS_rates_per_pop %>%
      filter(year %in% c(2010:2012,2017:2018) & 
               grepl(ifelse(grepl("Afric",joint_CoB_UK_params$sel_eth_group),
                            unique(ETS_rates_per_pop$ethgrp)[grepl("Afric",unique(ETS_rates_per_pop$ethgrp))],
                            joint_CoB_UK_params$sel_eth_group),ethgrp) & grepl("non",ukborn)) %>%
      mutate(source="ETS",pop_data=ifelse(year<=2012,"ONS2011","ONS2021")) %>% 
      rename(age=age_grp5,`number of cases`=n,`rate/100k`=rate_per_pop) %>% 
      filter(year %in% c(2011,2018)) %>% # age_grp5_num>=2 & 
      select(year,age,pop_2011,pop_2021) %>% 
      pivot_longer(c(pop_2011,pop_2021)) %>% 
      mutate(vartype="population",yearname=as.numeric(gsub("pop_","",name)),
             yearname=ifelse(yearname>2011,2018,yearname)) %>%
      filter(yearname==year) %>% select(!c(yearname)) %>%
      mutate(pop_data=gsub("pop_","ONS",name),source="ETS") %>% select(!name)
  ) %>% 
    mutate(plot_name=paste0(vartype," (",pop_data,")"))
}

# plot
if (F) {
  
  summ_stats <- left_join(
    joint_CoB_UK_params$ETS_total_TB_cases_aggr %>% 
      filter(n>=5 & !grepl("Chin",ethgrp)) %>% group_by(ethgrp,ukborn) %>% 
      summarise(tot=sum(n)) %>% 
      mutate(ethgrp_rob=paste0(ethgrp," (",ifelse(grepl("non",ukborn),"nonUKb","UKb"),")")), 
    ETS_rates_per_pop %>%
      mutate(ethgrp_rob=paste0(ethgrp," (",ifelse(grepl("non",ukborn),"nonUKb","UKb"),")")) %>%
      filter(n>=5 & !grepl("Chin",ethgrp)) %>%
      group_by(ethgrp_rob) %>% summarise(ethgrp=unique(ethgrp),max_val=max(rate_per_pop)) %>%
      group_by(ethgrp) %>% mutate(max_val=max(max_val)) ) %>%
    mutate(age_grp5="[0-5)")
  
  ETS_rates_per_pop %>%
    mutate(ethgrp_rob=paste0(ethgrp," (",ifelse(grepl("non",ukborn),"nonUKb","UKb"),")"),
           rate_per_pop=ifelse(n>=3,rate_per_pop,NA)) %>%
    filter(!grepl("Chin",ethgrp)) %>%
    group_by(ethgrp) %>%
    mutate(max_val=max(rate_per_pop,na.rm = T),min_val=min(rate_per_pop,na.rm=T) ) %>%
    filter(grepl("India|Bangl|Black|Pakis",ethgrp) & grepl("non",ukborn) ) %>%
    ggplot(aes(x=age_grp5,y=rate_per_pop,color=factor(year_groups),group=year)) + 
    geom_line() + geom_point() +
    # geom_point(aes(y=max_val,group=1),color=NA) + 
    # geom_point(aes(y=min_val),color=NA) + 
    facet_wrap(~ethgrp,scales="free_y") + labs(color="") + # ukborn~ethgrp ,ncol=4
    geom_text(data=summ_stats %>% 
                filter(grepl("India|Bangl|Black|Pakis",ethgrp) & grepl("non",ukborn)), 
              aes(x="[5,10)",y=max_val*0.75,label=paste0("Σ: ",tot),group=1), # 2006-18
              color="black",show.legend=F,size=6) +
    xlab("") + ylab("rate per 100k pop") + # scale_y_log10() + 
    theme_bw() + standard_theme + theme(legend.position="top",legend.text=element_text(size=18),
                                        axis.text.x=element_text(size=15),axis.text.y=element_text(size=15),
                                        axis.title.y=element_text(size=17))
  # save
  if (F) {
    # ggsave(paste0("output/ODEs/time_since_immigr/ETS_rates_per_age_group_sep_years.png"),
    #        width=44,height=22,units="cm")
    ggsave(paste0("output/ODEs/time_since_immigr/data/",
             "ETS_rates_per_age_group_sep_years_atleast5cases_sameaxes.png"),
      width=44,height=22,units="cm")
  }
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### OFF
# plot by yrs since immigr on x axis, absolute numbers
if (F) {
  sel_var <- c("n","n_norm")[1]
  joint_CoB_UK_params$ETS_time_since_entry_aggr %>%
    group_by(age_grp5,yr_since_imm,ethgrp) %>%
    summarise(n=sum(n)) %>%
    group_by(age_grp5,ethgrp) %>%
    mutate(n_norm=n/sum(n),
           n_sum=ifelse(yr_since_imm==max(yr_since_imm),sum(n),NA)) %>%
    group_by(age_grp5) %>% mutate(n_max=max(n_norm)) %>%
    # filter(!"[0-5)" %in% age_grp5) %>%
    ggplot(aes(x=yr_since_imm,y=get(sel_var),color=ethgrp,group=ethgrp)) + 
    geom_line() + geom_point() +
    geom_point(data=joint_CoB_UK_params$ETS_time_since_entry_aggr %>% 
                 filter(yr_since_imm==max(yr_since_imm)) %>%
                 mutate(n_norm=0.3,n=100),color=NA,show.legend = F) +
    facet_wrap(~age_grp5,scales="free_y") + labs(color="") + 
    
    scale_y_continuous(limits=c(0,NA)) + xlab("years since entry") + ylab(sel_var) +
    ggtitle("panels: age at diagnosis") + 
    theme_bw() + standard_theme + theme(legend.position="top")
  # ETS time since entry
  if (F) {
    ggsave(paste0("output/ODEs/time_since_immigr/ETS_cumul_cases_yr_since_imm_allethn_",
                  sel_var,".png"),width=44,height=22,units="cm")
  }
}

# plot by age AT immigr on x axis
if (F) {
  age_resol <- 5 # max_agelim <- 90
  sel_var <- c("n","n_norm")[1]
  joint_CoB_UK_params$ETS_time_since_entry_aggr %>%
    filter(age_grp5_num>0) %>%
    mutate(age_grp5_num=ifelse(age_grp5_num>16,16,age_grp5_num)) %>%
    group_by(age_grp5,age_grp5_num,age_at_immigr,ethgrp) %>% # ,
    summarise(n=sum(n)) %>% 
    group_by(age_grp5,ethgrp) %>%
    mutate(n_norm=n/sum(n),n_sum=ifelse(age_at_immigr==max(age_at_immigr),sum(n),NA)) %>%
    group_by(age_grp5) %>% mutate(n_max=max(n_norm)) %>%
    ggplot(aes(x=age_at_immigr,y=get(sel_var),color=ethgrp,group=ethgrp)) + 
    geom_line() + geom_point() +
    geom_point(data=joint_CoB_UK_params$ETS_time_since_entry_aggr %>% 
                 filter(yr_since_imm==max(yr_since_imm)) %>%
                 mutate(n_norm=0.3,n=100),color=NA,show.legend=F) +
    geom_vline(aes(xintercept=age_grp5_num*age_resol)) +
    facet_wrap(~age_grp5,scales="free_y") + labs(color="") + 
    scale_y_continuous(limits=c(0,NA)) + xlab("age at immigr") + ylab(sel_var) +
    ggtitle("panels: age at diagnosis") +
    theme_bw() + standard_theme + theme(legend.position="top")
  # ETS time since entry
  if (F) {
    ggsave(paste0("output/ODEs/time_since_immigr/ETS_cumul_cases_age_at_imm_allethn_",
                  sel_var,".png"),width=44,height=22,units="cm")
  }
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### OFF
if (F) {
  # calculate rates
  ETS_timesinceentr_popnorm <- left_join(
    joint_CoB_UK_params$ETS_time_since_entry_aggr %>%
      group_by(age_grp5,yrs_since_arr_bracket,ethgrp,year) %>%
      mutate(prop_n=n/sum(n)) %>%
      summarise(n=sum(n),w_mean_tsinceent=sum(timesinceent*prop_n)) %>%
      mutate(n_age_grp5=as.numeric(age_grp5)),
    l_ONS_data$ons_2021_ethn_age_ROB_yrarriv %>%
      mutate(ethgrp=case_when(grepl("Bangl",Ethnicity) ~ "Bangladeshi",
                              grepl("Pakis",Ethnicity) ~ "Pakistani",
                              grepl("Chin",Ethnicity) ~ "Chinese",
                              grepl("Afric",Ethnicity) ~ "Black_African",
                              grepl("India",Ethnicity) ~ "Indian",
                              .default = Ethnicity),
             n_age_grp5=as.numeric(agegroup)) %>% ungroup() %>%
      rename(pop_size=value) %>% # filter(!grepl("Chin",ethgrp)) %>%
      select(ethgrp,yrs_since_arr_bracket,n_age_grp5,pop_size),
    by=c("ethgrp","n_age_grp5","yrs_since_arr_bracket")
  )
  
  # broader age groups
  # plot
  
  ETS_timesinceentr_popnorm %>%
    filter(year>=2017) %>%
    mutate(rate=1e5*n/pop_size,
           broad_age=c("[0-15)",paste0("[",5+(1:6)*10,"-",5+(2:7)*10,")"),"75+")[
             findInterval(n_age_grp5,c(0,4,6,8,10,12,14,16))]) %>%
    group_by(year,broad_age,yrs_since_arr_bracket,ethgrp) %>%
    summarise(n=sum(n),pop_size=sum(pop_size),
              w_mean_tsinceent=mean(unique(w_mean_tsinceent))) %>%
    mutate(rate=1e5*n/pop_size) %>%
    group_by(broad_age,ethgrp) %>%
    mutate(mean_rate_age=sum(rate*n/sum(n))) %>%
    ggplot(aes(x=w_mean_tsinceent,y=rate,color=factor(year),group=year)) + 
    geom_line() + 
    geom_point(aes(size=log10(n)),shape=21) + scale_size_continuous(range=c(1/2,3)) +
    facet_grid(ethgrp~broad_age,scales="free_x") + # 
    geom_hline(aes(yintercept=mean_rate_age),color="black",linewidth=1/3) +
    xlab("years since entry") + ylab("cases per 100k pop") + labs(color="") + 
    scale_y_log10() + 
    # scale_y_continuous(limits=c(0,NA)) + # ggtitle("panels: age at diagnosis") +
    theme_bw() + standard_theme + theme(legend.position="top")
  # ETS time since entry
  if (F) {
    ggsave("output/ODEs/time_since_immigr/ETS_age_yrsincearr_rate_per_pop_from2016.png",
           width=44,height=22,units="cm")
  } 
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### OFF
# plot shares
if (F) {
  joint_CoB_UK_params$ETS_total_TB_cases_aggr %>%
    filter(!grepl("Chin",ethgrp)) %>% # grepl("non",ukborn)
    ggplot(aes(x=age_grp5,y=prop_per_yr,color=year,group=year)) + 
    geom_line(alpha=1/2,linewidth=2/3) + facet_grid(ukborn~ethgrp) +
    geom_point(data=age_distr_over_yrs %>% filter(!grepl("Chin",ethgrp)), 
               aes(y=prop_all),color="black",size=2,shape=21) +
    geom_line(data=age_distr_over_yrs %>% filter(!grepl("Chin",ethgrp)), 
              aes(y=prop_all),color="black",linewidth=1) +
    geom_text(data=joint_CoB_UK_params$ETS_total_TB_cases_aggr %>% filter(!grepl("Chin",ethgrp)) %>% 
                group_by(ethgrp,ukborn) %>% summarise(tot=sum(n)),
              aes(x="[60,65)",y=0.22,label=paste0("Σ2006-18: ",tot),group=1),color="black") +
    xlab("") + ylab("proportion of all TB cases") + labs(color="") +
    theme_bw() + standard_theme # + theme(legend.position="top")
  # save
  if (F) {
    ggsave(paste0("output/ODEs/time_since_immigr/ETS_age_distrib_by_year",".png"),
           width=44,height=22,units="cm") }
}

# ETS data for 4 main foreign-born groups
if (F) {
  # PLOT
  joint_CoB_UK_params$ETS_total_TB_cases_aggr %>% 
    mutate(ethgrp=factor(ethgrp,levels=rev(c("Bangladeshi",
          "Indian","Pakistani","Black_African","Chinese","White")))) %>%
    group_by(ethgrp,ukborn,year) %>% summarise(n=sum(n)) %>%
    group_by(year) %>% mutate(`share of annual total`=100*n/sum(n)) %>%
    # filter(grepl("India|Bangl|Pakis|Afr",ethgrp)) %>%
    rename(`case numbers`=n) %>%
    pivot_longer(!c(ethgrp,ukborn,year)) %>%
    ggplot(aes(x=year,y=value,fill=ethgrp)) + 
    facet_grid(name~ukborn,scales = "free_y") +
    geom_area(position="stack",color="black",linewidth=1/5,alpha=2/3) + 
    # geom_line(data = all_others,aes(x=year,y=value),color="black",linewidth=1) +
    xlab("") + ylab("") +
    scale_x_continuous(expand=expansion(1/3e2,1/3e2),breaks=2006:2021) +
    scale_y_continuous(expand=expansion(mult=c(1/1e3,1/20))) +
    scale_fill_manual(values=c("grey","red",
                               unlist(array(unique(ggplot_build(p)$data[[1]]["fill"])))[1:4]) ) +
    labs(fill="") + theme_bw() + standard_theme + 
    theme(legend.position="top",legend.text=element_text(size=20))
  # save
  ggsave("output/ODEs/time_since_immigr/data/ETS_allethn_totals_shares_area.png",
         width=33,height=22,units="cm")
}

# averages only
if (F) {
  age_distr_over_yrs <- joint_CoB_UK_params$ETS_total_TB_cases_aggr %>% 
    group_by(age_grp5,ethgrp,ukborn) %>% # filter(!grepl("Chin",ethgrp)) %>% 
    summarise(n=sum(n)) %>% 
    group_by(ethgrp,ukborn) %>% # filter(grepl("non",ukborn)) %>%
    mutate(prop_all=n/sum(n),year=2010)
  
  age_distr_over_yrs %>%
    ggplot(aes(x=age_grp5,y=prop_all,color=ukborn,group=ukborn)) + 
    geom_line() + geom_point() + facet_wrap(~ethgrp,nrow=2) +
    geom_text(data=joint_CoB_UK_params$ETS_total_TB_cases_aggr %>%
                group_by(ethgrp,ukborn) %>% summarise(tot=sum(n)),
              aes(x="[60,65)",y=0.22+(as.numeric(factor(ukborn))-1)/40,
                  label=paste0("Σ2006-18: ",tot),group=1),show.legend=F) + # 
    xlab("") + ylab("proportion of cases") + labs(color="") +
    theme_bw() + standard_theme + theme(legend.position="top")
  if (F) {
    ggsave(paste0("output/ODEs/time_since_immigr/ETS_age_distrib_all_years",".png"),
           width=44,height=22,units="cm") }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# British colonies in Sub-Sah Africa
if (F) {
  library(wpp2019); data(pop)
  pop %>% select(name,`2020`) %>% 
    filter(grepl("Sierra|Ghana|Nigeria|Cameroon|Gambia|Sudan|Somalia|
               Uganda|Kenya|Tanzania|Zambia|Zimbabwe|Botswana|Eswatini|
               Lesotho|Mauritius|Seychelles",name)) %>% 
    mutate(value_million=round(`2020`/1e3,2)) %>% select(!`2020`)
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### OFF
# plot

if (F) {
  
  read_csv("data/ETS files/ETS_total_TB_cases.csv") %>%
    filter(joint_CoB_UK_params$sel_eth_group & ukborn %in% "non_uk_born") %>%
    group_by(age_grp5) %>%
    summarise(value=sum(n)) %>%
    mutate(age_max=as.numeric(gsub(".*,","",gsub(")","",age_grp5))),
           age_max=ifelse(age_max>80,80,age_max),
           age_grp5=ifelse(age_max>=80,"80+",age_grp5)) %>%
    group_by(age_max,age_grp5) %>%
    summarise(value=sum(value)) %>%
    mutate(age_grp5=reorder(age_grp5,age_max),
           age=factor(gsub(",","-",age_grp5))) %>%
    ggplot(aes(x=age_grp5,y=value,group=1)) + 
    geom_point() + geom_line() + theme_bw() + standard_theme + 
    ggtitle("ETS cases 2006-2020: foreign-born Indians")
  # save
  ggsave("output/ODEs/time_since_immigr/ETS_cumul_cases_age.png",
         width=44,height=22,units="cm")
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###


#### older censuses ------------------------------------------
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### OFF
if (F) {

eth_1981census <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1981census/2061701259218807.csv",
    skip=6) %>% rename(categ=Cell,value=England)
# ethn_1981_tot <- eth_1981census %>% 
#     filter(grepl("New Comm",categ) & grepl("Aged|Pensionable",categ)) %>%
#   separate_wider_delim(cols=categ,delim = ": ",names = c("age","CoB","eth")) %>%
#   mutate(age=factor(age,levels=unique(age))) %>% 
#   group_by(CoB) %>% summarise(value=sum(value))
#
# plot ethnicities
eth_1981census %>%
  filter(grepl("New Comm",categ) & grepl("Aged|Pensionable",categ)) %>%
  separate_wider_delim(cols=categ,delim = ": ",names=c("age","CoB","eth")) %>%
  mutate(age=gsub(" - ","-",age),age=factor(age,levels=unique(age))) %>%
  group_by(CoB) %>% mutate(prop=value/sum(value)) %>%
ggplot(aes(x=age,y=value/1e3,fill=CoB)) + 
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(y=10+value/1e3,label=paste0(round(value/1e3)," (",round(prop*100),"%)")),
            position=position_dodge(width=1)) +
  xlab("") + ylab("(thousands)") + scale_y_continuous(expand=expansion(add=c(3,10))) +
  ggtitle("1981 census: Household Head born in New Commonwealth and Pakistan") +
  scale_x_discrete(labels=label_wrap(12)) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1981_census_newcommwealth_agedistr.png",
       width=30,height=24,units="cm")

# 'East Africa' and 'Africa Remainder' are part of the New Commonwealth
# from that I assume that
# 'East Africa' = Kenya,Uganda,Tanzania,Zambia,Zimbabwe,Botswana (?)
# 'Africa Remainder' = Nigeria, Sierra Leone, Ghana, The Gambia
# country of birth
cntr_of_birth_1981census <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1981census/2408700702853367_country_of_birth.csv",
  skip=4)

cntr_of_birth_1981census %>%
  filter(!grepl("Males|Females",Cell) &
          grepl("Africa|Bangl|India|Pakist",Cell)) %>%
  mutate(region=trimws(gsub(": Total","",Cell)),
         meta_region=ifelse(grepl("Africa",region),"Africa",region)) %>%
  group_by(meta_region) %>% mutate(total=sum(England)) %>%
ggplot(aes(x=meta_region,y=England/1e3,fill=ifelse(grepl("Africa",region),region,NA))) + 
  geom_bar(stat="identity",position="stack") + 
  geom_text(aes(label=ifelse(!grepl("Remainder",region),paste0(round(England/1e3),"k"),NA),
                y=20+England/1e3),size=6) +
  geom_text(aes(label=ifelse(grepl("Africa",region),paste0(round(total/1e3),"k"),NA),
                y=20+total/1e3),size=6) +
  xlab("") + ylab("thousands") + scale_y_continuous(expand=expansion(add=c(3,20)) ) +
  ggtitle("1981 census: country of birth") + labs(fill="") +
  scale_x_discrete(labels=label_wrap(8)) + # scale_fill_manual(values = ) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1981_CoB_noageres.png",
       width=30,height=24,units="cm")

# using the age distrib for all FB 'new commonwealth'
for (k_eth in 1:4) {
  val_eth <- (cntr_of_birth_1981census %>%
    filter(!grepl("Males|Females",Cell) & 
             grepl("Africa|Bangl|India|Pakist",Cell)) %>%
    mutate(region=trimws(gsub(": Total","",Cell)),
           region=ifelse(grepl("Africa",region),"Africa",region)) %>% 
    group_by(region) %>% summarise(value=sum(England)))[k_eth,c("region","value")]
  if (!exists("l_eth_1981census")) {l_eth_1981census <- list()}
  l_eth_1981census[[k_eth]] <- eth_1981census %>%
    filter(grepl("New Comm",categ) & grepl("Aged|Pensionable",categ)) %>%
    separate_wider_delim(cols=categ,delim = ": ",names=c("age","CoB","eth")) %>%
    mutate(age=gsub(" - ","-",age),age=factor(age,levels=unique(age))) %>%
    filter(grepl("outside",CoB)) %>%
    mutate(value=val_eth$value*value/sum(value),CoB=val_eth$region) %>% 
    select(age,value,CoB)
}

l_eth_1981census %>% bind_rows() %>%
ggplot(aes(x=age,y=value/1e3)) + 
  facet_wrap(~CoB,scales = "free_y") +
  geom_bar(stat="identity",position="dodge") +
  xlab("") + ylab("(thousands)") + 
  ggtitle("1981 census country of origin (using age distribution of New CommW.)") +
  scale_x_discrete(labels=label_wrap(10)) + 
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1981_census_CoB_inferred_age_distr.png",
       width=34,height=24,units="cm")

write_csv(l_eth_1981census %>% bind_rows(),
          file="output/ODEs/time_since_immigr/model_inputs/1981_census_CoB_inferred_age_distr.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# 1991 census
ethn_fiveagegrps_1991census <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1991census/10447041229909982_age_info.csv")

ethn_fiveagegrps_1991census %>%
  filter(grepl("pakist|bangl|black afr|india",categ)) %>% select(!id) %>%
  mutate(age=factor(age,levels=unique(age))) %>%
  group_by(categ) %>% 
  mutate(categ=gsub("\\b([a-z])", "\\U\\1", categ, perl=TRUE),
         prop=value/sum(value),
         ethn_total=ifelse(grepl("over",age),sum(value),NA),
         ethn_max=max(value)) %>%
ggplot(aes(x=age,y=value/1e3)) + facet_wrap(~categ,scales = "free_y") +
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(label=paste0(round(value/1e3),"k (",round(prop*100),"%)"),y=10+value/1e3)) +
  geom_text(aes(y=ethn_max/1e3,label=ifelse(!is.na(ethn_total),
              paste0("Σ: ",round(ethn_total/1e3),"k"),""))) +
  xlab("") + ylab("thousands") + ggtitle("1991 census") +
  scale_x_discrete(labels=label_wrap(10)) + scale_y_continuous(expand=expansion(add=c(3,10))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1991_ethn_by_age_coarse.png",
       width=34,height=24,units="cm")

# ethnicity data fine grained
ethn_age_1991census <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1991census/13380141499762671.csv",skip=6)

# plot
ethn_5yr_agegr_1991census <-  ethn_age_1991census %>%
  filter(grepl("Bangl|India|Black Afric|Pakis",Cell) & grepl("aged",Cell)) %>%
  mutate(Cell=gsub(" - | -  ","-",gsub(" )","",gsub("\\(","",trimws(Cell))))) %>%
  separate_wider_delim(cols=Cell,delim=" : ",names=c("sex","age","id2","ethn")) %>%
  select(!c(id2)) %>%
  mutate(sex=ifelse(grepl("Males",sex),"male","female"),
    age=gsub("aged    |aged   ","",age),
    age=ifelse(grepl("15|16|18",age),"15-19",age),
    age=factor(age,levels=unique(age))) %>%
  group_by(age,ethn) %>%
  summarise(value=sum(England)) %>%
  group_by(ethn) %>%
  mutate(max_val=max(value))
# plot
ethn_5yr_agegr_1991census %>%
ggplot(aes(x=age,y=value/1e3)) + facet_wrap(~ethn,scales = "free_y") +
  geom_bar(stat="identity",position="dodge") +
  geom_text(data=ethn_5yr_agegr_1991census %>% 
              group_by(ethn) %>% summarise(age="70-74",value=sum(value)),
            aes(y=value/1e4,label=paste0("Σ: ",round(value/1e3),"k") ),size=6 ) +
  geom_text(aes(y=0.05*(max_val/1e3)+value/1e3,label=round(value/1e3,1)),size=3) +
  xlab("") + ylab("(thousands)") + ggtitle("1991 census: ethnicity (UK+non-UK-born)") +
  scale_x_discrete(labels=label_wrap(10)) + 
  theme_bw() + standard_theme # + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1991_ethn_by_age_finegrained.png",
       width=34,height=24,units="cm")

# country of birth
cntr_birth_1991 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/1991census/29218031039725703.csv",
  skip=6)

cntr_birth_1991 %>%
  filter(grepl("Born in",Cell) & grepl("India|Pakis|Bangl|Afric",Cell)) %>%
  separate_wider_delim(cols=Cell,delim=" : ",names=c("CoB","sex")) %>%
  mutate(CoB=case_when(grepl("India",CoB) ~ "India",
                       grepl("Pakist",CoB) ~ "Pakistan",
                       grepl("Bangl",CoB) ~ "Bangladesh",
                       grepl("Eastern Afr",CoB) ~ "Eastern Africa",
                       grepl("Other Afr",CoB) ~ "Africa Remainder") ) %>%
  group_by(CoB) %>% summarise(value=sum(England)) %>%
  mutate(meta_region=ifelse(grepl("Africa",CoB),"Africa",CoB)) %>%
  group_by(meta_region) %>% mutate(total=sum(value)) %>%
ggplot(aes(x=meta_region,y=value/1e3,fill=ifelse(grepl("Afric",meta_region),CoB,NA))) + 
  geom_bar(stat="identity",position="stack") + labs(fill="") +
  geom_text(aes(label=ifelse(!grepl("Remainder",CoB),paste0(round(value/1e3),"k"),NA),
                y=10+value/1e3 ),size=6) +
  geom_text(aes(label=ifelse(grepl("Afric",meta_region),
              paste0(round(total/1e3),"k"),NA),y=10+total/1e3 ),size=6) +
  xlab("") + ylab("thousands") + ggtitle("1991 census: country of birth") +
  scale_x_discrete(labels=label_wrap(10)) + 
  scale_y_continuous(expand=expansion(add=c(3,10))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/1991_CoB_noageres.png",
       width=34,height=24,units="cm")

# country of orig, household (head) data
cntr_birth_age_1991 <- read_csv( paste0(
  "data/demogr_migration_data/ONS_demographics/1991census/",
  "10963761049655013_CoB_ethn_household.csv"),
  skip=6) %>%
  filter(grepl("New Common",Cell) & grepl("born",Cell)) %>%
  separate_wider_delim(cols=Cell,delim=" : ",names=c("id","Cell")) %>%
  select(!id) %>% 
  separate_wider_delim(cols=Cell,delim="born ",names=c("age","CoB")) %>%
  rename(value=England) %>%
  mutate(age=trimws(gsub(" - ","-",age)),age=factor(age,levels=unique(age)),
         CoB=gsub(" )","",CoB)) %>% filter(!grepl("Total",age)) %>%
  group_by(CoB) %>% mutate(prop=value/sum(value)) 
# plot
cntr_birth_age_1991 %>%
ggplot(aes(x=age,y=value/1e3,fill=CoB)) +
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(label=paste0(round(value/1e3),"k (",round(prop*100),"%)"),y=10+value/1e3),
            position=position_dodge(width=1)) +
  xlab("") + ylab("thousands (% of total)") + 
  ggtitle("1991 census: persons in HHs with New CommW-born head") +
  scale_x_discrete(labels=label_wrap(10)) +
  scale_y_continuous(expand=expansion(add=c(3,10))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave(paste0("output/ODEs/time_since_immigr/model_inputs/",
       "1991_census_newcommwealth_agedistr.png"),
       width=34,height=24,units="cm")

# write_csv(l_eth_1981census %>% bind_rows(),
#     file="output/ODEs/time_since_immigr/model_inputs/1981_census_CoB_inferred_age_distr.csv")

# in 1991 we have:
# ethnicity with fine-grained age info w/o CoB
# UK/nonUK-born for entire 'New Commonwealth' group by age (cutpoints: 5,15,30,45,PA)
# CoB w/o any age info

# connect ethnicity (ethn_5yr_agegr_1991census) with (cntr_birth_age_1991)
ethn_5yr_agegr_1991census
# with 
cntr_birth_age_1991

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# 2001 census

census_2001_ethn_CoB <- read_csv(
  "data/demogr_migration_data/ONS_demographics/2001census/3433223201115791.csv",
         skip = 9,n_max=6)

census_2001_ethn_CoB %>% select(!contains("All categ")) %>%
  pivot_longer(!`Country of Birth`,names_to = "ethnicity") %>%
  rename(CoB=`Country of Birth`) %>%
  mutate(ethnicity=gsub(".*: ","",ethnicity), CoB=gsub(": .*","",CoB)) %>%
  group_by(ethnicity) %>% mutate(max_val=max(value[!grepl("All",CoB)]),
         tot_eth=sum(value[!grepl("All",CoB)]),prop=value/tot_eth) %>%
  filter(prop>1/200 & !grepl("All",CoB)) %>%
ggplot(aes(x=CoB,y=value/1e3)) + facet_wrap(~ethnicity,scales="free") +
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(label=paste0(round(value/1e3),"k (",
                             round(prop*100,1),"%)"),y=10+value/1e3)) +
  geom_text(x=0.63,color="red",size=5,aes(label=ifelse(grepl("United",CoB),
      paste0("Σ: ",round(tot_eth/1e3),"k"),NA),y=max_val/1e3+10)) +
  xlab("") + ylab("thousands (% of total)") + ggtitle("2001 census: ethnicity + CoB") +
  scale_x_discrete(labels=label_wrap(10)) + scale_y_continuous(expand=expansion(add=c(3,15))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/2001_census_ethn_CoB_noageinfo.png",
       width=34,height=24,units="cm")

# age distrib (crude, 3 groups) by country of birth
census_2001_CoB_age <- read_csv(
  "data/demogr_migration_data/ONS_demographics/2001census/40078391255846844.csv",
  skip=9,n_max=8)[-1,]

census_2001_CoB_age %>% rename(CoB=`Country of Birth`) %>% 
  pivot_longer(!CoB,names_to="age") %>%
filter(!grepl("United",CoB) & !grepl("All p",age)) %>%
  group_by(CoB) %>% mutate(prop=value/sum(value)) %>%
ggplot(aes(x=age,y=value/1e3)) + facet_wrap(~CoB,scales="free") +
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(label=paste0(round(value/1e3),"k (",round(prop*100,1),"%)"),y=10+value/1e3)) +
  xlab("") + ylab("thousands (% of total)") + ggtitle("2001 census: CoB + age") +
  scale_x_discrete(labels=label_wrap(10)) + scale_y_continuous(expand=expansion(add=c(3,15))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/2001_census_CoB_3agegroups.png",
       width=34,height=24,units="cm")

# age distrib by ethnicity
census_2001_ethn_age <- read_csv(
  "data/demogr_migration_data/ONS_demographics/2001census/34241891820433222.csv",
  skip=9,n_max=8)[-1,-(2:3)]

census_2001_ethn_age %>% rename(age=variable) %>% 
  pivot_longer(!age,names_to="ethnicity") %>%
  mutate(ethnicity=gsub(".*: ","",ethnicity), 
         age=gsub(" and over","+",gsub(" to ","-",gsub("AGE - ","",age)))) %>%
  group_by(ethnicity) %>% mutate(prop=value/sum(value)) %>%
ggplot(aes(x=age,y=value/1e3)) + facet_wrap(~ethnicity,scales="free") +
  geom_bar(stat="identity",position="dodge") +
  geom_text(aes(label=paste0(round(value/1e3),"k\n(",
        round(prop*100,1),"%)"),y=1.1*value/1e3),color="red") +
  xlab("") + ylab("thousands (% of total)") + ggtitle("2001 census: ethnicity + age") +
  scale_x_discrete(labels=label_wrap(10)) + scale_y_continuous(expand=expansion(add=c(3,20))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave("output/ODEs/time_since_immigr/model_inputs/2001_census_ethnicity_agegroups.png",
       width=34,height=24,units="cm")
}
### OFF
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 