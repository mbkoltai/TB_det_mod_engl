### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# demographic inputs
source("fcns/main_fcns.R")
# library(ggrepel)

# these are scripts for analysing demographic data
# (there are some older scripts in "fcns/data_explore.R" also dealing with demographic or ETS data)
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### IBM input URLs --------------

url_list <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
                   c("starting_pop_2011_L_6c.txt",
                     "births_2011-2060_L_6c.txt",
                     "mort_2011-2060_L_6c_Ext.txt",
                     "EmmSurvModelParams_3v6c_ForIBM.txt",
                     "JointAgeSexDistr_3v6c_ForIBM.txt",
                     "ImmediateSettlement_6c_forIBM.txt",
                     "immigs_2011-2060_L_6c.txt",
                     "EmmRates_2011-2060_L_6c.txt"))

data_col_dict <- read_csv("data/demogr_migration_data/IBM/reformat_txt_to_csv/data_col_dict.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ONS 2021 data --------------
# ONS 2021 census: 6 ethnicity of interest, foreign-born/UK-born
#  (White, Indian, Bangl, Pakistani, Black-Afr, Chinese)
sel_ethn_code <- c("African: African","Bangladeshi","Chinese","Indian","Pakistani",
                   "White") # "White: Other White","White: English"
# 10-15 yr age groups
ons_custom_filtered_2021 <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-11-01T12 27 58Z.csv") 
ons_2021_ethn_age_ROB <- fcn_ons_census_agegr_ethn(ons_custom_filtered_2021,
              sel_ethn_grps_ins_code = c("African: African","Bangladeshi",
                                         "Chinese","Indian","Pakistani","White"))

# PLOT
sel_var <- c("Observation","perc_pop")[2]
xx <- ons_2021_ethn_age_ROB %>% 
  group_by(ethnicity,ROB) %>% 
  summarise(max_obs=max(Observation),tot_pop=sum(Observation)) %>% 
  rowwise() %>% mutate(x_val=ifelse(grepl("foreign",ROB),-1,1)*ifelse(
                      grepl("perc",sel_var),10,3/4*max_obs)/ifelse(grepl("perc",sel_var),1,1e3),
         y_val=ifelse(grepl("foreign",ROB),1,length(ons2021_age_groups)),
         lab_val=paste0(round(tot_pop/1e3),"K"))
# PLOT
ons_2021_ethn_age_ROB %>% ggplot() +
  geom_bar(aes(x=ifelse(grepl("foreign",ROB),-get(sel_var),
                        get(sel_var))/ifelse(grepl("perc",sel_var),1/100,1e3),
               y=agegroup,fill=ROB),color="black",stat="identity",linewidth=1/4) + 
  facet_wrap(~ethnicity,scales="free_x") +
  geom_text(data=xx,aes(x=x_val,y=y_val,label=lab_val)) +
  xlab(ifelse(sel_var %in% "perc_pop","% popul","thousand ppl")) + ylab("") + 
  theme_bw() + standard_theme
# save
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/ethnicity_",
              ifelse(sel_var %in% "perc_pop","perc_pop","abs_num"),".png"), 
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS 2021 data: ethnicity vs country of birth --------------

custom_filtered_2023_12_11T19_17_45Z <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-12-11T19 17 45Z.csv") %>%
  select(!contains("Code"))

### ### ### ### ### ### ### ### ### ### ### ###
# Africans 

df$country <- with(df, reorder(country, -value, FUN = function(x) x))

custom_filtered_2023_12_11T19_17_45Z %>% 
  mutate(CoB=`Country of birth (60 categories)`, CoB=gsub(" \\(.*","",gsub(".*\\: ","",CoB))) %>%
  filter(!grepl("England|Scotland|Wales|Northern Ireland|Britain|United Kingdom",CoB) & 
         grepl("Africa",`Ethnic group (20 categories)`) & 
         !grepl(": Caribbean",`Ethnic group (20 categories)`)) %>%
  mutate(ethnicity=gsub(".*\\: ","",`Ethnic group (20 categories)`),
         CoB=str_wrap(CoB,width=10)) %>%
  group_by(CoB,`Ethnic group (20 categories)`,ethnicity) %>%
  summarise(Observation=sum(Observation)) %>%
  ungroup() %>% mutate(n_eth=as.numeric(factor(ethnicity))) %>%
  group_by(`Ethnic group (20 categories)`,ethnicity) %>%
  mutate(ethn_cob=reorder(paste0(CoB,"_",n_eth),-Observation)) %>%
  filter(Observation>1e3) %>%
ggplot(aes(x=ethn_cob,y=Observation/1e3)) + 
  geom_bar(stat="identity",width=5/6,color="black") + 
  facet_wrap(~`Ethnic group (20 categories)`,scales="free",nrow=3) + 
  xlab("country/region of birth") + ylab("thousand ppl") + theme_bw() +
  theme(axis.text.x=element_text(size=11,vjust=1/2,angle=90),axis.text.y=element_text(size=11),
        legend.position="none",strip.text=element_text(size=14))
# ggsave
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/ONS_Black_groups_ONS.png"),
       width=40,height=25,units="cm")

### ### ### ### ### ### ### ### ### ### ### ###

for (k_sel in 1:4) {

sel_ethn <- c("Pakistan","Bangladesh","India","Africa")[k_sel]

if (grepl("Africa",sel_ethn)) {
  sel_region <- "Central and Western Africa|South and Eastern Africa"
}  else {sel_region <- sel_ethn}

# plot
x_RoB <- custom_filtered_2023_12_11T19_17_45Z %>%
  filter(grepl(ifelse(sel_ethn %in% "Africa","African: African",sel_ethn),
               `Ethnic group (20 categories)`) ) %>%
  mutate(CoB=`Country of birth (60 categories)`) %>% # , CoB=gsub(".*\\: ","",CoB),CoB=gsub(" \\(.*","",CoB)
  filter(!grepl("England|Scotland|Wales|Northern Ireland|Britain|United Kingdom",CoB)) %>% 
  rowwise() %>%
  mutate(region_of_birth=CoB,
         # ifelse(grepl(sel_region,CoB),ifelse(grepl("Africa",sel_region),"Sub-Sah-Afr",sel_region), CoB),
        n_RoB=length(strsplit(region_of_birth,split = ":")[[1]]),
        region_of_birth=ifelse(n_RoB>1,paste0(strsplit(region_of_birth,split = ":")[[1]][2],collapse = ":"),
                               region_of_birth),
         CoB_aggr=factor(ifelse(grepl(sel_region,CoB), 
                         ifelse(grepl("Africa",sel_region),"Sub-Sah-Afr",sel_region),"other"),
                         levels=c(ifelse(grepl("Africa",sel_region),"Sub-Sah-Afr",sel_region),"other")),
         region_of_birth=paste0(ifelse(CoB_aggr %in% "other","0_","1_"),
                                str_wrap(region_of_birth,width=15))) %>%
  group_by(`Age (C) (8 categories)`,region_of_birth,CoB_aggr) %>%
  summarise(Observation=sum(Observation)) %>%
  group_by(`Age (C) (8 categories)`,CoB_aggr) %>% 
  mutate(value_aggr=ifelse(Observation==max(Observation),sum(Observation),NA),
         value_max=ifelse(!is.na(value_aggr),max(Observation),NA)) %>%
  rowwise() %>% mutate(y_pos_val=max(1.1*value_max/1e3,5+value_max/1e3))
# 
x_RoB %>% filter(Observation>500) %>%
ggplot(aes(x=CoB_aggr,y=Observation/1e3,fill=region_of_birth,group=region_of_birth)) + 
  geom_bar(stat="identity",color="black",position = "dodge") +
  geom_text(aes(y=y_pos_val,label=paste0(round(value_aggr/1e3,1),"k")),size=5) +
  facet_wrap(~`Age (C) (8 categories)`,scales="free_y") + xlab("") + ylab("thousand ppl") +
  geom_vline(xintercept = 1.5) +
  scale_y_continuous(expand=expansion(mult=c(0.02,0.2))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0),legend.text=element_text(size=10),
    legend.position="top") + guides(fill=guide_legend(ncol=6)) + ggtitle(sel_ethn)
# save
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/",sel_ethn,"_Ethn_CoB.png"), 
       width=40,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ONS 2021 data: ethnicity vs passport --------------

custom_filtered_2023_12_12T14_20_16Z <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-12-12T14 20 16Z.csv") %>%
  select(!contains("Code"))

eth_list <- c("Bangladesh","Indian","Pakistan","African","Chinese")
list_passport_props <- list()
save_flag <- F
for (k_sel in 1:length(eth_list)) {

sel_ethn <- eth_list[k_sel]
# plot
xx_passport <- custom_filtered_2023_12_12T14_20_16Z %>%
  filter(grepl(ifelse(sel_ethn %in% "African","African: African",sel_ethn),`Ethnic group (20 categories)`) & 
           grepl("outside",`Country of birth (UK) (3 categories)`) & Observation>0) %>% 
  rowwise() %>% mutate(
         n_passport=length(strsplit(`Passports held (18 categories)`,split = ":")[[1]]),
         passport=strsplit(`Passports held (18 categories)`,split = ":")[[1]][n_passport],
         passport=str_wrap(passport,width=15),
         world_region=case_when(
           grepl("Southern Asia",`Passports held (18 categories)`) ~ "Southern Asia",
           grepl("Afr",sel_ethn)&
             grepl("Western Africa|South and Eastern Africa",`Passports held (18 categories)`) ~ "Sub-Sah Africa",
           grepl("Chin",sel_ethn) & grepl("Eastern Asia",`Passports held (18 categories)`) ~ "Eastern Asia"),
         passport_aggr=case_when(!is.na(world_region) ~ sel_ethn,
                                 grepl("United Kingdom",`Passports held (18 categories)`) ~ "UK",
                                 .default = "other"),
         passport_aggr=factor(passport_aggr,levels=c("UK",sel_ethn,"other")),
         passport=paste0(ifelse(grepl("other",passport_aggr),"2_",
                                ifelse(grepl("UK",passport_aggr),"0_","1_")),passport)) %>% 
  select(!n_passport) %>%
  group_by(`Age (C) (8 categories)`,passport_aggr) %>%
  mutate(value_aggr=sum(Observation),passport=unique(passport),
         value_aggr=ifelse(Observation==max(Observation),value_aggr,NA),
         max_val=ifelse(is.na(value_aggr),NA,max(Observation)),
         lw_val=ifelse(value_aggr %in% "other",NA,"black")) 
# 
xx_passport %>% filter(Observation>500) %>%
ggplot(aes(x=passport_aggr,y=Observation/1e3,fill=passport)) + 
  geom_bar(stat="identity",position="dodge",color="black") +
  geom_text(aes(y=1.1*max_val/1e3,label=paste0(round(value_aggr/1e3,1),"k")),size=5) +
  facet_wrap(~`Age (C) (8 categories)`,scales="free_y") + 
  # scale_color_manual(values = c("black",NA)) + labs(color="hh",fill="hh") +
  xlab("") + ylab("thousand ppl") + geom_vline(xintercept=c(1.5,2.5)) + 
  scale_y_continuous(limits=c(0,NA),expand=expansion(mult=c(0,0.045))) +
  theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0)) + ggtitle(sel_ethn)
# save
if (save_flag) {
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/passport/",sel_ethn,"_passport.png"),
       width=40,height=22,units="cm") }

list_passport_props[[k_sel]] <- xx_passport %>% 
  rename(agegroup=`Age (C) (8 categories)`) %>%
  group_by(passport_aggr,agegroup) %>%
  summarise(Observation=sum(Observation)) %>%
  arrange(agegroup) %>% mutate(Ethnicity=sel_ethn)
}
names(list_passport_props) <- eth_list

immigr_other_cntrs_scaling <- list_passport_props %>% bind_rows() %>%
  filter(!passport_aggr %in% "UK") %>%
  group_by(Ethnicity,agegroup) %>%
  summarise(scaling_fact=sum(Observation)/Observation[!grepl("other",passport_aggr)]) %>%
  rowwise() %>%
  mutate(Ethnicity=case_when(
    Ethnicity %in% "African" ~ unique(ons_2011_ethn_age_ROB$Ethnicity)[
                                                grepl("Afric",unique(ons_2011_ethn_age_ROB$Ethnicity))],
    Ethnicity %in% "Bangladesh" ~ unique(ons_2011_ethn_age_ROB$Ethnicity)[
      grepl("Bangl",unique(ons_2011_ethn_age_ROB$Ethnicity))],
    Ethnicity %in% "Chinese" ~ unique(ons_2011_ethn_age_ROB$Ethnicity)[
      grepl("Chin",unique(ons_2011_ethn_age_ROB$Ethnicity))],
    Ethnicity %in% "Indian" ~ unique(ons_2011_ethn_age_ROB$Ethnicity)[
      grepl("India",unique(ons_2011_ethn_age_ROB$Ethnicity))],
    Ethnicity %in% "Pakistan" ~ unique(ons_2011_ethn_age_ROB$Ethnicity)[
      grepl("Pakist",unique(ons_2011_ethn_age_ROB$Ethnicity))]))


write_csv(immigr_other_cntrs_scaling,file = "data/demogr_migration_data/immigr_other_cntrs_scaling.csv")

# passport + year of arrival (no age information)
custom_filtered_2023_12_13T19_32_56Z <- read_csv(
  "data/demogr_migration_data/ONS_demographics/custom-filtered-2023-12-13T19 32 56Z.csv") %>%
  select(!contains("Code"))

  sel_ethn <- c("Bangladesh","Indian","Pakistan","African","Chinese")[2]
    
    # plot
    xx_passport <- custom_filtered_2023_12_13T19_32_56Z %>%
      filter(grepl(ifelse(sel_ethn %in% "African","African: African",sel_ethn),`Ethnic group (20 categories)`) & 
               grepl("outside",`Country of birth (UK) (3 categories)`) & Observation>0) %>% 
      rowwise() %>% mutate(
        n_passport=length(strsplit(`Passports held (18 categories)`,split = ":")[[1]]),
        passport=strsplit(`Passports held (18 categories)`,split = ":")[[1]][n_passport],
        passport=str_wrap(passport,width=15),
        world_region=case_when(grepl("Southern Asia",`Passports held (18 categories)`) ~ "Southern Asia",
                               grepl("Western Africa|South and Eastern Africa",
                                     `Passports held (18 categories)`) ~ "Sub-Sah Africa",
                               grepl("Eastern Asia",`Passports held (18 categories)`) ~ "Eastern Asia"),
        passport_aggr=ifelse(!is.na(world_region) | grepl("United Kingdom",`Passports held (18 categories)`), 
                             paste0(sel_ethn,"_or_UK"),"other"),
        passport_aggr=factor(passport_aggr,levels=c(paste0(sel_ethn,"_or_UK"),"other")),
        passport=paste0(ifelse(grepl("other",passport_aggr),"0_","1_"),passport)) %>% 
      select(!n_passport) %>%
      group_by(`Age (C) (8 categories)`,passport_aggr) %>%
      mutate(value_aggr=sum(Observation),passport=unique(passport),
             value_aggr=ifelse(Observation==max(Observation),value_aggr,NA),
             max_val=ifelse(is.na(value_aggr),NA,max(Observation)),
             lw_val=ifelse(value_aggr %in% "other",NA,"black")) 

# NO AGE RESOLUTION, but faceted by time of arrival
sel_ethn <- c("Arab","Indian","Bangladesh")[3]
custom_filtered_2023_12_13T19_32_56Z %>%
  filter(grepl(sel_ethn,`Ethnic group (20 categories)`) & 
           !grepl("Born",`Year of arrival in the UK (6 categories)`)) %>%
  mutate(passport=`Passports held (11 categories)`,
         year_arrival=`Year of arrival in the UK (6 categories)`,
         last_yr=as.numeric(str_extract(year_arrival, "\\d+$"))) %>%
  filter(!is.na(last_yr)) %>%
  ungroup() %>% mutate(last_yr=dense_rank(last_yr)) %>%
  group_by(year_arrival) %>%
  mutate(n_uk_passp=Observation[grepl("United K",passport)],
         n_nonuk_passp=sum(Observation[!grepl("United K",passport)])) %>%
  filter(!grepl("United K",passport)) %>%
  mutate(passport=str_wrap(passport,width=10)) %>%
  group_by(year_arrival) %>%
  mutate(max_val=ifelse(max(Observation)==Observation,max(Observation),NA),
         n_uk_passp=ifelse(!is.na(max_val),n_uk_passp,NA),
         n_nonuk_passp=ifelse(!is.na(max_val),n_nonuk_passp,NA),
         n_other_passports=n_nonuk_passp-max_val) %>%
  ungroup() %>% filter(Observation>100) %>%
  mutate(year_arrival=fct_reorder(year_arrival,last_yr)) %>%
ggplot(aes(x=reorder(passport,Observation),y=Observation/1e3)) + 
  geom_bar(stat="identity") + 
  facet_wrap(~year_arrival,scale="free") + 
  geom_text(aes(x=2,y=0.8*max_val/1e3,label=paste0(
                round(n_uk_passp/1e3,1),"k UK passports\n",
                round(n_other_passports/1e3,1),"k other passports\n",
                round(max_val/1e3,1),"k ", sel_ethn," passports")), size=6) +
  xlab("passport") + ylab("thousand ppl") + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=13,angle=0)) + ggtitle(sel_ethn)
# save
ggsave(paste0("output/demogr_migration_data_plots/ONS_2021_census/ONS_",sel_ethn,"_groups_passport.png"),
       width=40,height=25,units="cm")


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### starting popul (starting_pop_2011_L_6c.csv) --------------

starting_pop_2011_L_6c <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("starting_pop_2011",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="starting_pop_2011_L_6c.csv")

# plot (ROB=0 -> NON-UK-BORN)
sel_var <- c("Value","perc_pop")[1]
if(grepl("Value",sel_var)) {
  max_log <- floor(log2(max(starting_pop_2011_L_6c$Value)/1e3))
  y_scale_vals <- c(-2^(max_log:1),0,2^(1:max_log))
    # seq.default(-round(max(starting_pop_2011_L_6c$Value)/1e4)*10,
    #                               round(max(starting_pop_2011_L_6c$Value)/1e4)*10, by=10)
  } else {     y_scale_vals <- -5:8 }

starting_pop_2011_L_6c %>% rowwise() %>%
  mutate(ROB_name=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                          data_col_dict$num_value==ROB],
         Sex=factor(data_col_dict$meaning[data_col_dict$name %in% "Sex" & 
                                            data_col_dict$num_value==Sex])) %>%
  group_by(Ethnicity,ROB,Sex) %>% 
  mutate(perc_pop=100*Value/sum(Value)) %>%
ggplot(aes(x=Age,y=ifelse(ROB==1,get(sel_var),-get(sel_var))*ifelse(sel_var %in% "Value",1/1e3,1),
           color=Sex,linetype=factor(ROB_name),group=interaction(ROB_name,Sex))) + 
  geom_line(linewidth=1.1) + facet_wrap(~Ethnicity,scales="free_y") + 
  geom_hline(yintercept=0,linewidth=1/3) + labs(color="",linetype="RoB") +
  scale_y_continuous(breaks=y_scale_vals,labels=abs(y_scale_vals)) +
  scale_linetype_manual(values=c("solid","dotted")) +# scale_linewidth_manual(values=c(1,1.3)) +
  ylab(paste0(ifelse(sel_var %in% "Value","thousand individuals","% population"))) +
  theme_bw() + standard_theme
# save
IBM_filepath <- "output/demogr_migration_data_plots/IBM/"
ggsave(paste0(IBM_filepath,"starting_pop_2011_L_6c_",
              ifelse(sel_var %in% "perc_pop","perc_pop","abs_num"),".png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### EmmSurvModelParams_3v6c_ForIBM --------------

# EmmSurvModelParams_3v6c_ForIBM.txt
# Re-emigration parameters by entry year, visa category and ethnicity. 
# Generated by python script MY_analysis.py, section: Generate emigration survival parameter file. 
# For immigration and emigration of non-UK-born populations for 
# [Indian, Chinese, Pakistani, Bangladeshi, Black-African]

# LOAD DATA
EmmSurvModelParams_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("EmmSurvModel",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="EmmSurvModelParams_3v6c_ForIBM.csv")

# EXPLANATION
# see here: 
# https://hub.ovh2.mybinder.org/user/
# jamestruscott-jupyterbinder-bee75in9/doc/tree/EmigrationModel/EmigFitting.ipynb
# These are not data but parameter value estimates
# the emigration numbers are calculated by the yrly change in valid visas
# fitted by a logistic survival curve
# sigma(t) = 0.5*(1 - tanh(k*(t-delta)/2))
# then cumulative 'survival' (still in country), S(t):
# S(t) = p + (1-p)*sigma(t)/sigma0
# meaning of ParamIndex:
# ParamIndex = {0,1,2,3} -> {p, k, δ, I0}

# plot the function w/ example values
# x_vals <- seq.default(0,5,length.out=100); plot(x_vals,0.2+(1-0.2)*(1-tanh(x_vals)))

# what is in it? Summary of all columns
l_summ <- bind_rows(
  lapply(lapply(1:(ncol(EmmSurvModelParams_3v6c_ForIBM)-1), 
                function(x) data.frame(table(EmmSurvModelParams_3v6c_ForIBM[,x])) ), function(x)
                  data.frame(varname=colnames(x)[1],x %>% rename(categ=!!sym(colnames(x)[1])) ) ))

# plot (varname, categ, Freq)
l_summ %>%
ggplot() + facet_wrap(~varname,scales = "free") + 
  geom_bar(aes(x=categ,y=Freq),stat="identity") + 
  theme_bw() + standard_theme

# delta smaller than (-1)?
# EmmSurvModelParams_3v6c_ForIBM %>% 
#   mutate(Param=c("p", "k", "δ", "I0")[ParamIndex+1],
#         delta_neg=ifelse(ParamIndex==2,ifelse(Value<(-1),T,F),NA)) %>%
#   group_by(Visa,Country,EntryYear) %>% 
#   mutate(delta_neg=ifelse(any(delta_neg),T,F)) %>%
#   filter(delta_neg) %>%
# ggplot(aes(x=EntryYear,fill=Visa,y=Value)) + facet_grid(Param~Country,scales = "free") + 
#   geom_bar(stat="identity",position=c("dodge","stack")[1],color="black",linewidth=1/16) +
#   ylab("parameter value") + labs(fill="") + # scale_x_continuous(expand=expansion(0.03,0)) + 
#   theme_bw() + standard_theme + theme(legend.position="top")

emigr_parnames <- c("p", "k", "δ")

# parameters
EmmSurvModelParams_3v6c_ForIBM %>%
  mutate(Param=c(emigr_parnames,"I0")[ParamIndex+1],Value=ifelse(Value==-1,NA,Value)) %>%
  filter(!Param %in% "I0" & !(Param %in% "δ" & Value>10)) %>%
  group_by(EntryYear,Country) %>% mutate(no_par_est=all(is.na(Value))) %>%
  filter(!(no_par_est)) %>% # filter(!is.na(Value)) %>%
ggplot(aes(x=EntryYear,color=Visa,y=Value)) + facet_grid(Param~Country,scales = "free_y") + 
  # geom_bar(aes(fill=Visa),stat="identity",position = c("dodge","stack")[1],color="black",linewidth=1/16) +
  geom_line() + geom_point(shape=21) + # geom_vline(xintercept =(2004:2019)+1/2,linewidth=1/6) + 
  scale_x_continuous(expand=expansion(0.03,0)) + ylab("parameter value") + labs(fill="") +
  theme_bw() + standard_theme + theme(legend.position="top",strip.text = element_text(size=14))
## save
ggsave(paste0(IBM_filepath,"EmmSurvModelParams_3v6c_ForIBM_lineplot",".png"),
       width=33,height=22,units="cm")

# summary table
emigr_param_summ <- EmmSurvModelParams_3v6c_ForIBM %>% 
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1],Value=ifelse(Value==-1,NA,Value)) %>%
  filter(!Param %in% "I0" & !is.na(Value)) %>% group_by(Param,Visa,Country) %>%
  summarise(ci95_low=quantile(Value, probs=0.025,na.rm=T),
            median=median(Value,na.rm=T), mean=mean(Value,na.rm=T),
            ci95_up=quantile(Value, probs=0.975,na.rm=T)) %>%
  pivot_longer(c(ci95_low,mean,median,ci95_up)) %>% 
  pivot_wider(names_from=Param)

# arrivals (I0) per year
EmmSurvModelParams_3v6c_ForIBM %>% # ungroup() %>%
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
  filter(Param %in% "I0") %>%
ggplot(aes(x=EntryYear,fill=Visa,y=Value)) + facet_wrap(~Country,scales = "free_y") + 
  geom_bar(stat="identity",position = c("dodge","stack")[2],color="black",linewidth=1/16) +
  # geom_vline(xintercept =(2004:2019)+1/2,linewidth=1/6) + 
  scale_y_continuous(expand=expansion(0.01,0)) + ylab("# immigrants") + labs(fill="") +
  theme_bw() + standard_theme + theme(legend.position="top")
## save
ggsave(paste0(IBM_filepath,"EmmSurvModelParams_3v6c_ForIBM_I0",".png"),
       width=33,height=22,units="cm")

# generate flows
# S(t) = p + (1-p)*0.5*(1 - tanh(k*(t-delta)/2))
# norm factor: sigma0 = 0.5*(1 - tanh(k*(0-delta)/2))
t_vals <- seq.default(0,10,length.out=21)
plot(t_vals,with(data=list(delta=4,k=1,p_val=1/2,t=t_vals),
     expr=p_val + (1-p_val)*(0.5/(0.5*(1-tanh(k*(0-delta)/2))))*(1-tanh(k*(t-delta)/2))),
     type="b",ylab="S(t)")
# sigmoidal ((delta^k)/(delta^k+t^k) can also work)
# plot(t_vals, with(data=list(delta=4,k=4,p_val=1/2,t=t_vals),
#        expr=p_val+(1-p_val)*(delta^k)/(delta^k+t^k) ),
#      type="b",ylab="S(t)")

em_surv_parsets <- unique((EmmSurvModelParams_3v6c_ForIBM %>% 
  mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
  group_by(Country,Visa,EntryYear) %>% mutate(n_parset=cur_group_id()))$n_parset)

# loop to generate flows
outl_pars <- c(); l_outflows <- list()
for (k_par in em_surv_parsets) {
  xx <- EmmSurvModelParams_3v6c_ForIBM %>% 
    mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1]) %>%
    group_by(Country,Visa,EntryYear) %>% 
    mutate(n_parset=cur_group_id(),wrong_fit=any(Value==(-1))) %>%
    filter(n_parset==k_par)
  if (any(xx$wrong_fit)) {
      par_list[emigr_parnames] <- l_outflows[[k_par-1]][1,emigr_parnames]
      message(paste0("NA param:", k_par))
      # if () break
  } else {
  # extract params
  par_list <- as.list(xx$Value); names(par_list) <- xx$Param
  # check if not outlier (defined here as outside CI95)
  par_med <- emigr_param_summ[grepl("ci95|median",emigr_param_summ$name),] %>%
    filter(Country %in% xx$Country & Visa %in% xx$Visa)
  sel_pars <- EmmSurvModelParams_3v6c_ForIBM %>% 
    filter(Country %in% xx$Country & Visa %in% xx$Visa & Value!=(-1) & ParamIndex<3) %>%
    mutate(Param=c(emigr_parnames, "I0")[ParamIndex+1])
  outl_vals <- lapply(emigr_parnames, 
                      function(x) boxplot.stats((sel_pars %>% filter(Param %in% x))$Value)$out )
  names(outl_vals) <- emigr_parnames
  rr <- unlist(lapply(emigr_parnames, function(x) outl_vals[x] %in% par_list[x] ) )
    # unlist(lapply(emigr_parnames, function(x) 
    #                   { par_list[x] > par_med[grepl("up",par_med$name),x] | 
    #                     par_list[x] < par_med[grepl("low",par_med$name),x]  } ) )
  if (any(rr)) { 
    outl_pars[length(outl_pars)+1] <- k_par
    message(paste0("outlier param:", k_par))
    par_list[emigr_parnames] <- par_med[grepl("median",par_med$name),emigr_parnames]  }
  }
  
  par_list <- as.list(c(par_list,"sigma0"=with(data=par_list,expr=0.5*(1-tanh(k*(0-δ)/2)))))
  # generate time series
  # S(t) = p + (1-p)*(0.5/sigma0)*(1 - tanh(k*(t-delta)/2))
  t_vals <- unique(xx$EntryYear):2019
  time_series <- with(data=par_list,
                      expr=I0*(p + (1-p)*(0.5/sigma0)*(1 - tanh(k*((0:(length(t_vals)-1))-δ)/2))) )
  l_outflows[[k_par]] <- data.frame(xx[1,c("Country","Visa","EntryYear","n_parset")],
                                    p=par_list$p,k=par_list$k,δ=par_list$δ,
                                    year=t_vals,I_t=time_series)
}

I_t_flows_EmmSurvModelParams_3v6c <- bind_rows(l_outflows)
# save output
write_csv(I_t_flows_EmmSurvModelParams_3v6c,
          file=paste0(IBM_filepath,"I_t_flows_EmmSurvModelParams_3v6c.csv"))

# add up outputs (separate by visa categ & RoB)
I_t_flows_EmmSurvModelParams_3v6c %>% filter(year<2020) %>%
ggplot(aes(x=year,y=I_t/1e3,group=EntryYear)) + geom_line(alpha=2/3) + 
  facet_grid(Country~Visa,scales="free_y") + ylab("thousand ppl (still in country)") + 
  theme_bw() + standard_theme

# add up outputs (separate by RoB)
I_t_flows_EmmSurvModelParams_3v6c %>% filter(year<2020) %>%
  group_by(year,Country,EntryYear) %>% summarise(I_t=sum(I_t)) %>%
ggplot(aes(x=year,y=I_t/1e3,fill=EntryYear)) + 
  geom_bar(color="black",stat="identity",linewidth=1/4) + # geom_line(alpha=2/3) + 
  facet_wrap(~Country,scales="free_y") + ylab("thousand ppl (still in country)") + 
  theme_bw() + standard_theme

# inflows/outflows
inflow_outflow_EmmSurvModelParams_3v6c <- I_t_flows_EmmSurvModelParams_3v6c %>% 
  filter(year<2020) %>% 
  select(Country,year,Visa,EntryYear,I_t) %>%
  mutate(inflow=ifelse(year==EntryYear,I_t,NA)) %>%
  group_by(Country,Visa,EntryYear) %>% 
  mutate(outflow=lag(I_t,n=1,order_by=year)-I_t) %>%
  select(!I_t) %>% pivot_longer(cols=c(inflow,outflow)) %>% filter(!is.na(value)) 
# plot
inflow_outflow_EmmSurvModelParams_3v6c %>%
  group_by(Country,Visa,year,name) %>% summarise(value=sum(value)) %>% 
ggplot(aes(x=year,y=ifelse(grepl("in",name),value,-value)/1e3,fill=Visa)) + 
  geom_bar(stat="identity",color="black",linewidth=1/4) +
  facet_wrap(~Country,scales="free_y") + xlab("") + ylab("thousand ppl (inflow/outflow)") + 
  theme_bw() + standard_theme
## save
ggsave(paste0(IBM_filepath,"EmmSurvModelParams_3v6c_ForIBM_inflow_ouflow.png"),
       width=33,height=22,units="cm")

# output from IBM
IBM_outflows <- read_csv("data/demogr_migration_data/IBM/tmp.csv",
                         col_names = c("label", "year", "eth", "age", "outflow")) %>%
  mutate(Country=data_col_dict$meaning[grepl("Ethnic",data_col_dict$name)][eth+1])

IBM_outflows %>% filter(year<2020) %>%   
  group_by(eth,year,Country) %>%
  summarise(value=sum(outflow)) %>%
ggplot(aes(x=year,y=value/1e3)) + 
  geom_bar(stat="identity",color="black",linewidth=1/4) + # 
  geom_line(data=inflow_outflow_EmmSurvModelParams_3v6c %>% filter(grepl("out",name)) %>%
              group_by(year,Country) %>% summarise(value=sum(value)) %>% 
              mutate(Country=gsub("_","-",ifelse(grepl("Bang",Country),"Bangladeshi",Country))),
            color="red") +
  facet_wrap(~Country,scales="free_y") + xlab("") + ylab("outflows (thousand ppl)") + 
  theme_bw() + standard_theme
## save
ggsave(paste0(IBM_filepath,"IBM_outflows.png"),
       width=33,height=22,units="cm")

# are these 2 a constant ratio?
left_join(inflow_outflow_EmmSurvModelParams_3v6c %>% 
              filter(grepl("out",name)) %>%
              group_by(year,Country) %>% summarise(value=sum(value)) %>% 
              mutate(Country=gsub("_","-",ifelse(grepl("Bang",Country),"Bangladeshi",Country))), 
          IBM_outflows %>% filter(year<2020) %>% group_by(year,Country) %>%
            summarise(value_ibm=sum(outflow))) %>%
  filter(!is.na(value_ibm)) %>% mutate(r=value/value_ibm) %>%
ggplot(aes(x=year,y=r,color=Country)) + geom_line(linewidth=1.3) + geom_point(size=2) +
  theme_bw() + standard_theme

# SAVE
write_csv(inflow_outflow_EmmSurvModelParams_3v6c,
      file=paste0(IBM_filepath,"inflow_outflow_EmmSurvModelParams_3v6c.csv"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### age distribution of short-term immigration flows --------------

JointAgeSexDistr_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("JointAgeSexDistr_3v6c_ForIBM",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="JointAgeSexDistr_3v6c_ForIBM.csv")

JointAgeSexDistr_3v6c_ForIBM %>% group_by(Country,Visa,AgeGroupIndex) %>%
  summarise(value=sum(Values)) %>% 
  mutate(agegrp=factor(paste0((0:19)*5,"-",(0:19)*5+4)[AgeGroupIndex+1],
                       levels=paste0((0:19)*5,"-",(0:19)*5+4))) %>%
ggplot(aes(x=agegrp,y=value)) + facet_grid(Visa~Country,scales="free") + 
  geom_bar(stat="identity") + xlab("") + scale_y_continuous(expand = expansion(mult=c(0,0.04))) +
  standard_theme + theme_bw() + theme(axis.text.x=element_text(angle=90))
## save
ggsave(paste0(IBM_filepath,"JointAgeSexDistr_3v6c_ForIBM.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# read in from existing file `immigr_flows_agedistrib.csv`

if (file.exists(file = "data/demogr_migration_data/immigr_flows_agedistrib.csv")) {
  immigr_flows_agedistrib <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv")
} else {
  immigr_flows_agedistrib <- fcn_immigr_age_distrib(
                      source_name="JointAgeSexDistr_3v6c_ForIBM",urllist=url_list,
                      folderpath="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
                      plot_flag=T,ons_dataframe=ons_2011_ethn_age_ROB)
} # note: the I0 column is the sum for ALL visa type for that age group, not (only) for given subcateg

# plot (visa types merged), faceted by age
sel_var <- c("value","value_synth")[2]
xx <- immigr_flows_agedistrib %>% 
  group_by(Country,Visa) %>% mutate(p_synth=mean(p,na.rm = T)) %>%
  ungroup() %>% mutate(p_synth=ifelse(is.na(p),p_synth,p)) %>%
  pivot_longer(c(longterm_imm,shortterm_imm),names_to="length_stay") %>%
  mutate(value_synth=ifelse(is.na(value),age_share*p_synth*I0,value)) %>%
  group_by(Country,EntryYear,agegroup,length_stay) %>%
  summarise(value=sum(value),value_synth=sum(value_synth))

xx %>% filter(EntryYear<2020) %>%
  ggplot(aes(x=EntryYear,y=get(sel_var),color=agegroup,group=agegroup)) +
  geom_line() + geom_point(shape=21) + 
  geom_point(data=xx %>% filter(is.na(value) & EntryYear<2020),color="black",shape=21) +
  facet_grid(length_stay~Country,scales="free_y") +
  xlab("") + ylab("inflow (# individuals)") + labs(fill="") + scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave(paste0(IBM_filepath,"immigr_flows_agedistrib_byduration",
              ifelse(grepl("synth",sel_var),"_NAs_filled",""),".png"), width=40,height=22,units="cm")

age_distrib_visatype <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(agegroup,Visa) %>% summarise(age_share=unique(age_share)) %>%
  pivot_wider(names_from = Visa,values_from = age_share) # check: colSums(age_distrib_visatype[,2:4])
# time series of p values per Visa Type
imm_LT_Visa_EntryYear <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(Visa,EntryYear) %>% summarise(p=unique(p),total=unique(I0)) %>%
  group_by(Visa) %>% mutate(p_synth=na.locf(na.approx(p, na.rm=FALSE)))

# plot
imm_LT_Visa_EntryYear %>% mutate(p_synth=ifelse(is.na(p) & !is.na(p_synth),p_synth,NA)) %>%
  pivot_longer(c(p,total,p_synth)) %>% 
  mutate(metric=ifelse(name %in% "total",name,"p"),
         categ=ifelse(grepl("synt",name) ,"data","synth")) %>%
  ggplot(aes(x=EntryYear,y=value,color=name)) + 
  geom_line(linewidth=1.1) + geom_point(size=2) + facet_grid(metric~Visa,scales="free_y") +
  xlab("") + theme_bw() + standard_theme + theme()
ggsave(paste0(IBM_filepath,"imm_LT_Visa_EntryYear_p_totals.png"),
       width=35,height=22,units="cm")

# add up visa types
imm_LT_Visa_EntryYear %>%
  mutate(LT=p_synth*total,ST=(1-p_synth)*total,synth=ifelse(is.na(p),T,F)) %>% 
  group_by(EntryYear) %>%
  summarise(total=sum(total),ST=sum(ST),LT=sum(LT),synth=any(synth)) %>%
  pivot_longer(c(ST,LT)) %>%
  ggplot(aes(x=EntryYear,y=value,color=synth,group=synth)) + 
  geom_line(linewidth=1.2) + geom_point(size=2) + facet_grid(~name) +
  xlab("") + ylab("") + theme_bw() + standard_theme
ggsave(paste0(IBM_filepath,"imm_LT_EntryYear_p_totals_synth.png"),
       width=35,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### Migrant Journey --------------

# 2022 Migrant Journey data (published 25 May 2023)
# at https://www.gov.uk/government/statistics/migrant-journey-2022-report

migrant_journey_detailed_datasets_MJ_D01 <- read_csv(
  "data/demogr_migration_data/MigrantJourney/migrant-journey-detailed-datasets_MJ_D01.csv",skip=1) %>%
  filter(!is.na(Year))

migr_j_output_path <- "output/demogr_migration_data_plots/migrant_journey/"

### others sources of Indian immigr? ------
migrant_journey_detailed_datasets_MJ_D01 %>%
  filter(grepl("Mauritius|Suriname|Guyana|Fiji|Trinidad|Seychelles|Singapore",Nationality) & 
           `Year of initial leave`==Year & !grepl("Safe",`Initial leave type group`)) %>%
  mutate(`Initial leave type group`=ifelse(grepl("joining",`Initial leave type group`),
                                           "Family",`Initial leave type group`)) %>%
  group_by(Year,Nationality,`Initial leave type group`) %>%
  summarise(Journeys=sum(Journeys,na.rm = T)) %>%
  filter(Year>2010 & Year<2022) %>%
  pivot_wider(names_from=`Initial leave type group`,values_from=Journeys,values_fill = list(Journeys=0)) %>%
  mutate(total=Family+Study+Work+Asylum) %>% 
  pivot_longer(c(Family,Study,Work,Asylum,total),names_to ="Initial leave type group") %>%
  group_by(Nationality,`Initial leave type group`) %>%
  mutate(cumul_val=cumsum(value)) %>% # filter(cumul_val>0) %>%
ggplot(aes(x=Year,y=cumul_val/1e3,color=`Initial leave type group`)) + geom_line() + geom_point() +
  facet_wrap(~Nationality,scales = "free_y") + # scale_y_log10() +
  ylab("thousand ppl") + theme_bw() # + standard_theme

# total inflows?
(migrant_journey_detailed_datasets_MJ_D01 %>%
  filter(grepl("Mauritius|Suriname|Guyana|Fiji|Trinidad|Seychelles|Singapore",Nationality) & 
           Year>2010 & Year<2022 & `Year of initial leave`==Year & 
           !grepl("Safe",`Initial leave type group`)) %>%
  group_by(`Initial leave type group`) %>%
  summarise(Journeys=sum(Journeys)))$Journeys %>% sum()
# 41k total arrivals, but many of these will have left. (and only some of them are Indian, in Singapore ~10%) 
# our deficit for the 35-44y age group only is ~75k

# `Leave type at end of year`: 20 subcategs
# `Leave type group at end of year`: 10 subcategs
#
# `Initial leave type`: 
# `Initial leave type group`: 6 (`Safe and legal (humanitarian) routes` is new)
# `Immigration Status at end of year`: 3 values ("Expired","Valid leave to remain","Indefinite leave to remain")

### India immigr (as an example to see switches between visa types)
# initial and final leave type (`Initial leave type group` -> `Leave type group at end of year`)
xx_ind  <- migrant_journey_detailed_datasets_MJ_D01 %>%
  filter(grepl("India",Nationality) & !grepl("Safe",`Initial leave type group`) & 
           `Year of initial leave`<2020 & !grepl("Safe",`Leave type group at end of year`)) %>%
  group_by(`Year of initial leave`,Year,`Applicant type`,
           `Initial leave type group`,`Leave type group at end of year`) %>%
  summarise(Journeys=sum(Journeys)) %>%
  mutate(`Initial leave type group`=str_wrap(`Initial leave type group`, width=15),
         `Leave type group at end of year`=str_wrap(`Leave type group at end of year`,width=15)) 
# plot
xx_ind %>%
ggplot(aes(x=Year,y=Journeys/1e3,group=interaction(`Year of initial leave`,`Applicant type`),
           color=`Applicant type`)) + geom_line() + xlab("") + ylab("thousand") +
  facet_grid(`Initial leave type group`~`Leave type group at end of year`,scales = "free") +
  geom_rect(data=subset(xx_ind, `Initial leave type group`==`Leave type group at end of year`),
            aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf),fill=NA,color="black",show.legend=F,linewidth=1.8) +
  geom_rect(data=subset(xx_ind, grepl("Expired|Indefinite",`Leave type group at end of year`)),
            aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf),fill=NA,color="grey",show.legend=F,linewidth=2.5) +
  theme_bw() + standard_theme + theme(legend.position="top",axis.text.x=element_text(angle=90,vjust=1/2))
# save
ggsave(paste0(migr_j_output_path,"India_leave_type_group_initial_end.png"), width=44,height=22,units="cm")

# initial leave type group -> immigr status
migrant_journey_detailed_datasets_MJ_D01 %>%
  filter(grepl("India",Nationality) & !grepl("Safe",`Initial leave type group`)) %>%
  group_by(`Year of initial leave`,Year, # `Applicant type`,
           `Initial leave type group`,`Immigration Status at end of year`) %>%
  summarise(Journeys=sum(Journeys)) %>% 
  mutate(point_val=ifelse(Year<as.numeric(`Year of initial leave`)+2,Journeys,NA)) %>%
  filter(`Year of initial leave`<2020) %>%
ggplot(aes(x=Year,y=Journeys/1e3,group=interaction(`Year of initial leave`,`Immigration Status at end of year`),
             color=`Immigration Status at end of year`)) +
  geom_line() + geom_point(aes(y=point_val/1e3),alpha=1/2) +
  facet_wrap(~`Initial leave type group`,scales="free_y") + xlab("") + ylab("thousand") +
  theme_bw() + theme(legend.position="top",axis.text.x=element_text(angle=90,vjust=1/2))
# save
ggsave(paste0(migr_j_output_path,"India_initial_leave_type_group_immigr_status_end_year.png"),
       width=33,height=22,units="cm")

### European immigr in Migrant Journey ------
# types of values per column
bind_cols(col=colnames(migrant_journey_detailed_datasets_MJ_D01),
          value_types=unlist(lapply(colnames(migrant_journey_detailed_datasets_MJ_D01), 
              function(x) nrow(unique(migrant_journey_detailed_datasets_MJ_D01[,x])))))

cutoffval <- 500
migrant_journey_detailed_datasets_MJ_D01 %>% filter(grepl(paste0("Europe|EU"),Region)) %>%
  mutate(visa_cat_broad=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                                  grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                                  .default = `Initial leave type group`),
         year_issued=as.numeric(`Year of initial leave`),
         status_year_end=ifelse(`Immigration Status at end of year` %in% "Expired","Expired","Valid visa"),
         year=Year) %>%
  group_by(Region,Nationality,visa_cat_broad,year_issued,year,status_year_end) %>%
  summarise(value=sum(Journeys)) %>%
  filter(status_year_end %in% "Valid visa") %>%
  group_by(Nationality,year_issued,visa_cat_broad) %>%
  filter(value[year==year_issued] >= cutoffval & year_issued<=2020) %>% #  
  mutate(point_size=ifelse(year==year_issued,1/10,NA)) %>%
ggplot(aes(x=year,y=value,group=interaction(year_issued,visa_cat_broad),color=visa_cat_broad)) +
  facet_wrap(~Nationality) +
  geom_line(linewidth=1.02) + geom_point(aes(size=point_size),show.legend=F) + scale_size_continuous(limits=c(0,1)) +
  scale_y_log10() + xlab("") + theme_bw() + standard_theme
# SAVE
ggsave(paste0(migr_j_output_path,"migrant_journey2022_Eur_broad_visacat_min",cutoffval,".png"), 
       width=33,height=22,units="cm")

### migrant_journey_2022: 5 non-White ethn groups --------

migrant_journey_2022 <- migrant_journey_detailed_datasets_MJ_D01 %>% 
  filter(grepl("Sub-Saharan",Region) | 
           Nationality %in% c("Bangladesh","India","Pakistan","China")) %>%
  mutate(nationality=ifelse(grepl("Sub-Saharan",Region),"Sub_Saharan_Africa",Nationality))

# %>% filter(!grepl(paste0(c("Andorra","Cyprus","Iceland","Liechtenstein",
#                         "Monaco","Norway","San Marino","Switzerland"),collapse = "|"),Nationality))

# merge current status into valid/expired
df_visa_exp_2022 <- migrant_journey_2022 %>% 
  mutate(visa_cat_broad=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                                  grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                                  .default = `Initial leave type group`),
         year_issued=as.numeric(`Year of initial leave`),
         status_year_end=ifelse(`Immigration Status at end of year` %in% "Expired","Expired","Valid visa"),
         year=Year) %>%
  group_by(year,year_issued,nationality,visa_cat_broad,status_year_end) %>% 
  summarise(value=sum(Journeys)) %>% mutate(yr_from_issuance=year-year_issued) %>%
  filter(grepl("Valid",status_year_end) ) %>%
  group_by(year_issued,nationality,visa_cat_broad) %>%
  mutate(value_perc_init=value/value[yr_from_issuance==0],
         asympt_val=value_perc_init[year==max(year)],
         value_perc_scaled=(value_perc_init-asympt_val)/(1-asympt_val),
         diff_perc_scaled=lag(value_perc_scaled,order_by = year,n=1)-value_perc_scaled)


# plot # of NEW VISAs by year of issuance
scaling_f <- c(1,1e3)[1]; asyl_incl <- T
new_visas_df <- migrant_journey_2022 %>% 
  filter(`Year of initial leave`==Year) %>%
  mutate(visa_categ=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                              grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                              .default = `Initial leave type group`)) %>%
  filter(!grepl(ifelse(asyl_incl,"empty","Asyl"),visa_categ)) %>%
  group_by(`Year of initial leave`,nationality,visa_categ) %>% 
  summarise(value=sum(Journeys)) %>% 
  pivot_wider(names_from = visa_categ) %>%
  mutate(Total=Family+Study+Work) %>%
  pivot_longer(!c(`Year of initial leave`,nationality),names_to="visa_categ") 
p <- new_visas_df %>%
ggplot(aes(x=as.numeric(`Year of initial leave`),y=value/scaling_f,
           color=visa_categ,group=visa_categ)) + 
  geom_line(linewidth=0.7) + geom_point() +
  facet_wrap(~nationality,scales="free_y") +
  xlab("") + ylab(paste0(ifelse(scaling_f==1,"","thousand "),"individuals")) + labs(color="") +
  scale_color_manual(values=c("Total"="black","Family"="red","Asylum"="darkgrey",
                              "Work"="blue","Study"="darkgreen")) +
  theme_bw() + standard_theme + theme(legend.position="top") +
  guides(color=guide_legend(ncol=3))
if (scaling_f==1) { p <- p + scale_y_log10()} else { 
  p <- p + scale_y_continuous(limits=c(0,NA))}; p
# SAVE
ggsave(paste0(migr_j_output_path,"migrant_journey2022_broad_visacat_",
              ifelse(any(unique(p$data$visa_categ) %in% "Asylum"),"with_asylum",""),
              ifelse(scaling_f==1,"log","linear"),".png"), width=33,height=22,units="cm")

# cumulative new visas [2011-2021]
scaling_f <- c(1,1e3)[1]
asyl_incl <- T
p <- new_visas_df %>%
  arrange(nationality,visa_categ,`Year of initial leave`) %>%
  group_by(nationality,visa_categ) %>%
  mutate(cumul_value=cumsum(value)-ifelse(scaling_f==1,0,value[`Year of initial leave`==2011])) %>%
ggplot(aes(x=as.numeric(`Year of initial leave`),y=cumul_value/scaling_f,
             color=visa_categ,group=visa_categ)) + 
  geom_line(linewidth=0.7) + geom_point() +
  facet_wrap(~nationality,scales="free_y") +
  xlab("") + ylab(paste0(ifelse(scaling_f==1,"","thousand "),"individuals")) + labs(color="") +
  scale_color_manual(values=c("Total"="black","Family"="red","Asylum"="darkgrey",
                              "Work"="blue","Study"="darkgreen")) +
  theme_bw() + standard_theme + theme(legend.position="top") +
  guides(color=guide_legend(ncol=3))
if (scaling_f==1) { p <- p + scale_y_log10()} else { 
  p <- p + scale_y_continuous(limits=c(0,NA))}; p
# SAVE
ggsave(paste0(migr_j_output_path,"cumul_new_visas_broad_visacat_",
              ifelse(any(unique(p$data$visa_categ) %in% "Asylum"),"with_asylum_",""),
              ifelse(scaling_f==1,"log","linear"),".png"), width=33,height=22,units="cm")

# plot total visas issued 2011-2021 by AGE
left_join(immigr_flows_agedistrib %>% 
  group_by(Country,Visa,agegroup) %>% 
  summarise(prop=unique(age_share)) %>%
  mutate(Visa=gsub("Agg","",Visa)),
new_visas_df %>% 
  arrange(nationality,visa_categ,`Year of initial leave`) %>%
  filter(visa_categ %in% c("Family","Study","Work")) %>%
  rename(Visa=visa_categ,Country=nationality) %>%
  group_by(Country,Visa) %>%
  summarise(value_all_age=sum(value)) ) %>%
mutate(value=value_all_age*prop) %>%
ggplot(aes(x=agegroup,y=value/1e3)) + 
  facet_grid(Visa~Country,scales = "free_y") + 
  geom_bar(stat = "identity") + 
  xlab("") + ylab("thousand") +
  theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT valid visa time courses from their year of issuance
yr_colors <- colorRampPalette(c("blue","red"))(length(unique(migrant_journey_2022$Year)))
sel_x_var <- c("year","yr_from_issuance")[1]
sel_y_var <- c("value","value_perc_init","value_perc_scaled","diff_perc_scaled")[1]

last_issue_yr <- 2014
df_visa_exp_2022 %>% filter(year_issued<=last_issue_yr & !grepl("Asylum",visa_cat_broad)) %>% 
ggplot(aes(x=get(sel_x_var),y=get(sel_y_var),
             color=factor(year_issued),group=year_issued)) +
  facet_grid(visa_cat_broad~nationality,scales="free_y") + 
  geom_line(alpha=2/3) + geom_point(shape=21,alpha=1/3,size=1) +
  xlab(ifelse(grepl("year",sel_x_var),"",sel_x_var)) + 
  ylab(paste0("valid visas (",gsub("value_perc_|value","",sel_y_var),")")) + 
  scale_x_continuous(expand=expansion(0.02,0.01)) + labs(color="issued in") + # breaks=seq(2004,2020,2),
  scale_y_continuous(trans=ifelse(!grepl("value_perc",sel_y_var),'log10','identity')) +
  geom_hline(yintercept=ifelse(grepl("diff",sel_y_var),3/100,NA),linewidth=1/2) +
  scale_color_manual(values=yr_colors,breaks=show_every_nth(n=4)) + guides(color=guide_legend(ncol=4)) +
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave(paste0(migr_j_output_path,"valid_visas_SEP_",
              ifelse(grepl("year",sel_x_var),"cal_year","yr_from_issue"),
              gsub("value","",sel_y_var),".png"), width=36,height=22,units="cm")

# we need to define a cutoff for fitting the exponentials
# Definition below: Δ% for last 3 datapoints < 3% of (init_val-asymptote) 
# (-> this also means removing visas issued after 2018)
sel_x_var <- c("year","yr_from_issuance")[2]
sel_y_var <- c("value","value_perc_init","value_perc_scaled","diff_perc_scaled")[3]
df_visa_exp_2022 %>% arrange(nationality,visa_cat_broad,year_issued,year) %>%
  filter(!visa_cat_broad %in% "Asylum" & year_issued<2019) %>%
  group_by(year_issued,nationality,visa_cat_broad) %>%
  mutate(incl_crit=all(diff_perc_scaled[year>max(year)-3]<0.03)) %>%
  filter(incl_crit) %>% # mutate(value_perc_scaled=ifelse(value_perc_scaled==0,NA,value_perc_scaled)) %>%
ggplot(aes(x=get(sel_x_var),y=get(sel_y_var),
           color=factor(year_issued),group=year_issued)) +
  facet_grid(visa_cat_broad~nationality,scales="free_y") + 
  geom_line(alpha=2/3) + geom_point(shape=21,alpha=1/3,size=1) +
  xlab(ifelse(grepl("year",sel_x_var),"",sel_x_var)) + 
  ylab(paste0("valid visas (",gsub("value_perc_|value","",sel_y_var),")")) + 
  scale_x_continuous(expand=expansion(0.02,0.01)) + labs(color="issued in") + # breaks=seq(2004,2020,2),
  scale_y_continuous(trans=ifelse(!grepl("value_perc",sel_y_var),'log10','identity')) +
  # geom_hline(yintercept=ifelse(grepl("diff",sel_y_var),3/100,NA),linewidth=1/2) +
  scale_color_manual(values=yr_colors,breaks=show_every_nth(n=4)) + 
  guides(color=guide_legend(ncol=4)) +
  theme_bw() + standard_theme + theme(legend.position="top")
# 
# SAVE
ggsave(paste0(migr_j_output_path,"valid_visas_categ_yr_from_issue_filtered_",
              gsub("value","",sel_y_var),".png"), width=36,height=22,units="cm")

# FILTERED dataset: 
# relative change in valid visas as % of initial value
# has to be smaller than cutoff value in 3 last years
cutoff_pct <- 3/100; n_yr_cutoff <- 3
fitting_data_migr_jour_2022 <- df_visa_exp_2022 %>% 
  arrange(nationality,visa_cat_broad,year_issued,year) %>%
  filter(!visa_cat_broad %in% "Asylum") %>% #  & year_issued<2019
  group_by(year_issued,nationality,visa_cat_broad) %>%
  mutate(incl_crit=all(diff_perc_scaled[year>max(year)-n_yr_cutoff]<cutoff_pct)) %>%
  filter(incl_crit)

# LOOP to fit exponentials by country and visa type
plot_flag <- F; log_scale <- T
k_list <- 0; list_paramest_errors <- list()
for (k_cntr in unique(fitting_data_migr_jour_2022$nationality) ) {
  for (k_visa in unique(fitting_data_migr_jour_2022$visa_cat_broad)) {

    k_list <- k_list+1
    message(paste0(k_list,": ",k_cntr,", ",k_visa))

abs_val_data <- fitting_data_migr_jour_2022 %>% 
  select(!c(asympt_val,status_year_end,incl_crit,diff_perc_scaled,value_perc_scaled)) %>%
  filter(grepl(k_cntr,nationality) & grepl(k_visa,visa_cat_broad)) %>%
  group_by(year_issued) %>%
  mutate(value_bsl_subtr=value-value[year==max(year)])
# timeframe
max_issue_yr <- max(abs_val_data$year_issued)
max_data_year <- max(abs_val_data$year)
min_yr <- min(abs_val_data$year)

# with SSasymp
nls_sep_yr_fits <- lapply(unique(abs_val_data$year_issued), function(x)
                       nls(value ~ SSasymp(yr_from_issuance, yf, y0, log_alpha), 
                    data = abs_val_data %>% filter(year_issued %in%  x) )$m$getPars()) 
# fit all together
joint_exp <- tryCatch({
  exp(nls(value_bsl_subtr ~ SSasymp(yr_from_issuance, yf, y0, log_alpha), 
                             data=abs_val_data)$m$getAllPars()["log_alpha"])   },
  error = function(e) { # return( c(exp(nls_fit_alltogether)) )
    message("joint fit failed"); 
    return(NA)   })

yr_range <- unique(abs_val_data$year_issued)
# simulate with fitted parameters
nls_sep_yr_pred <- lapply(1:length(nls_sep_yr_fits), function(x) 
  data.frame(year_issued=unique(abs_val_data$year_issued)[x],
      yr_from_issuance=0:(max(abs_val_data$year)-unique(abs_val_data$year_issued)[x]),
      value_bsl_subtr=(abs_val_data %>% 
                         filter(yr_from_issuance==0 & year_issued==yr_range[x]))$value_bsl_subtr*exp(
        # (abs_val_data %>% filter(yr_from_issuance==0 & year_issued==x))$value_bsl_subtr
        # (nls_sep_yr_fits[[x]][["y0"]] - nls_sep_yr_fits[[x]][["yf"]])
      -exp(nls_sep_yr_fits[[x]][["log_alpha"]])*(
      0:(max(abs_val_data$year)-unique(abs_val_data$year_issued)[x])))) ) %>%
  bind_rows() %>% mutate(nationality=k_cntr,visa_cat_broad=k_visa,fit_type="sep_yr_fits")
# predict from MEAN OF separate exponents
# use the mean of exponents
exp_list <- exp(unlist((lapply(nls_sep_yr_fits, function(x) as.list(x)$log_alpha))))
nls_mean_sepfitexps_pred <- lapply(yr_range, function(x) 
  data.frame(year_issued=x,yr_from_issuance=0:(max_data_year-x),value_bsl_subtr=
   (abs_val_data %>% filter(yr_from_issuance==0 & year_issued==x))$value_bsl_subtr*exp(
     -mean(exp_list)*(0:(max_data_year-x)))) ) %>% bind_rows() %>%
  mutate(nationality=k_cntr,visa_cat_broad=k_visa,fit_type="mean-of-exps")
# use exponent of joint fit
if (!is.na(joint_exp)) {
nls_joint_fit_pred <- lapply(yr_range, function(x) 
  data.frame(year_issued=x, yr_from_issuance=0:(max_data_year-x),value_bsl_subtr=
   (abs_val_data %>% filter(yr_from_issuance==0 & year_issued==x))$value_bsl_subtr*exp(
     -joint_exp*(0:(max_data_year-x))))) %>% 
  bind_rows() %>% mutate(nationality=k_cntr,visa_cat_broad=k_visa,fit_type="joint fit") } else {
    nls_joint_fit_pred <- NA
  }

# fitting errors (MSE)
suppressMessages(
list_errors <- list(
"sep_yr_fit_errors"=left_join(abs_val_data,nls_sep_yr_pred %>% 
                                 rename(pred_val=value_bsl_subtr)) %>%
  mutate(sq_error=(value_bsl_subtr-pred_val)^2) %>%
  group_by(year_issued) %>% summarise(RMSE_sep_yr=sqrt(mean(sq_error))),
"mean_exp_fit_errors"=left_join(abs_val_data,nls_mean_sepfitexps_pred %>% 
                                   rename(pred_val=value_bsl_subtr)) %>%
  mutate(sq_error=(value_bsl_subtr-pred_val)^2) %>%
  group_by(year_issued) %>% summarise(RMSE_mean_exp=sqrt(mean(sq_error))),
"joint_fit_errors"=NA)
)

if (!is.na(joint_exp)) {
  list_errors$joint_fit_errors <- left_join(
    abs_val_data, nls_joint_fit_pred %>% rename(pred_val=value_bsl_subtr)) %>%
    mutate(sq_error=(value_bsl_subtr-pred_val)^2) %>%
    group_by(year_issued) %>% summarise(RMSE_joint_fit=sqrt(mean(sq_error)))
  list_errors_joint_fit_errors_RMSE_joint_fit <- list_errors$joint_fit_errors$RMSE_joint_fit
} else {list_errors_joint_fit_errors_RMSE_joint_fit <- NA}

# collect all
list_paramest_errors[[k_list]] <- left_join(
  left_join( nls_sep_yr_fits %>% bind_rows() %>% 
      mutate(year_issued=unique(abs_val_data$year_issued),
           nationality=k_cntr,
           visa_cat_broad=k_visa,
           alpha_sep_yr=exp(log_alpha)) %>% select(!log_alpha),
    list_errors$sep_yr_fit_errors),
    list_errors$mean_exp_fit_errors) %>%
  mutate(RMSE_joint_fit=list_errors_joint_fit_errors_RMSE_joint_fit,
         alpha_joint_fit=joint_exp)

# PLOTTING
if (plot_flag) {
  
  df_text <- left_join(list_paramest_errors[[k_list]], abs_val_data %>% 
    select(year_issued,value_bsl_subtr,yr_from_issuance) %>% 
    mutate(max_yr_from_issuance=max(yr_from_issuance),max_value_bsl_subtr=max(value_bsl_subtr)) %>% 
    select(!c(value_bsl_subtr,yr_from_issuance)) %>% unique() %>% 
      rename(yr_from_issuance=max_yr_from_issuance,value_bsl_subtr=max_value_bsl_subtr) )
  
  p <- abs_val_data %>% filter(value_bsl_subtr>1) %>%
    ggplot(aes(x=yr_from_issuance,y=value_bsl_subtr)) + facet_wrap(~year_issued,scales="free") + # _x
    geom_point(alpha=1/2,size=2) +
    geom_line(data = nls_sep_yr_pred,aes(color="separate fits")) + # exponents from separate fits 
    geom_line(data = nls_mean_sepfitexps_pred,aes(color="mean of exponents")) + # scale_y_log10() +
    scale_color_manual(values=c("separate fits"="red",
                                "mean of exponents"="blue","joint fit"="black"),name="") +
    geom_text(data=df_text,aes(x=0.8*yr_from_issuance,y=ifelse(log_scale,0.4,0.8)*value_bsl_subtr,
                  label=paste0("sep:",round(RMSE_sep_yr),"\n","mean:",
                               round(RMSE_mean_exp),"\n","joint:",round(RMSE_joint_fit)))) +
    ggtitle(paste0(k_cntr," ",k_visa," visas, exp. fit w/ SSasymp")) + theme_bw() + standard_theme
  if (!is.na(joint_exp)) {
    p <- p + geom_line(data = nls_joint_fit_pred %>% data.frame(),aes(color="joint fit"))
  }
  if (log_scale) {  p <- p+scale_y_log10()}
  p
  # SAVE
  ggsave(paste0(migr_j_output_path,"fits/",ifelse(log_scale,"logscale","linscale"),"/",
                k_cntr,"_",k_visa,"",".png"), width=35,height=25,units="cm")
}

  } # visa loop
} # country loop

# starting values by yr of issue
start_vals <- fitting_data_migr_jour_2022 %>% 
  group_by(nationality,visa_cat_broad,year_issued) %>%
  mutate(value_bsl_subtr=value-value[yr_from_issuance==max(yr_from_issuance)]) %>%
  filter(yr_from_issuance==0) %>% summarise(value_bsl_subtr)

# save estimates of exponents
df_migr_j_paramest_errors <- left_join(
  left_join(
  list_paramest_errors %>% bind_rows() %>% 
    group_by(nationality,visa_cat_broad) %>% mutate(alpha_mean_exp=mean(alpha_sep_yr)) %>%
    select(c(year_issued,nationality,visa_cat_broad,
           alpha_sep_yr,alpha_joint_fit,alpha_mean_exp)) %>% # ,contains("RMSE")
    pivot_longer(contains("alpha"),values_to = "param_estim") %>% 
    mutate(name=gsub("alpha_","",name)),
  list_paramest_errors %>% bind_rows() %>% 
    group_by(nationality,visa_cat_broad) %>% 
    select(c(year_issued,nationality,visa_cat_broad,contains("RMSE"))) %>%
    pivot_longer(contains("RMSE"),values_to = "error_value") %>%
    mutate(name=gsub("RMSE_","",name))  ),
start_vals)

# SAVE
write_csv(df_migr_j_paramest_errors,
          file = paste0(migr_j_output_path,"fits/coeffs_errors_by_cntr_visacat.csv"))

# plot variation in exponents
df_migr_j_paramest_errors %>%
ggplot(aes(x=year_issued,y=param_estim,color=name)) + 
  geom_line(linewidth=0.8) + geom_point(aes(size=ifelse(grepl("sep",name),1.2,NA)),show.legend = F) +
  facet_grid(visa_cat_broad~nationality,scales = "free") + 
  scale_size_continuous(range = c(0,2)) + labs(color="FIT TYPE") + # scale_y_log10() +
  xlab("visa issued") + ylab(expression("exponent (year"^"-1"~plain(")"))) + 
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave(paste0(migr_j_output_path,"fits/","exponents_by_cntr_visacateg.png"), 
       width=35,height=25,units="cm")

# plot errors
df_migr_j_paramest_errors %>%
ggplot(aes(x=year_issued,y=error_value,color=name)) + 
  geom_line(linewidth=1.1) + geom_point() +
  geom_line(data=start_vals,aes(y=value_bsl_subtr),color="grey") +
  facet_grid(visa_cat_broad~nationality,scales="free_x") +
  xlab("visa issued") + ylab("RMSE") + labs(color="FIT TYPE") + scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave(paste0(migr_j_output_path,"fits/RMSE_by_cntr_visacateg.png"), width=35,height=25,units="cm")

# calculate weighted averages
joint_estimates_cntr_visacat <- df_migr_j_paramest_errors %>%
  filter(!name %in% "mean_exp") %>%
  group_by(nationality,visa_cat_broad,name) %>%
  mutate(weight=value_bsl_subtr/sum(value_bsl_subtr),n_yr=n()) %>%
  group_by(nationality,visa_cat_broad,name) %>%
  summarise(param_estim=sum(param_estim*weight),
            tot_visa_iss=sum(value_bsl_subtr),n_yr=unique(n_yr))
# SAVE
write_csv(joint_estimates_cntr_visacat,
          paste0(migr_j_output_path,"fits/joint_estimates_cntr_visacat.csv"))

# PLOT
joint_estimates_cntr_visacat %>%
  ggplot(aes(x=visa_cat_broad,y=param_estim,fill=name,group=name,color=name)) + 
  geom_bar(stat="identity",position = "dodge",color="black") +
  # geom_point(position = position_dodge(width = 0.5),size=4) + 
  geom_text(data=joint_estimates_cntr_visacat %>% filter(grepl("sep",name)),
            aes(y=0.1+param_estim,label=paste0(round(tot_visa_iss/1e3),"k (",n_yr,"yr)")),
            size=6,color="black") +
  facet_wrap(~nationality) +
  xlab("") + ylab(expression("emigr. coefficient (year"^"-1"~plain(")"))) +
  scale_y_continuous(expand = expansion(0.04,0)) + 
  labs(fill="FIT TYPE") + theme_bw() + standard_theme + theme(axis.text.x=element_text(angle=0))
# save
ggsave(paste0(migr_j_output_path,"fits/coeffs_agg_by_cntr_visa_cat_broad.png"),
       width=36,height=24,units="cm")

# weighted average merging visa categs
joint_estimates_cntr_visacat %>%
  group_by(nationality,name) %>% 
  mutate(weight=(tot_visa_iss/n_yr)/sum((tot_visa_iss/n_yr))) %>%
  summarise(emigr_coeff_per_yr=sum(param_estim*weight))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### birth rates --------------

births_2011_2060_L_6c <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("birth",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="births_2011-2060_L_6c.csv")

# aggreg by sex
births_2011_2060_L_6c %>% 
  group_by(Year,Ethnicity) %>% summarise(value=sum(Value))

k_var=1; var_list=c("value","perc_pop"); sel_var=var_list[k_var]
births_2011_2060_L_6c %>% 
  group_by(Year,Ethnicity) %>% summarise(value=sum(Value)) %>%
  group_by(Year) %>% mutate(perc_pop=value/sum(value)) %>%
  filter(Year<=2035) %>%
ggplot(aes(x=Year,y=get(sel_var)*ifelse(grepl("perc",sel_var),100,1/1e3))) + # ,fill=Ethnicity
  # geom_bar(stat="identity",linewidth=1/4) + 
  # geom_point(data=data.frame(unique(births_2011_2060_L_6c$Ethnicity),Year=2011,value=35e3),color="NA") +
  geom_line(linewidth=1.1) + geom_point(shape=21) +
  facet_wrap(~Ethnicity,scales="free_y") + # color="black",
  scale_x_continuous(expand=expansion(0.02,0),breaks=c(2011,2015+(0:5)*5)) + 
  # scale_y_continuous(expand=expansion(mult = c(0,0.08))) +
  xlab("") + ylab(ifelse(grepl("perc",sel_var),"% popul.","thousand ppl")) +
  theme_bw() + standard_theme
## save
ggsave(paste0(IBM_filepath,"births_2011_2060_faceted.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### UK-born emigration rates (+ non-UK-born white ppl) --------------

EmmRates_2011_2060_L_6c <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("EmmRates_2011",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="EmmRates_2011-2060_L_6c.txt")

# plot emigr rates by age (yrly resolution)
EmmRates_2011_2060_L_6c %>%
  mutate(Sex=ifelse(Sex==0,"male","female"),
         ROB=ifelse(ROB==0,(data_col_dict %>% filter(name %in% "ROB" & num_value==0))$meaning,
                           (data_col_dict %>% filter(name %in% "ROB" & num_value==1))$meaning)) %>%
  filter( Age>=65 & Value>0 & Year %in% c(2011,2040,2055) &
            !(ROB %in% "Non-UK" & !Ethnicity %in% "White")) %>% # 
  mutate(ethn_ROB=paste0(Ethnicity," (",ROB,"-born)")) %>%
ggplot(aes(x=Age,y=Value,group=interaction(Year,Sex),color=factor(Year))) + 
  geom_line() + geom_point(shape=21) + facet_wrap(~ethn_ROB) + 
  scale_y_log10() + labs(color="") + ylab("per cap. emigr. rate") +
  theme_bw() + standard_theme
## save
ggsave(paste0(IBM_filepath,"EmmRates_2011_2060_L_6c_nonUKborn.png"),
       width=40,height=22,units="cm")
# very high emigr rates for 72-90yr?!? this is some artefact from EthPop probably

# age distrib 2011
age_weights_2011 <- starting_pop_2011_L_6c %>%
  group_by(Ethnicity,Age,ROB) %>% 
  summarise(Value=sum(Value)) %>% group_by(Ethnicity,ROB) %>%
  mutate(perc=Value/sum(Value),
         ROB=ifelse(ROB==0,(data_col_dict %>% filter(name %in% "ROB" & num_value==0))$meaning,
                    (data_col_dict %>% filter(name %in% "ROB" & num_value==1))$meaning))
# plot distribs
age_weights_2011 %>%
ggplot(aes(x=Age,y=perc,color=ROB)) + 
  geom_line() + facet_wrap(~Ethnicity) + # ROB
  theme_bw() + standard_theme

sel_ethn_group <- "India"
source("fcns/load_ONS_data.R")

baseline_emigr_aggr <- left_join(
  EmmRates_2011_2060_L_6c %>% # filter(Year==2011) %>%
            mutate(ROB=ifelse(ROB==0,
                        (data_col_dict %>% filter(name %in% "ROB" & num_value==0))$meaning,
                        (data_col_dict %>% filter(name %in% "ROB" & num_value==1))$meaning)) %>%
            group_by(Year,Ethnicity,ROB,Age) %>% summarise(Value=mean(Value)),
  age_weights_2011 %>% rename(pop=Value) %>% select(!perc), by=c("Ethnicity","Age","ROB")) %>%
      mutate(age_grp = cut(Age,breaks=c(0,age_cutpoints,120),right=F),
             value_trunc=ifelse(Age<73 | ROB %in% "Non-UK",Value,NA)) %>%
      group_by(Ethnicity,ROB,age_grp,Year) %>%
      summarise(value=sum(Value*pop/sum(pop)),
                value_trunc=sum(value_trunc*pop/sum(pop),na.rm = T)) %>%
      mutate(value_trunc=ifelse(value_trunc==0,NA,value_trunc))
# SAVE
write_csv(baseline_emigr_aggr,paste0(IBM_filepath,"baseline_emigr_aggr.csv"))

# PLOT
sel_var <- c("value","value_trunc")[1]
baseline_emigr_aggr %>%
  # filter(ROB %in% "UK" | Ethnicity %in% "White") %>%
ggplot(aes(x=Year,y=get(sel_var)*100,color=age_grp)) + 
  geom_line(linewidth=1.1) + facet_grid(ROB~Ethnicity,scales="free_y") +
  xlab("") + ylab("% emigrating per year") + scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave(paste0(IBM_filepath,"emigr_2011_2060_ROB_ethn_agegroups_",sel_var,".png"), 
       width=40,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### mortality data --------------

mort_2011_2060_L_6c_Ext <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("mort_",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="mort_2011_2060_L_6c_Ext.csv")

# aggregate mortality
mort_percap_rate_2011 <- left_join(
        mort_2011_2060_L_6c_Ext %>% filter(Year==2011 & Age<101), 
        starting_pop_2011_L_6c %>% rename(pop_size=Value)) %>% 
  mutate(age_grp=cut(Age,breaks=c(0,age_cutpoints,121),right=F)) %>%
  group_by(age_grp,Ethnicity,ROB) %>% mutate(prop_tot_pop=pop_size/sum(pop_size)) %>%
  group_by(age_grp,Ethnicity,ROB) %>% summarise(value=sum(Value*prop_tot_pop)) %>%
  rowwise() %>% mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & 
                                   data_col_dict$num_value==ROB])

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ONS 2011/2021 comparison --------------

ons_2011_total_pops <- left_join(
  starting_pop_2011_L_6c %>% group_by(Ethnicity,ROB) %>%
    summarise(value=sum(Value)) %>% mutate(Ethnicity=gsub("_","-",Ethnicity)),
  data_col_dict %>% filter(name %in% "ROB") %>% 
    select(num_value,meaning) %>% rename(ROB=num_value)) 

# compare to 2021
ons_2021_total_pops <- ons_2021_ethn_age_ROB %>% 
  group_by(Ethnicity,ROB) %>% summarise(value=sum(Observation)) %>%
  mutate(ROB=ifelse(grepl("foreign",ROB),"Non-UK","UK"))

# plot
bind_rows(
  ons_2011_total_pops %>% select(!ROB) %>% rename(ROB=meaning) %>% mutate(year=2011),
  ons_2021_total_pops %>% mutate(year=2021)  ) %>%
  ggplot(aes(x=value/1e6,y=ROB,fill=factor(year),color=factor(year))) + # ifelse(ROB==0,-1,1)*
  geom_bar(aes(x=value/1e6,y=ROB,fill=factor(year),color=factor(year)),
           stat="identity",position="dodge",color="black",linewidth=1/8,width=0.9) + 
  # geom_point(size=7,position=position_dodge2(width=3/4)) + # 
  facet_wrap(~Ethnicity,scales = "free_x") + 
  geom_text(aes(x=1.12*value/1e6,label=round(value/1e6,2)),
            position=position_dodge2(width=3/4),color="black",size=6) + # geom_hline(yintercept=(3/2)) +
  ylab("") + xlab("million ppl") + labs(fill="") + # scale_x_log10(expand=expansion(0.01,0.06)) +
  scale_x_continuous(expand = expansion(mult=c(0,0.12))) + theme_bw() + standard_theme + 
  theme(axis.text.x=element_text(size=15),axis.text.y=element_text(size=18), # coord_cartesian(clip = "off") +
        axis.title.x=element_text(size=19),legend.text=element_text(size=17),
        strip.text=element_text(size=18))
# save
ggsave(paste0(IBM_filepath,"ons_2011_2021_aggreg_BAR.png"), 
       width=40,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### 
# previous (2021) version of Migrant Journey data in 
# "data/demogr_migration_data/IBM/V1/migrant_journey_updatedSep21.csv"
#
# migrant_journey_updatedSep21 <- read_csv(
# "data/demogr_migration_data/IBM/V1/migrant_journey_updatedSep21.csv")
# unique(migrant_journey_updatedSep21$nationality)
# # summary of all columns
# l <- lapply(1:(ncol(migrant_journey_updatedSep21)-1), 
#             function(x) data.frame(table(migrant_journey_updatedSep21[,x])) )
# bind_rows(lapply(l, function(x) 
#   data.frame(varname=colnames(x)[1],x %>% rename(categ=!!sym(colnames(x)[1])) ) ))
# 
# var_list <- c("value","value_perc_init")
# df_visa_valid <- migrant_journey_updatedSep21 %>%
#   group_by(year,nationality,year_issued,status_year_end) %>%
#   summarise(value=sum(value)) %>% 
#   mutate(value=ifelse(grepl("Expire",status_year_end),-1,1)*value,
#          yr_from_issuance=year-year_issued) %>%
#   filter(value>=ifelse(only_valid_visa,0,-Inf)) %>%
#   group_by(year_issued,nationality) %>%
#   mutate(value_perc_init=value/value[yr_from_issuance==0]) 
# 
# 
# # curves starting from same relative year (ie. year of issuance, yr=0)
# sel_x_var <- c("year","yr_from_issuance")[1]
# sel_y_var <- c("value","value_perc_init")[1]
# yr_colors <- colorRampPalette(c("blue","red"))(length(unique(migrant_journey_updatedSep21$year)))
# df_visa_valid %>%
# ggplot(aes(x=get(sel_x_var),y=get(sel_y_var)*ifelse(sel_y_var %in% "value",1/1e3,1e2),
#              color=factor(year_issued),group=interaction(year_issued,status_year_end))) +
#   facet_wrap(~nationality,scales="free_y") + 
#   geom_line() + 
#   geom_point(data=df_visa_valid %>% filter(year==min(year)),show.legend=F) +
#   xlab("years since issuance") + 
#   ylab(paste0("visas", ifelse(sel_y_var %in% "value"," (1000s)"," (% initial)"))) + 
#   labs(color="issued in") + guides(color=guide_legend(ncol=4)) + 
#   scale_color_manual(values=yr_colors,breaks = show_every_nth(n=3) ) +
#   theme_bw() + standard_theme + theme(legend.position="top")
# # SAVE

# ggsave(paste0(migr_j_output_path,"valid_visas_merged_",
#               ifelse(grepl("year",sel_x_var),"cal_year","yr_from_iss"),
#               ifelse(grepl("perc",sel_y_var),"_perc",""),".png"), 
#        width=33,height=22,units="cm")
# 
# # separate by visa types
# df_visa_exp_3_categs <- migrant_journey_updatedSep21 %>%
#   filter(!status_year_end %in% "Expired") %>%
#   mutate(yr_from_issuance=year-year_issued, 
#          visa_cat_broad=ifelse(grepl("joining",visa_cat_broad),"Family",visa_cat_broad)) %>%
#   group_by(year_issued,nationality,visa_cat_broad,yr_from_issuance,year) %>%
#   summarise(value=sum(value)) %>%
#   group_by(year_issued,nationality,visa_cat_broad) %>%
#   mutate(value_perc_init=value/value[yr_from_issuance==0],
#          asympt_val=value_perc_init[year==max(year)],
#          value_perc_scaled=(value_perc_init-asympt_val)/(1-asympt_val),
#          value_perc_scaled=ifelse(year_issued>2014,NA,value_perc_scaled))
# 
# # PLOT
# sel_x_var <- c("year","yr_from_issuance")[2]
# sel_y_var <- c("value","value_perc_init","value_perc_scaled")[3]
# df_visa_exp_3_categs %>% filter(year_issued<2015) %>%
# ggplot(aes(x=get(sel_x_var),y=get(sel_y_var),
#            color=factor(year_issued),group=year_issued)) +
#   facet_grid(visa_cat_broad~nationality,scales="free_y") + 
#   geom_line(alpha=2/3) + 
#   geom_point(data=df_visa_exp_3_categs %>% filter(year==min(year) & year_issued<2018),show.legend=F) +
#   xlab(ifelse(grepl("year",sel_x_var),"",sel_x_var)) + 
#   ylab(paste0("valid visas (",gsub("value_perc_|value","",sel_y_var),")")) + 
#   scale_x_continuous(expand=expansion(0.02,0.01)) + labs(color="issued in") + # breaks=seq(2004,2020,2),
#   scale_y_continuous(trans=ifelse(!grepl("perc",sel_y_var),'log10','identity')) +
#   scale_color_manual(values=yr_colors,breaks=show_every_nth(n=3)) + guides(color=guide_legend(ncol=4)) +
#   theme_bw() + standard_theme + theme(legend.position="top")
# # SAVE
# ggsave(paste0(migr_j_output_path,"valid_visas_SEP_",
#     ifelse(grepl("year",sel_x_var),"cal_year","yr_from_iss"),
#           gsub("value","",sel_y_var),".png"),width=33,height=22,units="cm")
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Migration journey old fits
#
# fitting with lm()
# error is multiplicative, so we log-transform and do a linear fit (with 0 intercept)
# I now use ssAsymp instead that has built in parameters for asymptote etc
# lm_fit_visa_coeffs <- lapply( 
#   unique(fitting_data_migr_jour_2022$nationality), function(n_cnt) 
#          lapply( unique(fitting_data_migr_jour_2022$visa_cat_broad), function(n_visa)
#          unlist(lm(data = fitting_data_migr_jour_2022 %>% 
#               filter(grepl(n_cnt,nationality) & grepl(n_visa,visa_cat_broad)) %>%
#               mutate(value_perc_scaled=ifelse(value_perc_scaled==0,NA,value_perc_scaled)),
#             log(value_perc_scaled) ~ 0 + yr_from_issuance,na.action=na.omit)$coefficients)  ) )
# names(lm_fit_visa_coeffs) <- unique(fitting_data_migr_jour_2022$nationality)
# for (k_n in unique(fitting_data_migr_jour_2022$nationality)) {
#    names(lm_fit_visa_coeffs[[k_n]]) <- unique(fitting_data_migr_jour_2022$visa_cat_broad) }; rm(k_n)

# generate curves from lm fitting
# n_yr <- 17
# emigr_fit_curves <- lapply( unique(fitting_data_migr_jour_2022$nationality), function(n_cnt) 
#                       lapply( unique(fitting_data_migr_jour_2022$visa_cat_broad), function(n_visa)
#     data.frame(nationality=n_cnt,visa_cat_broad=n_visa,yr_from_issuance=0:n_yr,
#        value_perc_scaled=exp(lm_fit_visa_coeffs[[n_cnt]][[n_visa]]*(0:n_yr)))  )  ) %>% bind_rows()
# 
# # plot data vs fits
# fitting_data_migr_jour_2022 %>% 
#   filter(value_perc_scaled>0) %>%
# ggplot(aes(x=yr_from_issuance,y=value_perc_scaled,color=year_issued,group=year_issued)) + 
#   geom_point() + geom_line(linewidth=1/3) + facet_grid(visa_cat_broad~nationality,scales="free_y") + 
#   geom_line(data=emigr_fit_curves %>% mutate(year_issued=2020),linewidth=1.2,color="red") +
#   scale_y_log10() + theme_bw() + standard_theme
# # SAVE
# ggsave(paste0(migr_j_output_path,"valid_visas_exp_fits.png"),
#        width=40,height=22,units="cm")
