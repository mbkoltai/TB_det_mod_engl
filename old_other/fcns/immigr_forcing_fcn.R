# proportion of short vs long term migrants
EmmSurvModelParams_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("EmmSurv",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="EmmSurvModelParams_3v6c_ForIBM.csv")

# proportion of long-term immigrants
prop_imm_LT_EntryYear <- EmmSurvModelParams_3v6c_ForIBM %>% 
  mutate(Country=gsub("_","-",Country)) %>%
  filter(Country %in% sel_ethn_group) %>%
  group_by(EntryYear,Visa) %>% mutate(bad_fit=any(Value==(-1))) %>% filter(!bad_fit) %>%
  group_by(EntryYear,Visa) %>% 
  summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],longterm_imm=p*I0) %>%
  group_by(EntryYear) %>% summarise(prop_imm_LT=sum(longterm_imm)/sum(I0))
# list with all proportions
prop_uk_nonukborn_LT_ST_ons2011 <- list(
  ukborn=prop_ukborn_ons2011, 
    nonukborn_LT=rep(NA,length(prop_ukborn_ons2011)), 
  # (1-prop_ukborn_ons2011)*mean((prop_imm_LT_EntryYear %>% filter(EntryYear<=2011))$prop_imm_LT),
    nonukborn_ST=rep(NA,length(prop_ukborn_ons2011)) 
  # 1-prop_ukborn_ons2011 # (1-prop_ukborn_ons2011)*(1-mean(
  # (prop_imm_LT_EntryYear %>% filter(EntryYear<=2011))$prop_imm_LT))
  )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# immigration-emigration flows for non-UK-born with age distribution

# `EmmSurvModelParams_3v6c_ForIBM` does not have age distrib,
# so we need to combine it with `JointAgeSexDistr_3v6c_ForIBM`

if (file.exists(file = "data/demogr_migration_data/immigr_flows_agedistrib.csv")) {
  
  immigr_flows_agedistrib <- read_csv("data/demogr_migration_data/immigr_flows_agedistrib.csv",
                                      show_col_types = F)
  
  message("load immigration age distibutions")
} else {
  immigr_flows_agedistrib <- fcn_immigr_age_distrib(
    source_name="JointAgeSexDistr_3v6c_ForIBM",urllist=url_list,
    folderpath="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
    plot_flag=T,ons_dataframe=ons_2011_ethn_age_ROB)
} # note: the I0 column is the sum for ALL AGE groups for given visa type (in that year), 
# *not* just for the given subcateg

immigr_flows_agedistrib <- immigr_flows_agedistrib %>% 
  mutate(Country=gsub("_","-",Country))

# we need 3 forcing functions: 
# one per visa type, because this is changing y-o-y
# (age distrib for GIVEN VISA TYPE is not changing per year!)
age_distrib_visatype <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(agegroup,Visa) %>% 
  summarise(age_share=unique(age_share)) %>%
  pivot_wider(names_from=Visa,values_from=age_share) # check: colSums(age_distrib_visatype[,2:4])
# time series of p values per Visa Type
imm_LT_Visa_EntryYear <- immigr_flows_agedistrib %>% 
  filter(Country %in% sel_ethn_group) %>%
  group_by(Visa,EntryYear) %>% 
  summarise(p=unique(p),total=unique(I0)) %>%
  group_by(Visa) %>% 
  mutate(p_synth=na.locf(na.approx(p, na.rm=FALSE)))

# total inflow
fcn_interp_immigr_num_visa <- lapply(unique(imm_LT_Visa_EntryYear$Visa), 
            function(x) approxfun(
              x=imm_LT_Visa_EntryYear$EntryYear[imm_LT_Visa_EntryYear$Visa %in% x],
              y=imm_LT_Visa_EntryYear$total[imm_LT_Visa_EntryYear$Visa %in% x], rule=2) )
names(fcn_interp_immigr_num_visa) <- unique(imm_LT_Visa_EntryYear$Visa)

# prob of longterm stay
fcn_interp_immigr_p_LT_visa <- lapply(unique(imm_LT_Visa_EntryYear$Visa), 
                  function(x) approxfun(
                    x=imm_LT_Visa_EntryYear$EntryYear[imm_LT_Visa_EntryYear$Visa %in% x],
                    y=imm_LT_Visa_EntryYear$p_synth[imm_LT_Visa_EntryYear$Visa %in% x], rule=2 ))
names(fcn_interp_immigr_p_LT_visa) <- unique(imm_LT_Visa_EntryYear$Visa)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# re-immigration
# this is UK-born people coming back and non-uk-born whites arriving

reimmigr_rate_per_yr <- left_join(
  fcn_readin_or_downloadgithub(
    url_path=url_list[grepl("immigs_",url_list)],
    folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
    filename="immigs_2011_2060_L_6c.csv"), 
  starting_pop_2011_L_6c %>% rename(pop_size=Value)   ) %>% 
  mutate(agegroup=cut(Age,breaks=c(0,age_cutpoints,121),right=F),
         agegroup=unique(ons_2021_ethn_age_ROB$agegroup)[as.numeric(agegroup)]) %>%
  group_by(Year,agegroup,Ethnicity,ROB) %>% summarise(value=sum(Value)) %>%
  rowwise() %>% 
  mutate(ROB=data_col_dict$meaning[data_col_dict$name %in% "ROB" & data_col_dict$num_value==ROB],
         Ethnicity=gsub("_","-",Ethnicity))

reimm_plot_flag <- F
if (reimm_plot_flag) {
reimmigr_rate_per_yr %>% filter(Year<2020) %>%
  # filter(Ethnicity %in% "White" | ROB %in% "foreign-born")
ggplot(aes(x=Year,y=value/1e3,group=agegroup,color=agegroup)) + geom_line(linewidth=1) + 
  facet_grid(ROB~Ethnicity,scales="free_y") + 
  scale_x_continuous(breaks=seq.default(2011,2020,by = 2)) + 
  ylab("thousand ppl") + # scale_y_log10(breaks=c(0.1,1,2,5,10,20,50,100)) + 
  theme_bw() + standard_theme + theme(legend.position="top")
# SAVE
ggsave("output/demogr_migration_data_plots/IBM/immigs_2011_2060_L_6c.png",
       width=44,height=22,units="cm")
}

# age distribution does not change, so we only need the total number 
# in the forcing function
# age distr.
reimm_age_distrib <- lapply(c("UK","foreign"), function(x)
  (reimmigr_rate_per_yr %>%
  filter(Year<2020 & (Ethnicity %in% "White" | grepl("UK",ROB))) %>%
  filter(Ethnicity %in% sel_ethn_group & grepl(x,ROB)) %>%
  group_by(Year,Ethnicity,ROB) %>%
  mutate(prop=value/sum(value)) %>%
  group_by(Ethnicity,ROB,agegroup) %>%
  summarise(prop=mean(prop)))$prop )
names(reimm_age_distrib) <- c("UKborn","foreignborn")
if (length(reimm_age_distrib$foreignborn)==0) {reimm_age_distrib$foreignborn <- rep(0,n_age)}

# forcing function with annual totals
fcn_reimmigr_per_yr <- list()
fcn_reimmigr_per_yr$UKborn <- approxfun(x=2011:2019,
                      y=(reimmigr_rate_per_yr %>%
                        filter(Year<2020 & Ethnicity %in% sel_ethn_group & grepl("UK",ROB)) %>%
                        group_by(Year,Ethnicity,ROB) %>% summarise(value=sum(value)))$value, rule=2)
if (sel_ethn_group %in% "White") {
  fcn_reimmigr_per_yr$foreignborn <- approxfun(x=2011:2019,
            y=(reimmigr_rate_per_yr %>%
                 filter(Year<2020 & Ethnicity %in% sel_ethn_group & grepl("foreign",ROB)) %>%
                 group_by(Year,Ethnicity,ROB) %>% summarise(value=sum(value)))$value, rule=2)
} else {
  fcn_reimmigr_per_yr$foreignborn <- approxfun(x=c(2011,2012),y=rep(0,2),rule=2)
}

message("loaded re-immigration rates")
  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# immediate settlement visas ---------

immed_settle_visas <- fcn_readin_or_downloadgithub(
  url_path=url_list[grepl("ImmediateSettlement",url_list)],
  folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
  filename="ImmediateSettlement_6c_forIBM.csv") %>%
  mutate(Ethnicity=gsub("_","-",Ethnicity))

fcn_immed_settle <- approxfun(
  x=(immed_settle_visas %>% filter(Ethnicity %in% sel_ethn_group))$Year,
  y=(immed_settle_visas %>% filter(Ethnicity %in% sel_ethn_group))$Value,rule=2)
# fcn_immed_settle()*matr_age_distrib_visatype[,"FamilyAgg"]

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot immigr forcing ---------
  
plot_flag <- F
if (plot_flag) {
ll_immigr <- lapply(1:3, function(x) fcn_interp_immigr_num_visa[[x]](2e3+(4:21)))
names(ll_immigr) <- c("FamilyAgg","Study","Work")
data.frame(t=2e3+(4:21),ll_immigr) %>% pivot_longer(!t) %>%
  ggplot(aes(x=t,y=value/1e3,color=name)) +
  geom_line() + geom_point() + theme_bw() + ylab("thousands")

plot(2010:2020,
  fcn_interp_immigr_num_visa$FamilyAgg(2010:2020)*age_distrib_visatype$FamilyAgg[1] +
  fcn_interp_immigr_num_visa$Study(2010:2020)*age_distrib_visatype$Study[1] +
  fcn_interp_immigr_num_visa$Work(2010:2020)*age_distrib_visatype$Work[1],type = "b",ylim = c(0,2e3))

sum(fcn_interp_immigr_num_visa$FamilyAgg(2010:2020)*age_distrib_visatype$FamilyAgg[1] +
      fcn_interp_immigr_num_visa$Study(2010:2020)*age_distrib_visatype$Study[1] +
      fcn_interp_immigr_num_visa$Work(2010:2020)*age_distrib_visatype$Work[1])

left_join(
  ons_2011_ethn_age_ROB %>% filter(Ethnicity %in% "India") %>% 
    mutate(ROB=paste0(gsub("Non-UK","foreign",ROB),"-born")) %>% 
    rename(value_2011=value),
  ons_2021_ethn_age_ROB %>% filter(Ethnicity %in% "India") %>% 
    rename(value_2021=value),
  by=c("agegroup","Ethnicity","ROB")) %>% mutate(diff=value_2021-value_2011)
}
