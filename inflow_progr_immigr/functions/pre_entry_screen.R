# from TB 2023 report
l_params$data$preentry_ntest_by_cntr_2014_2020 <- left_join(
  read_csv(
paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
  "prevent_ST_6_Number people screened for TB by country_2014_2023.csv") ) %>%
  mutate(country=ifelse(`Country of screening` %in% c(
    "Angola", "Botswana", "Cameroon", "Congo, The Democratic Republic Of The", 
    "Côte d'Ivoire", "Ethiopia", "Gambia, The", "Ghana", "Kenya", 
    "Madagascar", "Malawi", "Mozambique", "Namibia", "Nigeria", 
    "Rwanda", "Senegal", "Sierra Leone", "South Africa", "Sudan", 
    "Tanzania, United Republic Of", "Uganda", "Zambia", "Zimbabwe"),
                      unname(grep("Afr",l_params$joint$cntr_names,value=T)),
                      `Country of screening`) ) %>%
    filter(country %in% l_params$joint$cntr_names) %>%
    group_by(Year,country) %>%
    summarise(year=unique(Year),
              n_screened=sum(`Number of people screened`)) %>%
    ungroup() %>%
    select(!Year),
  lapply(names(l_params$data$inflow_total_volumes), 
         \(x) l_params$data$inflow_total_volumes[[x]] %>%
           group_by(year) %>% summarise(tot_imm=sum(value,na.rm=T) ) %>%
           mutate(country=x) ) %>%
    bind_rows() ) %>%
  mutate(r_screen_imm=n_screened/tot_imm) 

# PLOT
l_params$data$preentry_ntest_by_cntr_2014_2020 %>%
  pivot_longer(!c(year,country)) %>%
  filter(name %in% "r_screen_imm") %>%
ggplot(aes(x=year,y=value,color=name)) + facet_wrap(~country,scale="free_y") +
  geom_line() + geom_point() +
  labs(color="") + ylab("ratio: pre-entry CXR tests to immigrants") +
  scale_x_continuous(breaks=2014:2020) + scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + l_params$joint$standard_theme + theme(legend.position="top")
ggsave(paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/prevent_ST_6_Number.pdf"),
          width=44,height=22,units="cm")  

### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# pre-entry screening by cntr, 2021-2023

xx <- read_csv(paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
         "prevent_ST_3_4_5_preentry_screening_by_cntr_2021_to_2023.csv")) %>%
      mutate(ethn=ifelse(`Country of screening` %in% c("Angola", "Botswana", "Burundi", "Cameroon",
                                           "Congo, The Democratic Republic Of The", 
                     "Côte d'Ivoire", "Ethiopia", "Gambia (The)", "Gambia, The", "Ghana", "Kenya", 
                     "Madagascar", "Malawi", "Mozambique", "Namibia", "Nigeria", "Rwanda", "Senegal", 
                     "Sierra Leone", "South Africa", "Tanzania (United Republic of)", 
                     "Tanzania, United Republic Of", "Uganda", "Zambia", "Zimbabwe"),
                     grep("Afric",l_params$joint$cntr_names,value=T), `Country of screening`) ) %>%
  filter(ethn %in% l_params$joint$cntr_names) %>%
  select(matches("Number of people|Country|ethn|IOM|year",ignore.case=F)) %>%
  pivot_longer(cols=!matches("ethn|Country|screened|year|IOM")) %>%
  filter(!is.na(value)) %>%
  group_by(`Country of screening`,ethn,year,name,`IOM or non-IOM`) %>%
  summarise(value=sum(value),
            n_screen=sum(`Number of people screened`)) %>%
  mutate(ethn=fcn_shorten_geogr_names(ethn),
         prop_pos=value/n_screen)

# separate bars by cntr
xx %>% filter(value>0) %>%
ggplot(aes(x=year,y=prop_pos*100,
           group=interaction(`IOM or non-IOM`,`Country of screening`),
           fill=`IOM or non-IOM`)) +
    facet_grid(ethn~name,scales="free_y") +
    geom_bar(stat="identity",position=position_dodge(width=0.9),color="black",alpha=1/2) + 
    geom_text(aes(label=value),position=position_dodge(width=0.9),vjust=-0.3) +
    xlab("") + ylab("% positive") + labs(fill="") +
    scale_y_continuous(expand = expansion(mult=c(0.01,0.2))) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(axis.text.x=element_text(angle=0)) # legend.position="top",
# SAVE
ggsave(paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
              "prevent_ST_3_4_5_preentryscr_2021_2023_by_ctr.pdf"),
       width=44,height=22,units="cm")  

# sub-sah afr cntrs merged
xx %>% 
  group_by(ethn,year,name,`IOM or non-IOM`) %>%
  summarise(value=sum(value),
            n_screen=sum(n_screen)) %>%
  mutate(prop_pos=value/n_screen,
         ratio_str=ifelse(is.na(value),"",paste0(value,"/",round(n_screen/1e3,1),"e3")) ) %>%
ggplot(aes(x=year,y=prop_pos*100, group=`IOM or non-IOM`, fill=`IOM or non-IOM`)) +
  facet_grid(ethn~name) + # ,scales="free_y"
  geom_bar(stat="identity",position=position_dodge(width=0.9),color="black",alpha=1/2) + 
  # geom_point(position=position_dodge(width=0.9),size=4,shape=21) + # color="black",
  geom_text(aes(label=ratio_str),position=position_dodge(width=0.9),vjust=-1) +
  # geom_text(aes(label=paste0(round(prop_pos*100,2),"%")),position=position_dodge(width=0.9),vjust=2) +
  xlab("") + ylab("% positive") + labs(color="",fill="") +
  scale_y_continuous(expand=expansion(mult=c(0.2,0.25)),limits=c(0,NA)) +
  # scale_y_log10() +
  theme_bw() + l_params$joint$standard_theme + 
  theme(axis.text.x=element_text(angle=0)) # legend.position="top",
# SAVE
ggsave(paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
              "prevent_ST_3_4_5_preentryscr_2021_2023_by_eth.pdf"),
       width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# from TB report 2023 'prevent' XLS

l_params$data$preentry_cxr_totals_pos_2005_2019 <- read_csv(
    "data/Tuberculosis_in_England_data/preentry_screening_reports_extract.csv") %>%
  mutate(prop_TB_pos=rate_per_100k/1e5,
         prop_CXR_pos=n_CXR_pos/n_CXR ) %>%
  select(!rate_per_100k)

if (F) {
l_params$data$preentry_cxr_totals_pos_2005_2019 %>%
    select(year,prop_TB_pos,prop_CXR_pos) %>%
    pivot_longer(!year) %>%
    filter(!year %in% "2005-2014") %>%
ggplot(aes(x=year,y=value*100,group=name,color=name)) + 
    facet_wrap(~name,scale="free_y") +
    geom_line(linewidth=1,alpha=1/2) + geom_point(shape=21,size=2) +
    xlab("") + ylab("% positive") + labs(color="") +
    # scale_x_continuous(breaks=2005:2019) +
    scale_y_continuous(limits=c(0,NA)) +
    theme_bw() + l_params$joint$standard_theme + 
    theme(legend.position = "none")
    # SAVE
  # "output/demogr_migration_data_plots/Tuberculosis-in-England-reports/preentry_cxr_posit_rate_2005_2019.pdf" %>% 
  paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
  "preentry_cxr_posit_rate_2005_2019.pdf") %>%
      ggsave(width=40,height=20,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# combining E-Detect TB file with TB report on pre-entry screening

l_params$data$preentry_rollout_4_cntrs_2005_2020 <- bind_rows(
l_params$data$preentry_ntest_by_cntr_2014_2020 %>%
  mutate(source="TBinEngland2023report"),
l_params$data$pre_entry_screening_rollout %>%
  select(!c(r_screen_to_imm_final,r_screen_imm_norm)) %>%
  mutate(source="edetectTB")
)

# plot
if (F) {
l_params$data$preentry_rollout_4_cntrs_2005_2020 %>%
  pivot_longer(c(n_screened,tot_imm,r_screen_imm)) %>%
  mutate(name=factor(name,levels=unique(name))) %>%
ggplot(aes(x=year,y=value,color=source,group=source)) + 
  facet_grid(name~country,scales = "free_y") +
  labs(color="") +
  geom_line(linewidth=1,alpha=1/2) + 
  xlab("") + ylab("") +
  theme_bw() + l_params$joint$standard_theme + 
  theme(legend.position="top")
ggsave(paste0("data/Tuberculosis_in_England_data/Tuberculosis-in-England-2023-prevent/",
              "pre_entry_scr_rollout_2005_2020.pdf"),
          width=44,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

if (F) {
  l_params$data$pre_entry_screening_rollout <- left_join(
  # screening data
  read_csv("data/E_DETECT_TB/E_DETECT_TB_joined_update_6oct.csv") %>%
    filter(country %in% unname(joint_params$cntr_names) & 
             !(year %in% "missing") ) %>%
    group_by(country,year) %>%
    summarise(n_screened=sum(n_screened,na.rm=T)) %>%
    mutate(year=as.numeric(year)), 
  # imm data
  lapply(names(l_params$data$inflow_total_volumes), 
         \(x) l_params$data$inflow_total_volumes[[x]] %>%
           group_by(year) %>% summarise(tot_imm=sum(value,na.rm=T) ) %>%
           mutate(country=x) ) %>%
    bind_rows() ) %>%
  group_by(country) %>%
  mutate(r_screen_to_imm_final=n_screened[year==2018]/tot_imm[year==2018],
         r_screen_imm=n_screened/tot_imm,
         r_screen_imm_norm=(n_screened/tot_imm)/max(r_screen_imm)) 


for (k_cntr in unname(joint_params$cntr_names)) {
  list_cntr_spec_par[[k_cntr]]$pre_entry_scr_ind <- setNames(
    object = lapply( unname(joint_params$cntr_names), \(x) 
                     c(l_params$data$pre_entry_screening_rollout %>%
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

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS: Philippines

# ETS numbers
read_csv("data/ETS files/TB_totals_philippines.csv") %>%
  ggplot(aes(year,n)) + 
  geom_line() + geom_point(size=2,shape=21) +
  scale_x_continuous(breaks=2006:2018) + 
  scale_y_continuous(limits=c(0,NA),breaks=(0:6)*20) +
  xlab("") +
  theme_bw() + l_params$joint$standard_theme
# save
ggsave(paste0("data/ETS files/Philippines.pdf"), width=44,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Migr Journey

right_join(
  read_csv("data/ETS files/TB_totals_philippines.csv") %>% 
    rename(n_TB_case=n),
read_csv(
  "data/demogr_migration_data/MigrantJourney/2023_report/migrant-journey-detailed-datasets-2023.csv",
  skip=1) %>% 
  filter(Nationality %in% c("Philippines") & !is.na(Year)) %>%
  mutate(visa_cat_broad=case_when(grepl("Dependant",`Initial leave type group`) ~ "Family",
                                  grepl("Safe and",`Initial leave type group`) ~ "Asylum",
                                  grepl("Resettle",`Initial leave type group`) ~ "Asylum",
                                  .default=`Initial leave type group`),
         year_issued=as.numeric(`Year of initial leave`),
         status_year_end=ifelse(`Immigration Status at end of year` %in% "Expired",
           "Expired","Valid visa"),
         year=Year) %>%
  filter(year==year_issued & year_issued<2020) %>%
  group_by(year,Nationality) %>% # year, visa_cat_broad,status_year_end
  summarise(tot_imm_hundreds=sum(Journeys)/100) ) %>%
  pivot_longer(!c(year,Nationality)) %>%
ggplot(aes(year,value,color=name)) + facet_wrap(~Nationality,scales="free_y") +
  geom_line(linewidth=1.5,alpha=1/2) + geom_point(size=3) +
  scale_x_continuous(breaks = 2004:2020) + scale_y_continuous(limits=c(0,NA)) + 
  xlab("") + ylab("number TB cases vs hundred immigrants") +
  theme_bw() + l_params$joint$standard_theme + labs(color="") +
  theme(legend.position="top")
# save
ggsave(paste0("data/ETS files/Philippines_n_case_immigr.pdf"),width=44,height=22,units="cm")
