# explore data
# load some settings (libraries, plotting settings)
source("fcns/fcns.R")

# ETS data explore

ETS_total_TB_cases <- read_csv("data/ETS files/ETS_total_TB_cases.csv")

# summary stats: ethn data
aggr_ethn <- ETS_total_TB_cases %>% group_by(year,ethgrp) %>% summarise(num_cases=n()) %>% 
  group_by(year) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  filter(!ethgrp %in% "Black_Other") %>% 
  pivot_longer(!c(year,ethgrp)) %>% ungroup() # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
# plot 
aggr_ethn %>%
  ggplot(aes(x=year,y=value,color=ethgrp)) + facet_wrap(~name,scales = "free_y") + 
  geom_line() + geom_point() + geom_point(data=data.frame(year=2018,value=0),color=NA) +  
  geom_text_repel(data=aggr_ethn %>% filter(year==max(year)),
            aes(x=max(year)+1,y=value,label=ethgrp),show.legend=FALSE) + 
  scale_x_continuous(breaks=2006:2018) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + theme_bw() + standard_theme
# save
ggsave("output/ETS_plots/ETS_total_TB_cases/totals_ethn_group.png",width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by age, faceted by ethnicity

# n_agegroups=6 # library(colorspace); library(scales); 
# # palette <- choose_palette("sequential", n=n_agegroups, type = "diverging", name = "Protanopia")
# cbbPalette <- c("#000000", "#E69F00", "#56B4E9", "#009E73", "#F0E442", "#0072B2", "#D55E00", "#CC79A7")[1:n_agegroups]
# by age groups
age_grps_ordered <- sprintf("[%d,%d)", seq(0, 75, 5), seq(5, 80, 5)); age_grps_ordered <- c(age_grps_ordered,"80+")
dec_groups <- sprintf("[%d,%d)", seq(0, 70, 10), seq(10, 80, 10)); dec_groups <- c(dec_groups,"80+")
max_agelim <- tail(age_grps_ordered,1)
sel_years <- c(2006,2010,2014,2018)
col_gradient <- colorRampPalette(c("blue", "red"))(length(sel_years))

# AGE DISTRIBUTION OF CASES
k_var=1
ETS_total_TB_cases %>% filter(!is.na(age_grp5)) %>% # very few NAs in whole dataset
  mutate(age_grp5=factor(ifelse(as.numeric(gsub("\\[(\\d+).*","\\1",age_grp5))>=as.numeric(gsub("\\+","",max_agelim)),
                                max_agelim,age_grp5),
                         levels=age_grps_ordered),
         age_grp10=dec_groups[floor((as.numeric(age_grp5)-1)/2)+1]) %>%
  group_by(year,ethgrp,age_grp10) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,age_grp10)) %>% ungroup() %>% # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
  filter(name %in% c("num_cases","perc_cases")[k_var] & (year %in% sel_years) & 
           !ethgrp %in% c("missing","Mixed_Other","Black_Other")) %>%
ggplot(aes(x=age_grp10,y=value,color=factor(year),group=year)) + facet_wrap(~ethgrp,scales="free_y") + # 
  geom_line() + geom_point(shape=21) + geom_point(data=data.frame(year=2016,value=c(0,22),age_grp10=max_agelim),color=NA) +
  scale_y_continuous(expand=expansion(0.01,0)) + # scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + 
  # scale_color_gradient2(low="blue",high = "red",mid = "grey",midpoint = 2012) +
  scale_color_manual(values=col_gradient) +
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/age_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ###
# time series, faceted age~ethnicity,
# color: EP or P_EP, linetype: UK / nonUK born

k_var=1; sel_var=c("num_cases","perc_cases")[k_var]
log_flag <- T
p <- ETS_total_TB_cases %>% rename(num_cases=n) %>% 
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other","missing","Mixed_Other")) %>%
  mutate(age_grp5=factor(ifelse(as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5 ) )>=80 ,"80+",age_grp5),
                         levels=age_grps_ordered),
         age_grp10=gsub("0-10|10-20","0-20",dec_groups[floor((as.numeric(age_grp5)-1)/2)+1]),
         tb_type=ifelse(grepl("extrapulmonary_only",tb_type),"EP_only","P_EP"), ethgrp=gsub("_","\n",ethgrp)) %>%
  filter(!ukborn %in% "missing") %>%
  group_by(year,ethgrp,ukborn,tb_type,age_grp10) %>%   summarise(num_cases=sum(num_cases)) %>% 
  group_by(year,ethgrp,ukborn,tb_type) %>%   mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  filter(!is.na(age_grp10)) %>% 
ggplot(aes(x=year,y=get(sel_var),color=tb_type,linetype=ukborn,group=interaction(ukborn,tb_type))) + 
  facet_grid(ethgrp~age_grp10,scales="free_y") +
  geom_line() + geom_point(shape=21,size=1/3) + # geom_point(data=data.frame(year=2018,num_cases=0),color=NA) +
  scale_x_continuous(breaks = 2008+(0:3)*4,expand=expansion(0.02,0)) + 
  scale_y_continuous(expand=expansion(0.01,0)) + 
  labs(linetype="",color="") + xlab("") + ylab(c("# cases","% cases")[k_var]) + # guides(color = guide_legend(ncol = 1))+
  scale_color_manual(values=c("red","blue")) + scale_linetype_manual(values = c("dashed","solid")) +
  theme_bw() + standard_theme + theme(legend.position="top",strip.text.y=element_text(angle=0),
                                      axis.text.x=element_text(angle=0,size=10))
if (log_flag) {p <- p + scale_y_log10(limits=c(1,400)) }; p
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/agegroup_",c("num_","prop_")[k_var],
              "by_ethn_group.png",ifelse(log_flag,"_logscale","")), width=35,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ###

ets_totalTBcases_aggr <- ETS_total_TB_cases %>% rename(num_cases=n) %>% 
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other","missing","Mixed_Other") & !is.na(age_grp5)) %>%
  mutate(age_num=as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5 ) ),
         age_grp10=case_when(age_num<15 ~ age_gr_from15[1], # age %in% c("[0,5)","[5,10)","[10,15)")
                             age_num>=75 ~ tail(age_gr_from15,1)))  %>%
  rowwise() %>% 
  mutate(age_grp10=factor(age_grp10,ifelse(is.na(age_grp10),
                          paste0("[", seq(15, 65, 10),"-",seq(25, 75, 10), ")")[floor((age_num-5)/10)], age_grp10),
                          levels=age_gr_from15),
         tb_type=ifelse(grepl("extrapulmonary_only",tb_type),"EP_only","P_EP"), 
         ethgrp=gsub("_","\n",ethgrp)) %>% select(!age_num) %>%
  filter(!ukborn %in% "missing") %>%
  group_by(year,ethgrp,ukborn,tb_type,age_grp10) %>% summarise(num_cases=sum(num_cases)) %>% 
  group_by(year,ethgrp) %>% mutate(perc_all_cases=100*num_cases/sum(num_cases)) %>% # ungroup() %>%
  group_by(year,ethgrp,age_grp10) %>% mutate(perc_cases_agegrp=100*num_cases/sum(num_cases)) %>% 
  filter(!is.na(age_grp10))

var_list <- c("num_cases","perc_all_cases","perc_cases_agegrp")
k_var=3; sel_var=var_list[k_var]

for (k_var in 1:3) {
  sel_var=var_list[k_var]

ets_totalTBcases_aggr %>% 
  mutate(ukborn=gsub("_born|-born","",ukborn),
         tbtype_ukborn=factor(paste0(gsub("_only","",tb_type),"[",ukborn,"]"),
                          levels=c("EP[uk]","P_EP[uk]","EP[non_uk]","P_EP[non_uk]"))) %>% 
ggplot(aes(x=year,y=get(sel_var),fill=tbtype_ukborn,group=tbtype_ukborn)) + 
    facet_grid(ethgrp~age_grp10,scales="free_y") + 
    # geom_area(colour="black",linewidth=1/5,alpha=2/3) + # geom_point(shape=21,color="black",size=1/3,position = "stack") +
    geom_bar(stat="identity",position = "stack", colour="black",linewidth=1/5,alpha=2/3) + 
    scale_x_continuous(breaks = 2008+(0:3)*4,expand=expansion(0.02,0)) + 
    scale_y_continuous(expand=expansion(0.01,0)) + 
    labs(linetype="",color="") + xlab("") + ylab(c("# cases","% cases (across age groups & types)","% cases (of agegr)")[k_var]) + 
    scale_fill_manual(values=c("blue","red","lightblue","indianred")) + labs(fill="") + guides(fill=guide_legend(ncol=2)) +
    theme_bw() + theme(legend.position="top",strip.text.y=element_text(angle=0),
                       axis.text.x=element_text(angle=0,size=10)) + standard_theme 
  # save
  ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/bar_plot_",var_list[k_var],"_by_age_ethn.png"),
         width=35,height=22,units="cm")
}


### ### ### ### ### ### ### ### ### ### ###
# age, split by ukborn/nonukborn
k_var=2
sel_years <- c(2006,2012,2018); col_gradient <- colorRampPalette(c("blue", "red"))(length(sel_years))
ETS_total_TB_cases %>% filter(!is.na(age_grp5)) %>% # very few NAs in whole dataset
  mutate(age_grp5=factor(ifelse(as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5 ) )>=90 ,"90+",age_grp5),
                    levels=age_grps_ordered),age_grp10=dec_groups[floor((as.numeric(age_grp5)-1)/2)+1]) %>%
  group_by(year,ethgrp,age_grp10,ukborn) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp,ukborn) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,age_grp10,ukborn)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var] & (year %in% sel_years) & 
           !ethgrp %in% c("missing","Mixed_Other","Black_Other") & ukborn %in% c("non_uk_born","uk-born")) %>%
ggplot(aes(x=age_grp10,y=value,color=factor(year),group=interaction(year,ukborn),linetype=ukborn)) + 
  facet_wrap(~ethgrp,scales="free_y") +
  geom_line() + geom_point(shape=21) + 
  geom_point(data=data.frame(year=2016,value=c(0,22),age_grp10="90+",ukborn="uk-born"),color=NA)+
  scale_y_continuous(expand=expansion(0.01,0)) + labs(linetype="",color="") +
  scale_color_manual(values=col_gradient) + scale_linetype_manual(values=c("dashed", "solid")) +
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/age_UKborn_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by UK-born/non-uk-born, faceted by ethnicity
k_var=1
ETS_total_TB_cases %>% group_by(year,ethgrp,ukborn) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,ukborn)) %>% ungroup() %>% # %>% mutate(ethgrp=gsub("_","\n",ethgrp))
  mutate(ukborn=factor(ukborn,levels=c("missing","uk-born","non_uk_born"))) %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>% 
ggplot(aes(x=year,y=value,color=ukborn)) + facet_wrap(~ethgrp,scales="free_y") +
    geom_line() + geom_point() + geom_point(data=data.frame(year=2018,value=0),color=NA) +
    # geom_area() +
    scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
    xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/ukborn_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by SEX, faceted by ethnicity
k_var=2
ETS_total_TB_cases %>% group_by(year,ethgrp,sex) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,sex)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>%
  ggplot(aes(x=year,y=value,fill=sex)) + facet_wrap(~ethgrp,scales="free_y") +
  geom_area() + geom_hline(yintercept = c(NA,50)[k_var],linewidth=1/2,linetype="dashed") +
  scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/sex_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by pulm/extrapulm, faceted by ethnicity
k_var=2
ETS_total_TB_cases %>% group_by(year,ethgrp,tb_type) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,tb_type)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>% 
ggplot(aes(x=year,y=value,color=tb_type)) + facet_wrap(~ethgrp,scales="free_y") +
  geom_line() + geom_point(shape=21) + geom_point(data=data.frame(year=2018,value=0),color=NA) +
  # geom_area() +
  scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/tb_type_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by SPUTUM posit/negat, faceted by ethnicity
k_var=2
ETS_total_TB_cases %>% group_by(year,ethgrp,sputsmear) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,sputsmear)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>% 
  ggplot(aes(x=year,y=value,color=sputsmear)) + facet_wrap(~ethgrp,scales="free_y") +
  geom_line() + geom_point(shape=21) + geom_point(data=data.frame(year=2018,value=c(0,60)),color=NA) +
  # geom_area() +
  scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/sputum_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot by INPATIENT, faceted by ethnicity
k_var=2
ETS_total_TB_cases %>% group_by(year,ethgrp,inpat) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,inpat)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>% 
  ggplot(aes(x=year,y=value,color=inpat)) + facet_wrap(~ethgrp,scales="free_y") +
  geom_line() + geom_point(shape=21) + geom_point(data=data.frame(year=2018,value=c(0,60)),color=NA) +
  # geom_area() +
  scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_total_TB_cases/inpatient_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS_outcomes.csv
ETS_outcomes <- read_csv("data/ETS files/ETS_outcomes.csv") 

sel_cols <- colnames(ETS_outcomes)[6:27]; list_ets_aggr <- list()
for (k_col in 1:length(sel_cols)) {
  col_name <- sel_cols[k_col]
  list_ets_aggr[[k_col]] <- ETS_outcomes %>% 
    group_by(ethgrp,ukborn,across({{col_name}})) %>% summarise(n_cases=sum(n)) %>%
    rename(categ_val={{col_name}}) %>% mutate(categ={{col_name}}) %>% 
    group_by(ethgrp,ukborn) %>% mutate(perc_cases=n_cases/sum(n_cases))
}

ets_outcomes_aggr <- bind_rows(list_ets_aggr) %>% relocate(categ,.before = categ_val) %>%
  mutate(categ_val=ifelse(is.na(categ_val),"missing",categ_val)) %>%
  group_by(ethgrp,ukborn,categ) %>%
  mutate(perc_cases_noNA=ifelse(!categ_val %in% "missing",
                                n_cases/sum(n_cases[!categ_val %in% "missing"]),0) ) 

# PLOT
k_var=1; sel_var=c("perc_cases","perc_cases_noNA")[k_var]
ets_outcomes_aggr %>% 
  filter(!ethgrp %in% c("missing","Black_Other","Mixed_Other") & 
           !categ %in% c("tb_type","inpat","dot","anyriskfactor") &
           !ukborn %in% "missing") %>% 
  mutate(ukborn=gsub("_born|-born","",ukborn),ethgrp=gsub("_","\n",ethgrp)) %>%
  group_by(categ) %>% mutate(missing_flag=mean(perc_cases[categ_val %in% "missing"])>0.9,
                             all_no_flag=all(perc_cases[categ_val %in% "No"]>0.9)) %>%
  ungroup() %>% filter(!(missing_flag|all_no_flag) & 
                         categ_val %in% list( c("Yes","No","missing"),c("Yes","No"))[[k_var]] ) %>%
ggplot(aes(x=ukborn, y=get(sel_var),fill=categ_val,group=categ_val)) +
  facet_grid(ethgrp ~ categ,scales=c("free","fixed")[2]) +
  geom_bar(stat="identity",position = c("stack","dodge")[2],color="black") + # ,na.rm=F
  scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab("proportion of cases") + labs(fill="") + # coord_flip() + 
  scale_fill_manual(values = list(c("lightgrey", "#F8766D", "#2ca02c"),c("#F8766D", "#2ca02c"))[[k_var]]) +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9),axis.text.x=element_text(angle=0),
        strip.text.y=element_text(angle=0)) # strip.text.x = element_blank(),
# save
ggsave(paste0("output/ETS_plots/ETS_outcomes/data_categ_availability",ifelse(k_var==2,"_NArm",""),".png"),
       width=33,height=22,units="cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS_started_treat.csv

ETS_started_treat <- read_csv("data/ETS files/ETS_started_treat.csv")

# % cases by tb_type (P/EP/both)
k_var=2
ETS_started_treat %>% group_by(year,ethgrp,tb_type) %>% summarise(num_cases=n()) %>% 
  group_by(year,ethgrp) %>% mutate(perc_cases=100*num_cases/sum(num_cases)) %>% 
  pivot_longer(!c(year,ethgrp,tb_type)) %>% ungroup() %>%
  filter(name %in% c("num_cases","perc_cases")[k_var]) %>% 
  ggplot(aes(x=year,y=value,color=tb_type)) + facet_wrap(~ethgrp,scales="free_y") +
  geom_line() + geom_point(shape=21) + geom_point(data=data.frame(year=2018,value=0),color=NA) +
  # geom_area() +
  scale_x_continuous(breaks=2006:2018,expand=expansion(0.01,0)) + scale_y_continuous(expand=expansion(0.01,0)) + 
  xlab("") + ylab(c("# cases","% cases")[k_var]) + theme_bw() + standard_theme
# save
ggsave(paste0("output/ETS_plots/ETS_started_treat/tb_type_",c("num_","prop_")[k_var],"by_ethn_group.png"),
       width=33,height=22,units="cm")

# by age groups
# age_grps_ordered <- c("[0,5)", "[5,10)", "[10,15)", "[15,20)", "[20,25)", "[25,30)", "[30,35)",
#                       "[35,40)", "[40,45)", "[45,50)", "[50,55)", "[55,60)", "[60,65)",
#                       "[65,70)", "[70,75)", "[75,80)", "80+")
# dec_groups <- c("[0-10)", "[10-20)", "[20-30)", "[30-40)", "[40-50)",
#                  "[50-60)", "[60-70)", "[70-80)", "80+")
age_gr_from15 <- c("[0-15)",paste0("[", seq(15, 65, 10),"-",seq(25, 75, 10), ")"),"75+")

# aggregate
ets_treatment_aggr <- ETS_started_treat %>% rename(num_cases=n) %>% 
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other","missing","Mixed_Other") & !is.na(age_grp5)) %>%
  mutate(age_num=as.numeric(gsub("\\[(\\d+).*", "\\1", age_grp5 ) ),
          age_grp10=case_when(age_num<15 ~ age_gr_from15[1], # age %in% c("[0,5)","[5,10)","[10,15)")
          age_num>=75 ~ tail(age_gr_from15,1)))  %>%
  rowwise() %>% 
  mutate(age_grp10=ifelse(is.na(age_grp10),
                          paste0("[", seq(15, 65, 10),"-",seq(25, 75, 10), ")")[floor((age_num-5)/10)],
                          age_grp10),
         age_grp10=factor(age_grp10,levels=age_gr_from15),
         tb_type=ifelse(grepl("extrapulmonary_only",tb_type),"EP_only","P_EP"), 
         ethgrp=gsub("_","\n",ethgrp)) %>% select(!age_num) %>%
  filter(!ukborn %in% "missing") %>%
  group_by(year,ethgrp,ukborn,tb_type,age_grp10) %>% summarise(num_cases=sum(num_cases)) %>% 
  group_by(year,ethgrp) %>% mutate(perc_all_cases=100*num_cases/sum(num_cases)) %>% # ungroup() %>%
  group_by(year,ethgrp,age_grp10) %>% mutate(perc_cases_agegrp=100*num_cases/sum(num_cases)) %>% 
  filter(!is.na(age_grp10))

# PLOT
var_list <- c("num_cases","perc_all_cases","perc_cases_agegrp")
k_var=3; sel_var=var_list[k_var]
log_flag <- ifelse(k_var>1,F,c(T,F)[2])
# lineplot: color=tb_type, linetype=uk_born/nonuk_born
p <- ets_treatment_aggr %>% 
  mutate(ukborn=gsub("_born|-born","",ukborn),
         tbtype_ukborn=factor(paste0(gsub("_only","",tb_type),"[",ukborn,"]"),
                          levels=c("EP[uk]","P_EP[uk]","EP[non_uk]","P_EP[non_uk]"))) %>%
ggplot(aes(x=year,y=get(sel_var),color=tbtype_ukborn,group=tbtype_ukborn)) + 
  facet_grid(ethgrp~age_grp10,scales="free_y") +
  geom_line(linewidth=0.75) + geom_point(size=1/3) + # geom_point(data=data.frame(year=2018,num_cases=0),color=NA) +
  scale_x_continuous(breaks = 2008+(0:3)*4,expand=expansion(0.02,0)) + 
  scale_y_continuous(expand=expansion(0.01,0)) + guides(color = guide_legend(ncol=2))+
  labs(linetype="",color="") + xlab("") + ylab(c("# cases","% all cases","% cases in agegroup")[k_var]) + 
  scale_color_manual(values=c("blue","red","lightblue","indianred")) + # scale_linetype_manual(values = c("dashed","solid")) +
  theme_bw() + standard_theme + theme(legend.position="top",strip.text.y=element_text(angle=0),
                                      axis.text.x=element_text(angle=0,size=10))
if (log_flag) {p <- p + scale_y_log10(limits=c(1,ifelse(k_var==1,1.01*max(ets_treatment_aggr$num_cases),100))) }; p
# save
ggsave(paste0("output/ETS_plots/ETS_started_treat/lineplot_",var_list[k_var],
              "_by_age_ethn",ifelse(log_flag,"_logscale",""),".png"), width=35,height=22,units="cm")

# "ETS_started_treat.csv" approx. same as "ETS_total_TB_cases"

# AREA PLOT
for (k_var in 1:3) {
sel_var=var_list[k_var]
ets_treatment_aggr %>% mutate(ukborn=gsub("_born|-born","",ukborn),
                              tbtype_ukborn=factor(paste0(gsub("_only","",tb_type),"[",ukborn,"]"),
                                                   levels=c("EP[uk]","P_EP[uk]","EP[non_uk]","P_EP[non_uk]"))) %>% 
  ggplot(aes(x=year,y=get(sel_var),fill=tbtype_ukborn,group=tbtype_ukborn)) + 
  facet_grid(ethgrp~age_grp10,scales="free_y") + 
  # geom_area(colour="black",linewidth=1/5,alpha=2/3) + # geom_point(shape=21,color="black",size=1/3,position = "stack") +
  geom_bar(stat="identity",position = "stack", colour="black",linewidth=1/5,alpha=2/3) + 
  scale_x_continuous(breaks = 2008+(0:3)*4,expand=expansion(0.02,0)) + 
  scale_y_continuous(expand=expansion(0.01,0)) + 
  labs(linetype="",color="") + xlab("") + ylab(c("# cases","% cases (across age groups & types)","% cases (of agegr)")[k_var]) + 
  scale_fill_manual(values=c("blue","red","lightblue","indianred")) + labs(fill="") + guides(fill=guide_legend(ncol=2)) +
  theme_bw() + theme(legend.position="top",strip.text.y=element_text(angle=0),
                    axis.text.x=element_text(angle=0,size=10)) + standard_theme 
# save
ggsave(paste0("output/ETS_plots/ETS_started_treat/bar_plot_",var_list[k_var],"_by_age_ethn.png"),
       width=35,height=22,units="cm")
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ETS_time_since_entry.csv

ETS_time_since_entry <- read_csv("data/ETS files/ETS_time_since_entry.csv")
# age distrib
# hist(ETS_time_since_entry$age[ETS_time_since_entry$ethgrp %in% "White"])
age_gr_from15 <- c("[0-15)",paste0("[", seq(15, 65, 10),"-",seq(25, 75, 10), ")"),"75+")

ets_time_since_entry_aggr <- ETS_time_since_entry %>% rename(num_cases=n) %>% 
  filter(!is.na(tb_type) & !ethgrp %in% c("Black_Other","missing","Mixed_Other") & !is.na(age)) %>%
  mutate(age_grp10=case_when(age < 15 ~ age_gr_from15[1], age >= 75 ~ tail(age_gr_from15,1)))  %>%
  rowwise() %>% 
  mutate(age_grp10=ifelse(is.na(age_grp10),
                          age_gr_from15[2:(length(age_gr_from15)-1)][floor((age-5)/10)],age_grp10),
         age_grp10=factor(age_grp10,levels=age_gr_from15),
         timesinceent_broad=factor(ifelse(timesinceent>20,"20+",
                                          ifelse(timesinceent<10,
                                              c("[0-3)","[3-6)","[6-10)")[max(ceiling(timesinceent/3),1)],
                                              "[10-20)") ), levels=rev(c("[0-3)","[3-6)","[6-10)","[10-20)","20+")) ) )
n_timesince_brd<-length(unique(ets_time_since_entry_aggr$timesinceent_broad))

# plot by year of DIAGNOSIS (notification in ETS) on x axis
cols_t_since_entry <- c("purple1","purple4",colorRampPalette(c("darkblue", "lightblue"))(n_timesince_brd-2))
for (k_var in 1:2) {
  sel_var=c("num_cases","perc_cases_byentry")[k_var]

ets_time_since_entry_aggr %>% mutate(ethgrp=gsub("_","\n",ethgrp)) %>%
  group_by(year,ethgrp,age_grp10,timesinceent_broad) %>% summarise(num_cases=sum(num_cases)) %>%
  group_by(year,ethgrp,age_grp10) %>% mutate(perc_cases_byentry=num_cases/sum(num_cases)) %>%
ggplot(aes(x=year,y=get(sel_var),fill=timesinceent_broad)) + facet_grid(ethgrp~age_grp10,scales="free_y") +
  geom_bar(stat="identity",position="stack",color="black",linewidth=1/8) + 
  scale_fill_manual(values=cols_t_since_entry) +
  scale_x_continuous(breaks=2006+(0:3)*4) + scale_y_continuous(expand=expansion(0.01,0)) +
  xlab("year of diagnosis") +  ylab(c("number of cases","proportion of cases")[k_var]) + labs(fill="years since entry") +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9),
          axis.text.x=element_text(size=8,angle=45),strip.text.y=element_text(angle=0))
# save
ggsave(paste0("output/ETS_plots/ETS_time_since_entry/timesinceentr_agegroup_",c("num_","prop_")[k_var],
              "by_ethn_group.png"), width=35,height=22,units="cm")
}

# PLOT by year of ENTRY on x axis
k_var=1; sel_var=c("num_cases","perc_cases_byentry")[k_var]

ets_time_since_entry_aggr %>% filter(!is.na(timesinceent)) %>% ungroup() %>%
  mutate(ethgrp=gsub("_","\n",ethgrp), year_arrival=year-timesinceent,
         year_arrival_grpd=ifelse(year_arrival<2000,paste0(floor(year_arrival/ 10)*10, "s"),
                                  as.character(year_arrival)),
         year_arrival_grpd=factor(year_arrival_grpd,levels=sort(unique(year_arrival_grpd)))) %>%
  group_by(year_arrival_grpd,timesinceent_broad,ethgrp,age_grp10) %>% summarise(num_cases=sum(num_cases)) %>%
  group_by(year_arrival_grpd,ethgrp,age_grp10) %>% mutate(perc_cases_byentry=num_cases/sum(num_cases)) %>%
ggplot(aes(x=year_arrival_grpd,y=get(sel_var),fill=timesinceent_broad)) + 
  geom_bar(stat="identity",position="stack",color="black",linewidth=1/8) +
  facet_grid(ethgrp~age_grp10,scales="free") +
  scale_fill_manual(values=cols_t_since_entry) + # scale_x_continuous(expand=expansion(0.01,0)) +
  scale_x_discrete(breaks = show_every_nth(n=2)) + scale_y_continuous(expand=expansion(0.01,0)) +
  xlab("year entry") +  ylab(c("# cases","proportion of cases")[k_var]) + labs(fill="yrs to diagnosis") +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9),legend.position="top",
        axis.text.x=element_text(size=8),strip.text.y=element_text(angle=0)) # ,angle=45
# SAVE
ggsave(paste0("output/ETS_plots/ETS_time_since_entry/year_arrival_",sel_var,"_ethn_age.png"), 
       width=35,height=22,units="cm")
# if (k_var==1) {p <- p + geom_area(aes(group=timesinceent_broad)) } else {
#   p <- p + geom_bar(stat="identity",position="stack",color="black",linewidth=1/8) }; p

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# [CLARK 2023] model
# "background/lshtm-tbmg-tbvax-pub-c021804/"
IND_path <- "other_models/lshtm-tbmg-tbvax-pub-c021804/single-country-IND/"
IND_post_params <- read_csv(paste0(IND_path,"processing_files/param_sets/IND_params.csv"))

# get median/mean/CI95
IND_post_params_summ_stat <- IND_post_params %>% select(!nhits) %>% pivot_longer(!c(uid)) %>%
  group_by(name) %>% 
  summarise(mean=mean(value),median=median(value),
            ci95_l=quantile(value,probs=2.5/100),ci95_u=quantile(value,probs=97.5/100)) %>%
  mutate_if(is.numeric, ~ signif(., 3))

# join with priors
india_progr_rate_priors <- read_csv("background/india_progr_rate_priors.csv")
# all priors:
india_all_priors <- read_csv(paste0(IND_path, "countries/IND/parameters/input.csv"))

india_prior_post_estims <- left_join(india_progr_rate_priors,
                                     IND_post_params_summ_stat %>% 
                                       rename_with(~ paste0(.,"_poster"),contains(c("mean","median","ci95_l","ci95_u"))))
# write
write_csv(india_prior_post_estims,"output/india_prior_post_estims.csv")

###
# PHE excel sheets
# sheet_names <- excel_sheets("data/National_TB_surveillance_data_tables_v0.2.xlsx")
path_PHE <- "data/National_TB_surveillance_data_tables_v0.2.xlsx"

National_TB_surveillance <- path_PHE %>% excel_sheets() %>% set_names() %>% map(read_excel, path = path_PHE)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# force of infection calculations from https://doi.org/10.1371/journal.pmed.1002152

# binomial llh with N=popul, k=infections, lambda (x) = force of inf
# calc LLH by hand
plot(x=10^(((-30):(-10))/10),
     y=log(sapply(10^(((-30):(-10))/10),
                  function(x) (prod((991:1e3))/factorial(10))*((1-exp(-x))^10)*(exp(-x)^990))),
     xlab="FoI",ylab="LLH")
# by R fcn
plot(x=10^(((-30):(-10))/10),
     y=sapply(10^(((-30):(-10))/10),function(x) dbinom(x=10,size=1e3,prob=1-exp(-x),log=T) ),
     xlab="FoI",ylab="LLH")


### ### ### 
# gaussian process examples
library(MASS)

n_dim=3e2
mu <- rep(0,n_dim)  # Mean vector of length 10, all elements are 0
covar_matr <- diag(n_dim)  # Covariance matrix of dimension 10x10, initialized as identity matrix

# Modify the covariance matrix to create desired covariance pattern
length_scale <- 1e3/2  # Controls the decay of covariance with distance
for (i in 1:n_dim) {
  for (j in 1:n_dim) {
    covar_matr[i, j] <- exp(-(abs(i-j)^2)/length_scale)
  }
}

# Generate a vector of 10 points from the multivariate normal distribution
df <- data.frame(mvrnorm(n=20, mu = mu, Sigma=covar_matr)) %>%
  mutate(sample=row_number()) %>% pivot_longer(cols=!sample) %>%
  mutate(dim=as.numeric(gsub("X","",name)))

# Generate a scatter plot of the samples
ggplot(df, aes(x=dim, y = value, group = sample,color=sample)) +
  geom_line(alpha=1/2) + # geom_point() + 
  labs(x="time (dimensions of MV Gaussian)", y="samples") +
  scale_x_continuous(expand = expansion(0.01,0.01)) + theme_bw() + standard_theme

### ###
# example from https://katbailey.github.io/post/gaussian-processes-for-dummies/
# library(matrixStats)

# Test data
n <- 50; Xtest <- seq(-5, 5, length.out=n)

# Define the kernel function
kernel <- function(a, b, param) {
  sqdist <- matrix(a^2,nrow = n,ncol = n) + matrix(b^2,nrow = n,ncol = n,byrow = T) - 2*a %*% t(b)
  return(exp(-0.5 * (1/param) * sqdist))
}

param <- 0.1
K_ss <- kernel(Xtest, Xtest, param)

# Get cholesky decomposition (square root) of the covariance matrix
L <- t(chol(K_ss + 1e-15*diag(n)))
# Sample 3 sets of standard normals for our test points,
# multiply them by the square root of the covariance matrix
f_prior <- t(L %*% matrix(rnorm(n * 3), ncol=3))

# Now let's plot the 3 sampled functions.
df <- data.frame(Xtest = Xtest, t(f_prior)) %>% pivot_longer(!Xtest)
ggplot(df) + geom_line(aes(x=Xtest,y=value,color=name)) + theme_bw()

###
# add observations from a sine wave
# Noiseless training data
Xtrain <- c(-4, -3, -2, -1, 1)
ytrain <- sin(Xtrain)

# Apply the kernel function to our training points
K <- kernel(Xtrain, Xtrain, param)
L <- chol(diag(x=as.numeric(K),length(Xtrain) ) + 0.00005 * diag(length(Xtrain)) )

# Compute the mean at our test points.
K_s <- kernel(Xtrain, Xtest, param)
Lk <- solve(L, K_s)
mu <- t(Lk) %*% solve(L, ytrain)

# Compute the standard deviation so we can plot it
s2 <- diag(K_ss) - colSums(Lk^2)
stdv <- sqrt(s2)

# Draw samples from the posterior at our test points.
L <- chol(K_ss + 1e-6 * diag(n) - t(Lk) %*% Lk)
f_post <- matrix(mu, ncol = 1) + L %*% matrix(rnorm(n * 3), ncol = 3)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# API for https://github.com/ropensci/fingertipsR UKHSA TB data
# Enable repository from ropensci
options(repos = c(
  ropensci = 'https://ropensci.r-universe.dev',
  CRAN = 'https://cloud.r-project.org'))

# Download and install fingertipsR in R
install.packages('fingertipsR')

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# getTBinR package
# install_github("seabbs/getTBinR")
library(getTBinR)
search_data_dict(var = c("country","e_inc_100k"),
                 def = c("mortality"), verbose = FALSE)
get_tb_burden()
# plot
# map_tb_burden(metric = "e_inc_100k", verbose = FALSE) +
#   theme(text = element_text(size = 12))
plot_tb_burden_overview(metric = "e_inc_100k", countries = "United Kingdom",
                        compare_to_region = TRUE, interactive = FALSE,verbose = FALSE) +
  theme(text=element_text(size = 12))

cntr_tb_burd <- summarise_tb_burden(metric = "e_inc_num",  stat = "rate",
                                    countries = c("United Kingdom","Nigeria"), # [2]
                                    compare_to_world = TRUE, compare_to_region = TRUE,verbose = FALSE)

# is there age distr?
getTBinR::available_datasets[, 1:4]

summarise_tb_burden(metric = "e_inc_num", stat = "rate", countries = "United Kingdom",
                    compare_to_world = FALSE,  compare_to_region = FALSE) 

# package for England
devtools::install_github("seabbs/tbinenglanddataclean")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Abbott thesis
pre_loaded_objects <- ls()
# Load the RDA file
load("../TB_init/other_models/ModelTBBCGEngland/data/disease_params_table.rda")
# Compare objects before and after loading the RDA file
setdiff(ls(), pre_loaded_objects)

load("../TB_init/other_models/ModelTBBCGEngland/data/pul_by_age.rda")

# tbinenglanddataclean::calculate_incidence_ets_lfs_ons(data_path = "~/data/tb_data/tbinenglanddataclean",
#                                 ets_name = "clean_ets_2016.rds",
#                                 demo_name = "E_ons_lfs_2000_2016.rds", return = TRUE, save = TRUE,
#                                 incidence_name = "incidence",
#                                 grouped_incidence_name = "age_grouped_incidence",
#                                 condensed_grouped_incidence_name = "condensed_age_group_incidence",
#                                 cases_demo_incidence_name = "cases_demo_incidence",
#                                 save_path = "~/data/tb_data/tbinenglanddataclean",
#                                 save_format = "rds", verbose = TRUE, theme_set = theme_minimal)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # EU cntrs popul estimates
# eu_pre_2004 <-c("Belgium", "France", "Germany", "Italy", "Luxembourg", "Netherlands",
#                 "Denmark", "Ireland", # "United Kingdom",
#                 "Greece", "Portugal", "Spain",
#                 "Austria","Finland","Sweden")
# eu_from_2004 <- c("Cyprus","Malta","Poland","Lithuania","Czech Republic","Hungary","Slovakia","Slovenia",
#                   "Estonia","Latvia","Croatia","Romania","Bulgaria")
# # share of old and new member states
# pop[,c("name","2005","2010","2020")] %>% filter(name %in% c(eu_pre_2004,eu_from_2004)) %>% 
#   mutate(membership=ifelse(name %in% eu_pre_2004,"pre-2004","[2004-")) %>% 
#   pivot_longer(!c(name,membership),names_to = "year") %>%
#   mutate(value=round(value/1e3,2)) %>% group_by(year,membership) %>% summarise(pop=sum(value)) %>%
#   group_by(year) %>% mutate(pop_share=pop/sum(pop))
# 
