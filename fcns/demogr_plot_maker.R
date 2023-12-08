log_flag <- F
for (k_sel_var in 1:3) {
sel_var <- c("abs_diff_2021_2011","pct_diff_2021_2011","value_2021")[k_sel_var]
scale_by_thous <- grepl("abs_diff",sel_var)|(!log_flag&grepl("value",sel_var))
p <- demogr_ONS_IBM %>% filter(!Ethnicity %in% "White" & source %in% "ONS") %>%
  ggplot(aes(x=agegroup,y=get(sel_var)/ifelse(scale_by_thous,1e3,1),
             fill=source,color=source,group=source)) + # 
  facet_grid(ROB~Ethnicity,scales="free_y") + 
  xlab("") + ylab(paste0(sel_var,ifelse(scale_by_thous," (thousands)",""))) +
  theme_bw() + standard_theme + theme(legend.position = "top")
if (!grepl("value",sel_var)) {
  p <- p + geom_bar(stat="identity",position="dodge",width=2/3) # ,color="ONS",fill="ONS"
} else {
  p <- p + geom_line(show.legend=F) 
  if (log_flag) {p <- p + scale_y_log10()} 
}
p <- p + geom_point(data=demogr_ONS_IBM %>% filter(!Ethnicity %in% "White" & source %in% "IBM"),
                    size=4,alpha=2/3) +
  geom_point(data=ll_ODE_demogr_census %>% bind_rows(),size=4,alpha=1/2) +
  geom_point(data=xx_emigr_rate_adj %>% bind_rows() %>% mutate(source="ODE_adj"),size=4,alpha=1/2) +
  scale_fill_manual(values=c("ONS"=ifelse(grepl("value",sel_var),"black","grey"),
                             "IBM"="red","ODE"="blue","ODE_adj"="darkgreen")) +
  scale_color_manual(values=c("ONS"=ifelse(grepl("value",sel_var),"black","grey"),
                              "IBM"="red","ODE"="blue","ODE_adj"="darkgreen"))
p
# SAVE
ggsave(paste0("output/ODEs/demogr/",ifelse(lt_emigr_rate_to_ukborn,"LT_emigr_adj/",""),
              "IBM_ODE_ONS_comp_",sel_var,
              ifelse(log_flag & grepl("value",sel_var),"_log",""),".png"),
       width=44,height=22,units="cm")
}

# 2021 value deviation from data
for (k_sel_var in 1:3) {
sel_var <- c("abs_diff","perc_dev","prop_data")[k_sel_var]
log_flag <- F
ylab_txt <- paste0(sel_var, " (",ifelse(grepl(sel_var,"diff|dev"),"from","of"),
                   " ONS 2021 value", ifelse(grepl("abs_diff",sel_var)," (thous))",")"))
p <- bind_rows( xx_emigr_rate_adj %>% bind_rows() %>% mutate(source="ODE_adj"), 
                ll_ODE_demogr_census %>% bind_rows(), 
                demogr_ONS_IBM )  %>%
  select(Ethnicity,agegroup,ROB,value_2021,source) %>%
  group_by(Ethnicity,agegroup,ROB) %>%
  mutate(abs_diff=value_2021-value_2021[source %in% "ONS"],
         prop_data=value_2021/value_2021[source %in% "ONS"],
         perc_dev=100*(prop_data-1)) %>%
  filter(!source %in% "ONS" & !Ethnicity %in% "White") %>%
ggplot(aes(x=agegroup,y=get(sel_var)/ifelse(sel_var %in% "abs_diff",1e3,1),
             group=source,color=source)) +
  facet_grid(ROB~Ethnicity,scales="free_y") +
  geom_point(size=4,alpha=2/3) + geom_line(linewidth=1/2) +
  scale_color_manual(values=c("IBM"="red","ODE"="blue","ODE_adj"="darkgreen")) +
  geom_hline(yintercept=ifelse(grepl("prop",sel_var),1,0),linewidth=1/2) +
  scale_y_continuous(limits = c(ifelse(grepl("prop",sel_var) & !log_flag,0,NA),NA)) +
  xlab("") + ylab(ylab_txt) + 
  theme_bw() + standard_theme + theme(legend.position="top")
if (grepl("prop",sel_var) & log_flag) {p <- p + scale_y_log10()}
p
# SAVE
ggsave(paste0("output/ODEs/demogr/",ifelse(lt_emigr_rate_to_ukborn,"LT_emigr_adj/",""),
              "IBM_ODE_",sel_var,ifelse(log_flag & grepl("prop",sel_var),"_log",""),"_ONS2021.png"),
       width=44,height=22,units="cm")
}
