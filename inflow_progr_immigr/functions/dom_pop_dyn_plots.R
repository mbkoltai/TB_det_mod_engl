# create dataframe
pp_dom_pop_dyn <- pop_age_tfrom_imm %>% select(!c(age_5yr)) %>%
  group_by(age,time) %>% summarise(value=sum(value)) %>%
  mutate(year=time+joint_CoB_UK_params$data_start_year,
         col_val=ifelse(year %in% c(2011,2021),1/4,NA)) %>% rowwise() %>%
  mutate(row_max=c(55,155,90,35)[ceiling(as.numeric(age)/5)]) %>%
  filter(year<2022) %>% #  & year>1980
ggplot(aes(x=year,y=value/1e3)) + 
  facet_wrap(~age,scales="free_y") + 
  geom_line() + geom_point(aes(size=col_val),color="darkgrey",show.legend=F) +
  geom_point(aes(y=row_max),color=NA,show.legend=F) + 
  geom_point(data=bind_rows( ons_2011_ethn_age_ROB %>% mutate(year=2011),
                             ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
               filter(grepl(sel_eth_group,Ethnicity) & grepl("foreign",ROB)) %>%
               mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]),
             color="red",size=3,alpha=2/3) +
  scale_size_continuous(limits=c(0,3)) + ggtitle(paste0("foreign-born", sel_eth_group)) +
  scale_y_continuous(limits = c(0,NA)) +
  xlab("") + ylab("thousands") + theme_bw() + standard_theme
if (F) {
  ggsave(paste0("output/inflow_progr_immigr/model_inputs/",sel_eth_group,
                "_pp_dom_pop_dyn.png"),width=44,height=22,units="cm")
}

pp_dom_pop_distr <- left_join( pop_age_tfrom_imm %>%
             select(!c(age_5yr)) %>% group_by(age,time) %>%
             summarise(value=sum(value)) %>%
             mutate(year=time+joint_CoB_UK_params$data_start_year) %>%
             filter(year %in% c(2011,2021)) %>% rename(simul=value),
           bind_rows( ons_2011_ethn_age_ROB %>% mutate(year=2011),
                      ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
             filter(grepl(sel_eth_group,Ethnicity) & grepl("foreign",ROB)) %>%
             mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
             rename(ONS=value) ) %>% 
  pivot_longer(c(simul,ONS)) %>% 
  # mutate(age=factor(gsub(",","-\n",age),levels=unique(gsub(",","-\n",age)))) %>%
ggplot(aes(x=age,y=value/1e3,color=name,group=name)) + # ,fill=name
  facet_wrap(~year,scales="free_y") +
  # geom_bar(stat="identity",position="dodge",color="black",linewidth=1/3,alpha=1/2) +
  geom_line(show.legend=F) + 
  geom_point(aes(size=name,shape=name,fill=name,alpha=name)) + 
  scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(1/5,4))) +
  xlab("") + ylab("thousands") + 
  scale_color_manual(values = c("red","black")) + 
  scale_fill_manual(values=c("red","grey")) +
  scale_alpha_manual(values=c(1/2,1)) +
  scale_size_manual(values=c("ONS"=5,"simul"=3)) + 
  scale_shape_manual(values=c("ONS"=19,"simul"=21)) +
  labs(fill="",shape="",color="",size="",alpha="") + 
  theme_bw() + standard_theme +
  theme(legend.position="top",legend.text=element_text(size=19),
        strip.text.x=element_text(size=20),
        axis.text.x=element_text(size=18), # angle=0,
        axis.text.y=element_text(size=18))
if (F) {
  ggsave(paste0("output/inflow_progr_immigr/model_inputs/",sel_eth_group,
                "_pp_dom_pop_distr.png"),width=44,height=22,units="cm")
}
