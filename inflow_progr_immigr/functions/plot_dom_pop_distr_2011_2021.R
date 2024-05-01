# plot age distrib in 2011&2021 - simuls vs ONS censuses



left_join( pop_age_tfrom_imm %>%
                select(!c(age_5yr)) %>% group_by(age,time) %>%
                summarise(value=sum(value)) %>%
                mutate(year=time+joint_CoB_UK_params$data_start_year) %>%
                filter(year %in% c(2011,2021)) %>% rename(simul=value),
            bind_rows( 
              ons_2011_ethn_age_ROB %>% mutate(year=2011),
              ons_2021_ethn_age_ROB %>% mutate(year=2021)) %>%
              mutate(Ethnicity=ifelse(grepl("Africa",sel_eth_group),
                                     gsub("-","_",Ethnicity),Ethnicity)) %>%
              filter(grepl(sel_eth_group,Ethnicity) & grepl("foreign",ROB)) %>%
              mutate(age=unique(pop_age_tfrom_imm$age)[as.numeric(agegroup)]) %>%
              rename(ONS=value) ) %>% 
  pivot_longer(c(simul,ONS)) %>% 
  # mutate(age=factor(gsub(",","-\n",age),levels=unique(gsub(",","-\n",age)))) %>%
ggplot(aes(x=age,y=value/1e3,color=name,group=name)) + # ,fill=name
  facet_wrap(~year) + # ,scales="free_y"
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
  labs(fill="",shape="",color="",size="",alpha="",
       caption = paste0(ifelse(flag_imm_scaling,paste0("scale_inflow: ",scale_start_yr),"noscale"),", ",
                        ifelse(flag_initcond_adj,"","NO "),"init.cond.adj." )) +
  ggtitle(sel_eth_group) +
  theme_bw() + standard_theme +
  theme(legend.position="top",legend.text=element_text(size=16),
        strip.text.x=element_text(size=20),plot.title=element_text(size=20),
        axis.text.x=element_text(size=18), # angle=0,
        axis.text.y=element_text(size=18))

if (F) {
  paste0(folder_path,sel_eth_group,"/pop_distrib_simul_ONS_2011_2021",
         ifelse(flag_initcond_adj,"_initcondCORR",""),
         ifelse(flag_imm_scaling,paste0("_inflowscale",scale_start_yr),""),".png") %>% 
  ggsave(width=44,height=22,units="cm")
}
