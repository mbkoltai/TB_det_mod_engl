# plot immigr sources
all_immigr_sources %>%
  filter(!grepl("Non|cont",region)) %>%
ggplot(aes(x=year,y=value/1e3,color=name)) + 
  geom_line() + geom_point() + facet_wrap(~region,scales="free") +
  xlab("") + ylab(ifelse(grepl("norm",sel_var),"normalised value","thousand ppl")) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(0.3,0.3))) +
  scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
  theme_bw() + standard_theme

# compare to simul
if (F) {
bind_rows(
  all_immigr_sources %>% filter(grepl("Sahara",region) & !grepl("LTIM",name)) %>%
    select(year,value,name),
  data.frame(year=1975:2025,
             value=rowSums(joint_CoB_UK_params$m_inflow_total_volumes),name="simul")) %>%
ggplot(aes(x=year,y=value,color=name,linetype=ifelse(grepl("simul",name),"simul","data"))) + 
  geom_line(linewidth=1) + geom_point(aes(size=ifelse(grepl("Migrant",name),1,NA)),shape=21) +
  scale_linetype_manual(values = c("data"="solid","simul"="dashed")) + 
  scale_x_continuous(breaks = seq.default(1975,2020,by=5)) + scale_y_continuous(limits = c(0,NA)) +
  labs(linetype="",color="",size="") +
  theme_bw() + standard_theme
}
