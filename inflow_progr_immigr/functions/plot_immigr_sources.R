all_immigr_sources %>%
  filter(!grepl("Non|cont",region)) %>%
ggplot(aes(x=year,y=value/1e3,color=name)) + 
  geom_line() + geom_point() + facet_wrap(~region,scales="free") +
  xlab("") + ylab(ifelse(grepl("norm",sel_var),"normalised value","thousand ppl")) +
  scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(0.3,0.3))) +
  scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
  theme_bw() + standard_theme
