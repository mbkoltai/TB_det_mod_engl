# PLOT

(df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] %>%
  mutate(n_it=row_number()) %>% # filter(ACCEPT) %>%
  pivot_longer(!c(n_it,LLH,ACCEPT)) %>% # post_LLH,
  mutate(name=factor(name,levels=c("post_LLH",fit_params)) ) %>% # name_frame=ifelse(grepl("LLH",name),1,NA)
ggplot(aes(x=n_it,y=value,group=1)) + facet_wrap(~name,scales="free_y") +
  geom_line(aes(color=grepl("LLH",name)),linewidth=1/3,show.legend=F) + # geom_point(aes(color=ACCEPT,size=ACCEPT),alpha=3/4) +
  ggtitle(label=sel_eth_group) + labs(caption=param_caption) +
  # geom_rect(aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf),fill=NA,color="red") + 
  scale_color_manual(values=c(NA,"red")) + scale_size_manual(values=c(0,1)) +
  theme_bw() + standard_theme # + 
  # theme(panel.border=element_rect(color=ifelse( %in% "post_LLH", "red", 'white'),size=2))
# axis.text.x = element_text(size=4)
