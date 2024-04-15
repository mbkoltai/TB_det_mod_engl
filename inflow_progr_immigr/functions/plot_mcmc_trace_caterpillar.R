(df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] %>%
  mutate(n_it=row_number()) %>%
  # filter(ACCEPT) %>%
  pivot_longer(!c(n_it,LLH,ACCEPT)) %>% # post_LLH,
  ggplot(aes(x=n_it,y=value,group=1)) + facet_wrap(~name,scales="free_y") +
  geom_line(linewidth=1/3) + # geom_point(aes(color=ACCEPT,size=ACCEPT),alpha=3/4) +
  scale_color_manual(values=c(NA,"red")) + scale_size_manual(values=c(0,1)) +
  ggtitle(label=sel_eth_group) + labs(caption=param_caption) +
  theme_bw() + standard_theme # + theme(axis.text.x = element_text(size=4))
