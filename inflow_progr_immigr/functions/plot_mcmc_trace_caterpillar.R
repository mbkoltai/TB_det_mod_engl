# PLOT

(df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] %>%
  mutate(n_it=row_number()) %>% # filter(ACCEPT) %>%
  select(!contains("exp_last")) %>% 
  select(!contains("LLH_sum")) %>% select(!contains("prior")) %>%
  pivot_longer(!c(n_it,post_LLH,ACCEPT)) %>% # post_LLH,
  mutate(type=ifelse(grepl("LLH",name),"LLH",name),
         type=ifelse(grepl("foi",type),"foi",type),
    type=factor(type,levels=c("LLH","foi",
                  l_mcmc_loop$fit_col_names[!grepl("foi",l_mcmc_loop$fit_col_names)]) ),
    ethn=factor(ifelse(grepl("foi|LLH",type),gsub(".*\\.", "", name),"JOINT"),
                levels=c("JOINT",names(l_ets_plot_multi_cntr))) ) %>% 
ggplot(aes(x=n_it,y=value,group=name,color=ethn)) + 
  facet_wrap(~type,scales="free_y") +
  geom_line(linewidth=1/3) + # aes(color=grepl("LLH",name)) show.legend=F
  # ggtitle(label=sel_eth_group) + 
  xlab("") + labs(caption=gsub("foi_init.India","\nfoi_init.India",l_mcmc_loop$param_caption),
                  color="") +
  # geom_rect(aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf),fill=NA,color="red") + 
  scale_size_manual(values=c(0,1)) + 
  scale_color_manual(values=c("JOINT"="black",
                              "India"="red","Pakistan"="darkorange",
                              "Bangladesh"="violet","Sub_Saharan_Africa"="blue")) + 
  theme_bw() + standard_theme + theme(legend.position="top")
# theme(panel.border=element_rect(color=ifelse( %in% "post_LLH", "red", 'white'),size=2))
# axis.text.x = element_text(size=4)
