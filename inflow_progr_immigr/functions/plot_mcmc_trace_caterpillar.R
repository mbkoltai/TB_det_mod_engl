# PLOT

(df_mcmc_params %>% filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),] %>%
  mutate(n_it=row_number()) %>% # filter(ACCEPT) %>%
  # select(!contains("exp_last")) %>% 
  select(!contains("LLH_sum")) %>% select(!contains("prior")) %>%
  pivot_longer(!c(n_it,post_LLH,ACCEPT)) %>% # post_LLH,
  filter(name %in% c("1/σ_F","1/σ_S",l_mcmc_loop$fit_col_names,
                     paste0("LLH.",names(l_data$l_ets_plot_multi_cntr)))) %>%
  mutate(type=ifelse(grepl("LLH",name),"LLH",name),
         type=ifelse(grepl("foi_init",type),"foi_init",type),
    type=factor(type,levels=c("LLH","foi_init",
                  l_mcmc_loop$fit_col_names[!grepl("foi_init",l_mcmc_loop$fit_col_names)]) ),
    ethn=factor(ifelse(grepl("foi_init|LLH",type),gsub(".*\\.", "", name),"JOINT"),
                levels=c("JOINT",names(l_data$l_ets_plot_multi_cntr))) ) %>% 
ggplot(aes(x=n_it,y=value,group=name,color=ethn)) + 
  facet_wrap(~type,scales="free_y") +
  geom_line(linewidth=1/3) + # aes(color=grepl("LLH",name)) show.legend=F
  # ggtitle(label=sel_eth_group) + 
  xlab("") + labs(caption=gsub("foi_init.India","\nfoi_init.India",
        gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
          l_mcmc_loop$param_caption)),color="") +
  # geom_rect(aes(xmin=-Inf,xmax=Inf,ymin=-Inf,ymax=Inf),fill=NA,color="red") + 
  scale_size_manual(values=c(0,1)) + 
  scale_color_manual(values=c("JOINT"="black",
                              "India"="red","Pakistan"="darkorange",
                              "Bangladesh"="violet","Sub_Saharan_Africa"="blue")) + 
  ylab("") + theme_bw() + joint_CoB_UK_params$standard_theme + theme(legend.position="top")
