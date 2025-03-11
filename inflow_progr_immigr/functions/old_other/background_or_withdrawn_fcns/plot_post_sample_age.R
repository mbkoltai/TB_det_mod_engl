p_post_sample_age <- bind_rows(
  lapply(1:length(list_incid_age_tfrom_imm), function(x)
    list_incid_age_tfrom_imm[[x]] %>% mutate(iter=x) ) %>% 
    bind_rows() %>% # incid_age_tfrom_imm %>%
    group_by(age,year,iter) %>%
    summarise(value=sum(value),type="model"),
l_ets_plot$df_ets_plot %>% group_by(age,year) %>%
    summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% unique(ETS_total_TB_cases_aggr$year) ) %>% 
ggplot(aes(x=age,y=value,color=type,group=interaction(type,iter))) + facet_wrap(~year) +
  geom_line(aes(linewidth=type),alpha=1/3) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(1/10,1/5)) + scale_size_manual(values=c(2,0)) +  
  scale_color_manual(values=c("red","black")) +
  xlab("") + ylab("n cases") + 
  ggtitle(label=sel_eth_group,subtitle=paste0("LLH=",
      round(mean(unlist((df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),][n_samples$n_random,"post_LLH"])))) ) +
  labs(color="",linewidth="",size="",caption=param_caption) + 
  theme_bw() + standard_theme + # scale_y_log10() +
  theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10))
if (log_flag) { p_post_sample_age <- p_post_sample_age + scale_y_log10() }

p_post_sample_age
