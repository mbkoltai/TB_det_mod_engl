p_post_sample_t_since_imm <- bind_rows(
  # model
  lapply(1:length(list_incid_age_tfrom_imm), function(x)
    list_incid_age_tfrom_imm[[x]] %>% mutate(iter=x) ) %>% 
    bind_rows() %>% # incid_age_tfrom_imm
    group_by(n_t_5yr,year,iter) %>%
    summarise(value=sum(value),type="model"),
  # data
l_ets_plot$df_ets_plot %>% group_by(n_t_5yr,year) %>%
    summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% unique(l_ets_plot$df_ets_plot$year) ) %>%
ggplot(aes(x=n_t_5yr,y=value,color=type,group=iter)) +
  facet_wrap(~year,scales = "free_y") + # 
  geom_line(aes(linewidth=type),alpha=1/2) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(0,1/10)) + 
  scale_size_manual(values=c(2,0)) +
  scale_color_manual(values=c("red","black")) +
  xlab("yrs since entry") + ylab("n cases") + 
  scale_x_continuous(breaks = (0:6)*10) +
  ggtitle(label=sel_eth_group,subtitle=paste0("LLH=",
          round(mean(unlist((df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),][n_samples$n_random,"post_LLH"]))))) + 
  labs(color="",linewidth="",size="",caption=param_caption) +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9))
# show plot
if (log_flag) { p_post_sample_t_since_imm <- p_post_sample_t_since_imm + scale_y_log10() }
p_post_sample_t_since_imm
