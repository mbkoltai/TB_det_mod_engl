p_model_data <- bind_rows(
  # model
    incid_age_tfrom_imm %>%
    group_by(n_t_5yr,year) %>%
    summarise(value=sum(value),type="model"),
  # data
  df_ets_plot %>% group_by(n_t_5yr,year) %>%
    summarise(value=sum(value),type="ETS") ) %>%
  filter(year %in% c(2006:2018)) %>%
ggplot(aes(x=n_t_5yr,y=value,color=type)) +
  facet_wrap(~year,scales = "free_y") + # 
  geom_line(aes(linewidth=type)) + 
  geom_point(aes(size=type),alpha=1/2) + 
  scale_linewidth_manual(values=c(0,1/2)) + 
  scale_size_manual(values=c(2,3/4)) +
  scale_color_manual(values=c("red","black"))  +
  xlab("yrs since entry") + ylab("n cases") + labs(color="",linewidth="",size="") +
  ggtitle(label=sel_eth_group,
          subtitle=paste0(paste0(fit_params,"=",
                                 signif(unlist(cntr_orig_params[fit_params]),digits=2) ), collapse=",")) +
  theme_bw() + standard_theme + theme(axis.text.y=element_text(size=9))

if (log_flag) { p_model_data <- p_model_data + scale_y_log10() }

p_model_data