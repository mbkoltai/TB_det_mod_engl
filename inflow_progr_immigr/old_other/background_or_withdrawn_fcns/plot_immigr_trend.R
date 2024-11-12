# plot immigr trend
# if (flag_imm_plot) {
  # flag_imm_plot="sim"
  # plot immigr sources
  if (grepl("data",flag_imm_plot)) {
    joint_CoB_UK_params$all_immigr_sources %>%
      filter(!grepl("Non|cont",region) & grepl(joint_CoB_UK_params$sel_eth_group,region)) %>%
      ggplot(aes(x=year,y=value/1e3,color=name)) + 
      geom_line() + geom_point() + facet_wrap(~region,scales="free") +
      xlab("") + ylab("thousand ppl") + # ifelse(grepl("norm",sel_var),"normalised value",)
      scale_y_continuous(limits=c(0,NA),expand=expansion(add=c(0.3,0.3))) +
      scale_x_continuous(breaks=1975+(0:9)*5,expand=expansion(0.01,0.01)) +
      theme_bw() + standard_theme
  } else  {
    # compare to simul
    # bind_rows() 
    
joint_CoB_UK_params$all_immigr_sources %>% 
      filter(grepl(ifelse(grepl("Sah",joint_CoB_UK_params$sel_eth_group),"Sahara",
                          joint_CoB_UK_params$sel_eth_group),region)) %>%
      select(year,value,name)  %>%
ggplot(aes(x=year,y=value/1e3,color=name,linetype=ifelse(grepl("simul",name),"simul","data"))) + 
      geom_line(linewidth=1) + 
      geom_point(aes(size=ifelse(grepl("Migrant",name),1/3,NA)),shape=21,show.legend = F) +
      geom_line(data=data.frame(
        year=joint_CoB_UK_params$data_start_year+(0:(nrow(joint_CoB_UK_params$m_inflow_total_volumes)-1)),
        value=rowSums(joint_CoB_UK_params$m_inflow_total_volumes),
        name="simul"),color="black") +
      # scale_linetype_manual(values = c("data"="solid","simul"="dotted")) + 
      scale_x_continuous(breaks=seq.default(joint_CoB_UK_params$data_start_year,2020,by=5),
                         expand=expansion(mult=0.01,add=0)) + 
      scale_y_continuous(limits=c(0,NA)) + ggtitle(joint_CoB_UK_params$sel_eth_group) +
      xlab("") + ylab("thousand ppl") + 
      labs(linetype="",color="",size="",
           caption=ifelse(joint_CoB_UK_params$flag_imm_scaling,
                paste0("inflow scaling from ",scale_start_yr),"no scaling") ) +
      theme_bw() + standard_theme
  }
  
  
  if (F) {
  # save
  paste0(folder_path,joint_CoB_UK_params$sel_eth_group,"/tot_immigr_trend_data_sim",
         ifelse(joint_CoB_UK_params$flag_imm_scaling,paste0("_scalingfrom",scale_start_yr),
                "_noinflowscale"),".png") %>% ggsave(width=44,height=22,units="cm")}
# }