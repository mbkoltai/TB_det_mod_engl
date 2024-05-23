# plot immigr trend
flag_imm_plot=T
if (flag_imm_plot) {
  flag_imm_plot="sim"
  source("inflow_progr_immigr/functions/plot_immigr_sources.R",print.eval=T)
  if (F) {
  # save
  paste0(folder_path,sel_eth_group,"/tot_immigr_trend_data_sim",
         ifelse(flag_imm_scaling,paste0("_scalingfrom",scale_start_yr),
                "_noinflowscale"),".png") %>% ggsave(width=44,height=22,units="cm")}
}