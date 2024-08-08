df_vline_post <- (df_mcmc_params %>% filter(ACCEPT))[
                  -(1:l_mcmc_loop$n_burn_in),c(l_mcmc_loop$fit_col_names,"ACCEPT")] %>%
  select(!contains("LLH")) %>% 
  mutate(`1/σ_S`=1/slowprogr_baseval,`1/σ_F`=1/sigma_F) %>% 
  select(!c(slowprogr_baseval,sigma_F)) %>%
  pivot_longer(!ACCEPT) %>% 
  group_by(name) %>% summarise(mean=mean(value)) %>%
  mutate(name=factor(name,levels=c("1/σ_F","1/σ_S",
                                   setdiff(l_mcmc_loop$fit_col_names,"slowprogr_baseval"))))

df_vline_prior <- df_mcmc_params[1,l_mcmc_loop$fit_col_names] %>% 
  mutate(n=1,`1/σ_S`=1/slowprogr_baseval,`1/σ_F`=1/sigma_F) %>% 
  select(!c(slowprogr_baseval,sigma_F)) %>% # select(!contains("sigma")) %>% 
  pivot_longer(!n) %>%
  mutate(name=factor(name,levels=c("1/σ_F","1/σ_S",
                                   setdiff(l_mcmc_loop$fit_col_names,"slowprogr_baseval"))))

# PLOT
(df_mcmc_params %>% filter(ACCEPT))[-(1:l_mcmc_loop$n_burn_in),] %>% 
  select(!c(LLH_sum,post_LLH,ACCEPT)) %>%
  mutate(`1/σ_S`=1/slowprogr_baseval,
         `1/σ_F`=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(slowprogr_baseval,sigma_F)) %>%
  # select(!contains("exp_last")) %>%
  select(!contains("LLH")) %>%
  pivot_longer(!n_it) %>%
  filter(name %in% c("1/σ_F","1/σ_S",
                     setdiff(l_mcmc_loop$fit_col_names,"slowprogr_baseval"))) %>%
  mutate(name=factor(name,levels=c("1/σ_F","1/σ_S",
                  setdiff(l_mcmc_loop$fit_col_names,"slowprogr_baseval") ))) %>%
ggplot() + facet_wrap(~name,scales="free_x",ncol = 4) +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  geom_vline(data=df_vline_prior,aes(xintercept=value,color="prior")) +
  geom_vline(data=df_vline_post,aes(xintercept=mean,color="mean of \nposterior")) +
  scale_y_continuous(expand=expansion(mult=c(1/100,1/20))) +
  scale_color_manual(values=c("prior"="blue","mean of \nposterior"="red")) + labs(color="") +
  xlab("") + theme_bw() + joint_CoB_UK_params$standard_theme + theme(legend.position = "top")

rm(list = c("df_vline_post","df_vline_prior"))