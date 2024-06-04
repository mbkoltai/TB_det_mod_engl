(df_mcmc_params %>% filter(ACCEPT))[-(1:n_burn_in),] %>% 
  select(!c(LLH_sum,post_LLH,ACCEPT)) %>%
  mutate(`1/σ_S`=1/sigma_S_baseval,
         `1/σ_F`=1/sigma_F,
         n_it=row_number()) %>% 
  select(!c(sigma_S_baseval,sigma_F)) %>%
  select(!contains("exp_last")) %>%
  select(!contains("LLH")) %>%
  pivot_longer(!n_it) %>%
ggplot() + facet_wrap(~name,scales="free_x") +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/3) +
  geom_vline(data=df_mcmc_params[1,l_mcmc_loop$fit_col_names] %>% 
               mutate(n=1,`1/σ_S`=1/sigma_S_baseval,`1/σ_F`=1/sigma_F) %>% 
               select(!contains("sigma")) %>% pivot_longer(!n),
             aes(xintercept=value,color="prior")) +
  geom_vline(data=(df_mcmc_params %>% 
                     filter(ACCEPT))[-(1:n_burn_in),c(l_mcmc_loop$fit_col_names,"ACCEPT")] %>%
               mutate(`1/σ_S`=1/sigma_S_baseval,`1/σ_F`=1/sigma_F) %>% 
               select(!c(sigma_S_baseval,sigma_F)) %>%
               pivot_longer(!ACCEPT) %>% group_by(name) %>% summarise(mean=mean(value)),
             aes(xintercept=mean,color="mean of \nposterior")) +
  scale_y_continuous(expand=expansion(mult=c(1/100,1/20))) +
  scale_color_manual(values = c("prior"="blue","mean of \nposterior"="red")) + labs(color="") +
  xlab("") + theme_bw() + standard_theme # scale_x_log10() 
