# analytical deriv at https://colab.research.google.com/drive/1XKFUmNlrkUwRHaEEyVZqcB5_raWmUCQ7

# topology C
par_input = list(d_FS=0.872,sigma_F=0.08,sigma_S=1/1600,mu=1/80,t=seq.default(0,100,length.out = 1001))
Ls_Lf_dyn = with(data = par_input,
     expr = list(L_s=(d_FS/((d_FS + sigma_F - sigma_S)))*(exp(-t*(mu + sigma_S)) - exp(-t*(d_FS + mu + sigma_F))),
                 L_f=exp(-t*(d_FS + mu + sigma_F))) ) 

data.frame(t=par_input$t,incid_slow=cumsum(par_input$sigma_S*Ls_Lf_dyn$L_s), 
                         incid_F=cumsum(par_input$sigma_F*Ls_Lf_dyn$L_f))  %>%
  pivot_longer(!t) %>% filter(t<80) %>%
ggplot(aes(x=t,y=value,color=name)) + geom_line() + theme_bw() # 


# topology F
Ls_Lf_dyn_structF = with(data = par_input,
                 expr = list(L_f=0.1*exp(-t*(mu + sigma_F)),
                             L_s=0.9*exp(-t*(mu + sigma_S))) )

bind_rows(
  data.frame(t=par_input$t,
           cumul_incid_slow=cumsum(par_input$sigma_S*Ls_Lf_dyn_structF$L_s)/10, 
           cumul_incid_fast=cumsum(par_input$sigma_F*Ls_Lf_dyn_structF$L_f)/10,
           model="struct F (bifurcation at inf)") %>% 
    mutate(log10_ratio_fast_to_slow=log10(cumul_incid_fast/cumul_incid_slow)),
  data.frame(t=par_input$t,
             cumul_incid_slow=cumsum(par_input$sigma_S*Ls_Lf_dyn$L_s)/10, 
             cumul_incid_fast=cumsum(par_input$sigma_F*Ls_Lf_dyn$L_f)/10,
           model="struct C (bifurcation from Lf)") %>%
  mutate(log10_ratio_fast_to_slow=log10(cumul_incid_fast/cumul_incid_slow)) ) %>% 
  pivot_longer(!c(t,model)) %>% filter(t<80) %>% 
  mutate(categ=ifelse(grepl("ratio",name),"log10ratio","statevar")) %>%
ggplot(aes(x=t,y=value,color=name)) + 
  geom_line(linewidth=1.1) + facet_grid(categ~model,scales = "free_y") +
  theme_bw() + standard_theme
# save
ggsave("output/ODE_tests/slow_fast_progr_test.png",width=28,height=20,units="cm")
