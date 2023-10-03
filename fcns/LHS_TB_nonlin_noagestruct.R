### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# sensitivity analysis (for variables identified in R0 sensit analysis)
# by LATIN HYPERCUBE SAMPLING

sensit_params <- setdiff(unique((df_R0_param_scan %>% group_by(parname) %>% 
                                   filter((max(R0)/min(R0))>1.1))$parname),"mu")
# Latin Hypercube Sampling
n_lhs <- 1e3
LHS_params <- randomLHS(n=n_lhs, k = length(sensit_params))
colnames(LHS_params) <- sensit_params
# rescale (sampling on log-scale, from 2^(-3) to 2^3)
for (k_lhs in 1:ncol(LHS_params)) {
  if (!colnames(LHS_params)[k_lhs] %in% c("alpha","prop_L_f","prop_pulm")) {
    par_val <- params_TB_nonlin_noagestruct[colnames(LHS_params)[k_lhs]]
    LHS_params[,k_lhs] <- par_val*2^qunif(LHS_params[,k_lhs], min=-3, max=3)
  } 
}

# LHS_params %>% data.frame() %>% mutate(n=1:nrow(LHS_params)) %>% pivot_longer(!n) %>%
#   ggplot() + geom_histogram(aes(x=ifelse(name %in% c("alpha","prop_L_f","prop_pulm"),value,log2(value)))) +
#   facet_wrap(~name,scales = "free_x") + theme_bw()

# scan and calculate
for (k_lhs in 1:nrow(LHS_params)) {
  if (k_lhs==1) {stat_sols=list(); k_R0=0; R0_vals=c(); messages<-c()}
  param_vect <- params_TB_nonlin_noagestruct
  param_vect[colnames(LHS_params)] <- LHS_params[k_lhs,]
  # calculate R0 (otherwise DFE is at S=100%)
  l_F_V_matr_sub <- fcn_F_V_matrices(F_matr_rows_sym,V_matr_rows_sym,param_vect,inf_vars)
  NGM_subs <- l_F_V_matr_sub$F_matr %*% inv(l_F_V_matr_sub$V); R0_val <- max(eigen(NGM_subs)$values)
  if (R0_val>1 & R0_val<5){
    k_R0=k_R0+1
    # calculate steady state
    sol_guess <- end_state_ODE # rep(0,length(varnames_all)); names(sol_guess) <- varnames_all
    # solve equation
    sol_full <- nleqslv(x=sol_guess, fn=TB_nonlin_noagestruct_algebr, jac=NULL, param_vect)
    stat_sols[[k_R0]] <- c(sol_full$x,R0=R0_val,k_par=k_lhs)
    messages[k_R0] <- sol_full$message
    message(paste0(k_R0," valid param sets out of ",k_lhs," attempted"))
  }
}

View(stat_sols %>% bind_rows() %>% data.frame() %>% mutate(N_t=rowSums(across(where(is.numeric)))) %>% 
       mutate_if(is.numeric, round, 1)      )

df_lhs <- stat_sols %>% bind_rows() %>% data.frame() %>% 
  mutate(inf_vars=rowSums(across(where(is.numeric)))-(S+k_par+R0)) %>%
  filter(inf_vars>0.1) %>% select(!inf_vars) %>%
  mutate(N_t=rowSums(across(where(is.numeric)))) %>%
  pivot_longer(!c(k_par,N_t,R0)) %>% mutate(prop_pop=value/N_t)

# R0 vs stat values
df_r0_lhs_plot <- df_lhs %>% mutate(name=factor(name,levels=varnames_all),
                                    categ=factor(case_when(grepl("L_",name) ~ "latent",
                                                           grepl("pre",name) ~ "preclinical",
                                                           grepl("P_u|EP_u",name) ~ "clinical-untreated",
                                                           grepl("P_tr|EP_tr",name) ~ "clinical-treated",
                                                           grepl("R_",name) ~ "recovered",
                                                           TRUE ~ "S"), 
                                                 levels=c("S","latent","preclinical",
                                                          "clinical-untreated","clinical-treated","recovered")) ) %>%
  group_by(categ) %>% mutate(rank_categ=as.numeric(factor(name)))
# plot
df_r0_lhs_plot %>%
  ggplot(aes(x=R0,y=prop_pop,color=factor(rank_categ),fill=factor(rank_categ))) + 
  geom_point(alpha=1/2) + geom_smooth(alpha=1/20) +
  facet_wrap(~categ,scales="free_y") + 
  # geom_label(data=df_r0_lhs_plot %>% group_by(name,categ,rank_categ) %>% summarise(prop_pop=median(prop_pop)),
  #   aes(x=ifelse(rank_categ==1,1.2,6),y=prop_pop,label=name),size=6,alpha=1/2,fill="white") + # color="black",
  scale_color_manual(values = c("blue","red")) + scale_fill_manual(values = c("blue","red")) + scale_y_log10() + 
  ylab("proportion population") + theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave(paste0("output/ODE_tests/LHS/R0_state_vars.png"),width=28,height=15,units="cm")

# parameters vs stat var values
for (k_par_plot in 1:length(sensit_params)) {
  LHS_plot_by_param <- left_join(df_lhs, LHS_params %>% data.frame() %>% mutate(k_par=row_number()) ) %>%
    pivot_longer(!c(R0,k_par,N_t,name,value,prop_pop),names_to = "parname",values_to = "parvalue") %>%
    relocate(c(parname,parvalue),.before = name) %>%
    mutate(name=factor(name,levels=varnames_all),
           categ=factor(case_when(grepl("L_",name) ~ "latent",
                                  grepl("pre",name) ~ "preclinical",
                                  grepl("P_u|EP_u",name) ~ "clinical-untreated",
                                  grepl("P_tr|EP_tr",name) ~ "clinical-treated",
                                  grepl("R_",name) ~ "recovered",
                                  TRUE ~ "S"), 
                        levels=c("S","latent","preclinical",
                                 "clinical-untreated","clinical-treated","recovered")) ) %>%
    group_by(categ) %>% mutate(rank_categ=as.numeric(factor(name))) %>%
    filter(parname %in% sensit_params[k_par_plot]) 
  #
  xx <- LHS_plot_by_param %>% group_by(name,categ) %>% filter(parname %in% sensit_params[k_par_plot]) %>%
    summarise(prop_pop=median(prop_pop),rank_categ=unique(rank_categ),
              parvalue=ifelse(rank_categ==1,max(1.1*min(parvalue),0.1),max(parvalue)*0.9)) %>%
    mutate(parvalue=ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),parvalue,log2(parvalue)))
  # plot
  LHS_plot_by_param %>% rowwise() %>%
    mutate(parvalue=ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),parvalue,log2(parvalue))) %>%
    ggplot(aes(x=parvalue, # 
               y=prop_pop,color=factor(rank_categ))) + geom_point(alpha=1/5) + 
    geom_smooth(method=lm) + #add linear trend line
    facet_wrap(~categ,scales="free") + 
    geom_text(data=xx, aes(x=parvalue,y=prop_pop,label=as.character(name)),size=6) +
    scale_color_manual(values = c("blue","red")) + scale_y_log10() + 
    xlab(paste0(sensit_params[k_par_plot],ifelse(grepl("alpha|prop",sensit_params[k_par_plot]),""," (log2)"))) +
    theme_bw() + standard_theme + theme(legend.position="none") # 
  # save
  ggsave(paste0("output/ODE_tests/LHS/y_log/",sensit_params[k_par_plot],".png"),width=24,height=15,units="cm")
}