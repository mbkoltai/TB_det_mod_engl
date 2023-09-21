# set up as algebraic system too
TB_nonlin_algebr <- function(state, parameters) {
  with(as.list(c(state,parameters)),{
    # force of inf
    beta_norm <- beta/tot_pop
    FoI <- beta_norm*(alpha*preP + P_u)
    new_inf <- S*FoI
    # immigration into susceptible/latent compartments
    immigr_S <- tot_immigr*(1-preval_immigr)
    immigr_L <- tot_immigr*preval_immigr
    # latent testing
    new_L_tests <- r_test_L*(sigma_S*L_s + sigma_F*L_f)
    # latent treatment
    latent_treatment <- tau_L*L_t
    # disease progression: L -> preclinical
    preP_progr <- prop_pulm*(sigma_F*L_f + sigma_S*L_s)
    preEP_progr <- (1-prop_pulm)*(sigma_F*L_f + sigma_S*L_s)
    # testing preclinical P
    preP_testing <- r_test_L*zeta_P*preP
    preP_treatment <- tau_A*preP_t
    # natural recovery: preP, preEP, P, EP -> L
    nat_recov_preP <- phi_pre*preP
    nat_recov_preEP <- phi_pre*preEP
    nat_recov_P_t <- phi_P*P_t
    nat_recov_EP_t <- phi_EP*EP_t
    nat_recov_P_u <- phi_P*P_u
    nat_recov_EP_u <- phi_EP*EP_u
    # clinical: untreated
    P_progr <- zeta_P*preP
    EP_progr <- zeta_EP*preEP
    # clinical: diagnosis
    P_diagn <- delta_P*P_u
    EP_diagn <- delta_EP*EP_u
    # clinical: treatm
    treatm_P <- tau_A*P_t
    treatm_EP <- tau_A*EP_t
    # REINF and RELAPSE
    new_reinf <- theta*R_t*FoI
    new_relapse <- rho*R_l
    
    # ODEs: using the processes above, except for deaths, which we do 1-by-1 in the equations
    dS <- birth + immigr_S - new_inf- mu*S
    # Latent fast progressors
    dL_f <- prop_L_f*immigr_L + 
      prop_L_f*(new_inf + nat_recov_preP + nat_recov_preEP + nat_recov_P_t + nat_recov_EP_t + nat_recov_P_u + nat_recov_EP_u + new_reinf) -
      (sigma_F*(1+r_test_L) + mu)*L_f
    # Latent slow progressors
    dL_s <- (1-prop_L_f)*immigr_L + 
      (1-prop_L_f)*(new_inf+nat_recov_preP+nat_recov_preEP + nat_recov_P_t + nat_recov_EP_t + nat_recov_P_u + nat_recov_EP_u + new_reinf)-
      (sigma_S*(1+r_test_L) + mu)*L_s
    # tested Latent
    dL_t <- new_L_tests - (tau_L + mu)*L_t
    # preclinical stages
    dpreP <- preP_progr - P_progr - preP_testing - nat_recov_preP - mu*preP
    dpreEP <- preEP_progr - EP_progr - nat_recov_preEP - mu*preEP
    # preP tested
    dpreP_t <- preP_testing - preP_treatment - mu*preP_t
    # clinical stages: untreated
    dP_u <- P_progr - P_diagn - nat_recov_P_u - (mu_TB_P_u)*P_u
    dEP_u <- EP_progr - EP_diagn - nat_recov_EP_u - (mu_TB_EP_u)*EP_u
    # clinical stages: treated
    dP_t <- P_diagn + prop_pulm*new_relapse - treatm_P - nat_recov_P_t - (mu_TB_P_t)*P_t
    dEP_t <- EP_diagn + (1-prop_pulm)*new_relapse - treatm_EP - nat_recov_EP_t - (mu_TB_EP_t)*EP_t
    # recovered
    # dR_c <- treatm_P + treatm_EP - R_c*365 - mu*R_c
    # L: relapse-prone, T: completely recovered
    dR_t <- (treatm_P + treatm_EP + latent_treatment + preP_treatment)*(1-p_relapse) - new_reinf - mu*R_t
    dR_l <- (treatm_P + treatm_EP + latent_treatment + preP_treatment)*p_relapse - new_relapse - mu*R_l
    # output derivatives
    c(dS, dL_f, dL_s, dL_t, dpreP, dpreP_t, dpreEP, dP_u, dEP_u, dP_t, dEP_t, dR_t,dR_l)
  })
}

### ### ### ### 
# STEADY STATE solution
# simple example
# dslnex <- function(x) {y <- numeric(2); y[1] <- x[1]^2+x[2]^2-2; y[2] <- exp(x[1]-1)+x[2]^3-2; return(y)}
# nleqslv(x =c(0,0), fn = dslnex)$x
# output of algebr function: TB_nonlin_algebr(state = init_conds,parameters = params)

# c(919340,736,66256,0,826,445,0,26,14,37,20,10459,11)
sol_guess_lowbeta <- c("S"=919340,"L_f"=736,"L_s"=66256,"L_t"=0,"preP"=826,"preEP"=445,"preP_t"=0,
               "P_u"=26,"EP_u"=14,"P_t"=37,"EP_t"=20,"R_t"=10459,"R_l"=11)
# algebr_sol_output <- nleqslv(x=sol_guess, fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)
stat_sol_nonlin <- nleqslv(x=sol_guess_lowbeta, fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)$x
round(stat_sol_nonlin,3)
round(100*stat_sol_nonlin/sum(stat_sol_nonlin),1)

# R0 calc:
# https://colab.research.google.com/drive/1_PFvsiCBAuc6eTo0wfXX91Swgi8u5C2B

# vary beta value
beta_range <- 1.5+((1:100)-1)*0.02
for (k in 1:length(beta_range)) {
  if (!exists("stat_sols")) {stat_sols <- list()}
  if (k==1) {sol_mess<-c()}
  params_TB_nonlin_noagestruct_ODE["beta"] <- beta_range[k]
  if (beta_range[k]<1.89) {sol_guess <- sol_guess_lowbeta} else {sol_guess <- stat_sols[[k-1]]}
  stat_sols[[k]] <- nleqslv(x=sol_guess, fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)$x
  sol_mess[k] <- nleqslv(x=sol_guess, fn=TB_nonlin_algebr, jac=NULL, params_TB_nonlin_noagestruct_ODE)$message
}

round(bind_rows(stat_sols),2) %>% mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum))) %>% View

steady_state_sols <- bind_rows(stat_sols) %>% mutate(beta=beta_range,N=unlist(lapply(stat_sols, sum))) %>%
  select(!c(L_t,preP_t)) %>% filter(P_u>1/1e3) %>%
  pivot_longer(!c(beta,N)) %>% 
  mutate(name=factor(name,levels=varnames_all),perc_pop=100*value/N,
         categ=case_when(grepl("L_",name) ~ "latent",
                         grepl("pre",name) ~ "preclinical",
                         grepl("_u",name) ~ "clinical_untreat",
                         grepl("P_t|EP_t",name) ~ "clinical_treat",
                         grepl("R_",name) ~ "Recovered",
                         TRUE ~ "S"),
         categ=factor(categ,levels=c("S","latent","preclinical","clinical_untreat","clinical_treat","Recovered")))

steady_state_sols %>%
ggplot(aes(x=beta,y=perc_pop,color=name)) +
  geom_line() + geom_point(shape=21) + facet_wrap(~categ,scales = "free_y") +
  geom_text(data=steady_state_sols %>% filter(beta==max(beta)),
            aes(x=0.98*beta,y=perc_pop,label=name),color="black") +
  xlab(expression(beta)) + ylab("% pop") +  # scale_y_log10() +
  theme_bw() + standard_theme + theme(legend.position="none")
# save
ggsave("output/ODE_tests/TB_nonlin_nonagestr_beta_scan.png",width=24,height = 15,units = "cm")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# toy ODE model to test dynamics of competing rates

toy_ODE_comp_rates <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    dx0=-(k1+k2)*x0
    dx1=k1*x0
    dx2=k2*x0
    return(list(c(dx0,dx1,dx2))) 
    })
}
toy_params <- c("k1"=1/20,"k2"=19/20)
toy_model_sol <- ode(y=c("x0"=1,"x1"=0,"x2"=0), times=seq(0,5.5,by=1/10), func=toy_ODE_comp_rates, parms = toy_params) 
hor_l <- data.frame(time=c(0,0),name=c("x1","x2"),
                    value=c(toy_params["k1"]/(toy_params["k1"]+toy_params["k2"]),toy_params["k2"]/(toy_params["k1"]+toy_params["k2"])))

toy_model_sol %>% data.frame() %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value)) + facet_wrap(~name,scales = "free_y") +
  geom_hline(data = hor_l,aes(yintercept=value*(1-1/exp(1))),color="red") +
  theme_bw() + standard_theme
  