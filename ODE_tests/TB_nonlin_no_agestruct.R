### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# nonlinear version

lapply(c("deSolve","tidyverse","zoo","nleqslv"), library, character.only=T)

TB_nonlin_noagestruct_ODE <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    # force of inf
    beta_norn <- beta/tot_pop
    FoI <- beta_norn*(alpha*preP + P_u)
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
    # progression from L_s vs L_f
    preclinical_from_L_s <- sigma_S*L_s
    preclinical_from_L_f <- sigma_F*L_f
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
      prop_L_f*(new_inf + nat_recov_preP + nat_recov_preEP + 
                  nat_recov_P_t + nat_recov_EP_t + nat_recov_P_u + nat_recov_EP_u + new_reinf) -
      (sigma_F*(1+r_test_L) + mu)*L_f
    # Latent slow progressors
    dL_s <- (1-prop_L_f)*immigr_L + 
      (1-prop_L_f)*(new_inf+nat_recov_preP+nat_recov_preEP + 
                      nat_recov_P_t + nat_recov_EP_t + nat_recov_P_u + nat_recov_EP_u + new_reinf)-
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
    
    all_clin_recovs <- (treatm_P + treatm_EP)
    # output derivatives
    return(list(c(dS, dL_f, dL_s, dL_t, dpreP, dpreP_t, dpreEP, dP_u, dEP_u, dP_t, dEP_t, dR_t,dR_l,
                  new_inf,new_L_tests,
                  preclinical_from_L_s,preclinical_from_L_f,preP_progr,preEP_progr,
                  P_progr,EP_progr,P_diagn,EP_diagn,
                  all_clin_recovs,new_reinf,new_relapse)))
  })
}

# variable names in order
varnames_all <- c("S","L_f","L_s","L_t","preP","preEP","preP_t","P_u","EP_u","P_t","EP_t","R_t","R_l")
# input parameters
mort_rate <- 0.01; birth_rate <- 1e4; tot_imm_rate <- 0; N_t <- (birth_rate+tot_imm_rate)/mort_rate
params_TB_nonlin_noagestruct_ODE <- c(
            "birth"=birth_rate,
            "tot_immigr"=tot_imm_rate,
            # target pop size
            "tot_pop"=N_t,
            # FoI terms
            "beta"=1.1, "alpha"=1/2,
            # prevalence of latent TB in immigrants
            "preval_immigr"=1/5,
            # mortality rates
            "mu"=mort_rate, 
            "mu_TB_P_u"=2/10, "mu_TB_EP_u"=2/10,
            "mu_TB_P_t"=2/10, "mu_TB_EP_t"=2/10,
            # proportion fast progressor
            "prop_L_f"=0.1,
            # Latent -> preclin progr rate
            "sigma_S"=1/1e3,"sigma_F"=1/10,
            # prop pulmnary disease
            "prop_pulm"=0.65,
            # testing rate of preclinical and latent
            "r_test_L"=0,
            # preclin -> clin disease progression rate
            "zeta_P"=1/10, "zeta_EP"=1/10,
            # natural recovery rates from preclin and clin disease
            "phi_pre"=1/1e4, "phi_P"=1/1e4, "phi_EP"=1/1e4,
            # diagnosis rate (1/4 yr)
            "delta_P"=3, "delta_EP"=3,
            # treatment
            "tau_A"=2, "tau_L"=3,
            # suscept to reinfection
            "theta"=1/3,
            # relapse
            "rho"=1/2,
            # % relapse-prone of recoveries
            "p_relapse"=5/100)

# INITIAL conditions
# init_susc <- 1e6; init_inf <- 100; init_conds <- c("S"=init_susc-init_inf,"L"=init_inf,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=0)
# c("S"=0.677,"L"=0.047,"pP"=0.071,"pEP"=0.071,
#                "P"=0.036,"EP"= 0.036,"R"=0.063,"P_incid"=0,"EP_incid"=0)*1e6
#
I_init <- 10
init_cond_statevars <- c("S"=N_t-I_init,"L_f"=I_init,"L_s"=0,"L_t"=0,
                              "preP"=0,"preP_t"=0,"preEP"=0,"P_u"=0,"EP_u"=0,
                              "P_t"=0,"EP_t"=0,"R_t"=0,"R_l"=0)
init_incid <- c("new_inf"=0,"new_L_tests"=0,"preclinical_from_L_s"=0,"preclinical_from_L_f"=0,
                "preP_progr"=0,"preEP_progr"=0,"P_progr"=0,"EP_progr"=0,
                "P_diagn"=0,"EP_diagn"=0,"all_clin_recovs"=0,"new_reinf"=0,"new_relapse"=0)

params_TB_nonlin_noagestruct_ODE["beta"] <- 2.21
# solve as ODE
solution_nonlin_ODE <- ode(y=list(c(init_cond_statevars,init_incid),c(end_state,init_incid))[[1]],
                       times=seq(0,5e3,by=1/12), func=TB_nonlin_noagestruct_ODE, parms=params_TB_nonlin_noagestruct_ODE)

# last state of simul
end_state <- solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all]
round(end_state,1)
# final popul size (MILLION)
sum(solution_nonlin_ODE[nrow(solution_nonlin_ODE),varnames_all])/1e6
# as % of total popul
# round(100*init_cond_statevars/sum(init_cond_statevars),1)
round(100*end_state/sum(end_state),2)

# compartm dynamics
solution_nonlin_ODE %>% as.data.frame() %>% filter(time %% 1==0) %>% pivot_longer(!time) %>% 
  filter(name %in% setdiff(varnames_all,c("L_t","preP_t","S"))) %>% #  & time<1e2
  mutate(name=factor(name,levels=setdiff(varnames_all,c("L_t","preP_t")))) %>% # ,value=value+1
ggplot(aes(x=time,y=value,color=name)) + geom_line() + facet_wrap(~name,scales="free_y") + # ,scales="free_y" # + scale_y_log10()
  ylab("# individuals") + theme_bw() # + scale_y_log10()

# popul size dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>% 
  filter(name %in% varnames_all) %>% #  & time<300
  group_by(time) %>% summarise(value=sum(value)) %>%
ggplot(aes(x=time,y=value)) + geom_line() + scale_y_log10() +
  ylab("total popul") + theme_bw()

# incidence dynamics
solution_nonlin_ODE %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time %% 1==0) %>% 
  filter(name %in% setdiff(names(init_incid),c("new_L_tests"))) %>% #  & time<3
  mutate(name=factor(name,levels=names(init_incid))) %>%
  group_by(name) %>% mutate(incid=value-lag(value,n=1L)) %>%
ggplot(aes(x=time,y=incid,colour=name)) + geom_line() + # geom_point() + 
  facet_wrap(~name,scales="free_y") + ylab("incidence") + theme_bw() # scale_y_log10()

# plot compartm dynamics
# solution_nonlin_ODE %>% as.data.frame() %>% 
#   mutate(P_incid=P_incid-lag(P_incid,n=1L),EP_incid=EP_incid-lag(EP_incid,n=1L)) %>%
#   pivot_longer(!time) %>% 
#   mutate(name=factor(name,levels=c(varnames_all,"P_incid","EP_incid"))) %>%
# ggplot() + geom_line(aes(x=time,y=round(value),group=name)) + 
#   facet_wrap(~name,scales="free_y") +
#   xlab("t") + ylab("x(t)") + scale_x_continuous(expand=expansion(0.01,0)) +
#   theme_bw() + standard_theme

# # fractions of steady state
# ll_nonlin <- list("tot_pop"=round(sum(tail(solution[,2:ncol(solution)],1))),
#   "compartments_thous"=round(tail(solution[,2:ncol(solution)],1)/1e3,1),
#   "compartments_fract"=round(tail(solution[,2:ncol(solution)],1)/sum(tail(solution[,2:ncol(solution)],1)),2))

# FoI: lambda ~ (beta_p*pP + P)*population_size
# varnames_inf <- c("L","pP","pEP","P","EP","R")
# this is an early version without 1) fast and slow L 2) LTBI testing and treatm 3) self-clearance 
# 4) separate treated and untreated active TB compartments
# TB_nonlin_system <- function(time, state, parameters) {
#   with(as.list(c(state,parameters)),{
#     FoI <- beta*(alpha*pP + P)
#     # ODEs
#     dS <- birth - S*FoI - mu*S
#     dL <- immigr_L + S*FoI + phi_P*pP + theta*R*FoI - (sigma_pP + sigma_pEP)*L - mu*L
#     dpP <- sigma_pP*L + rho_pP*R - zeta_P*pP - phi_P*pP - mu*pP 
#     dpEP <- sigma_pEP*L + rho_pEP*R - zeta_EP*pEP - phi_EP*pEP - mu*pEP 
#     dP <- zeta_P*pP - tau_P*P - mu_TB_P*P
#     dEP <- zeta_EP*pEP - tau_EP*EP - mu_TB_EP*EP
#     dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_pEP)*R - theta*R*FoI - mu*R
#     P_incid <- zeta_P*pP
#     EP_incid <- zeta_EP*pEP
#     # output derivatives
#     return(list(c(dS, dL, dpP, dpEP,dP,dEP,dR,P_incid,EP_incid)))
#   })
# }
# params <- c("birth"=1e4,
#             "immigr_L"=1e4,
#             "beta"=1/1e7, "alpha"=1/2,
#             "mu"=0.01,
#             "phi_P"=1e-6,
#             "theta"=1/4,
#             "sigma_pP"=0.1,"sigma_pEP"=0.1,
#             "rho_pP"=1/20,"rho_pEP"=1/20,
#             "phi_EP"=1e-6,
#             "zeta_P"=0.1,"zeta_EP"=0.1,
#             "tau_P"=2,"tau_EP"=2,
#             "mu_TB_EP"=1/10,"mu_TB_P"=1/10,
#             "theta_R"=0.03,"tot_pop"=794e3,"pop_susc"=0.86)

# TB_nonlin_algebr <- function(state, parameters) {
#   with(as.list(c(state,parameters)),{
#     FoI <- beta*(alpha*pP + P)
#     # ODEs
#     dS <- birth - S*FoI - mu*S
#     dL <- immigr_L + S*FoI + phi_P*pP + theta*R*FoI - (sigma_pP + sigma_pEP)*L - mu*L
#     dpP <- sigma_pP*L + rho_pP*R - zeta_P*pP - phi_P*pP - mu*pP 
#     dpEP <- sigma_pEP*L + rho_pEP*R - zeta_EP*pEP - phi_EP*pEP - mu*pEP 
#     dP <- zeta_P*pP - tau_P*P - mu_TB_P*P
#     dEP <- zeta_EP*pEP - tau_EP*EP - mu_TB_EP*EP
#     dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_pEP)*R - theta*R*FoI - mu*R
#     # output derivatives
#     c(dS, dL, dpP, dpEP,dP,dEP,dR)
#   })
# }