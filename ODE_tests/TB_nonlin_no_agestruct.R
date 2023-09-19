### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# nonlinear version

lapply(c("deSolve","tidyverse","zoo","nleqslv"), library, character.only=T)

TB_nonlin_system <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    FoI <- beta*(alpha*pP + P)
    immigr_S <- tot_immigr*(1-prev_imm)
    immigr_L <- tot_immigr*prev_imm
    new_inf <- S*FoI
    nat_recov_preP <- phi_pre*preP
    nat_recov_preEP <- phi_pre*preEP
    nat_recov_P <- phi_act*(P_u+P_t)
    nat_recov_EP <- phi_act*(EP_u+EP_t)
    reinf <- theta*R*FoI
    preP_progr <- prop_pulm*(sigma_F*L_F + sigma_S*L_S)
    preEP_progr <- prop_extrapulm*(sigma_F*L_F + sigma_S*L_S)
    preP_testing <- r_test_L*zeta_P*preP
    # clinical
    P_progr <- zeta_P*preP
    EP_progr <- zeta_EP*preEP
    # ODEs
    dS <- birth + immigr_S - new_inf- mu*S
    # Latent fast progressors
    dL_F <- prop_L_F*immigr_L + prop_L_F*(new_inf + nat_recov_preP + nat_recov_P + nat_recov_EP + theta*reinf) -
            (sigma_F*(1+r_test_L) + mu)*L_F
    # Latent slow progressors
    dL_S <- (1-prop_L_F)*immigr_L + (1-prop_L_F)*(new_inf + nat_recov_preP + nat_recov_P + nat_recov_EP) -
            (sigma_S*(1+r_test_L) + mu)*L_S
    # tested Latent
    dL_T <- r_test_L*(sigma_S*L_S + sigma_F*L_F) - (tau_L + mu)*L_T
    # preclinical stages
    dpreP <- preP_progr - P_progr - preP_testing - nat_recov_preP - mu*preP
    dpreEP <- preEP_progr - EP_progr - nat_recov_preEP - mu*preEP
    # clinical stages
    dP <- P_progr - tau_P*P - mu_TB_P*P
    dEP <- EP_progr - tau_EP*EP - mu_TB_EP*EP
    dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_preEP)*R - theta*R*FoI - mu*R
    P_incid <- zeta_P*preP
    EP_incid <- zeta_EP*preEP
    # output derivatives
    return(list(c(dS, dL, dpreP, dpreEP,dP,dEP,dR,P_incid,EP_incid)))
  })
}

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

# set up as algebraic system too
TB_nonlin_algebr <- function(state, parameters) {
  with(as.list(c(state,parameters)),{
    FoI <- beta*(alpha*pP + P)
    # ODEs
    dS <- birth - S*FoI - mu*S
    dL <- immigr_L + S*FoI + phi_P*pP + theta*R*FoI - (sigma_pP + sigma_pEP)*L - mu*L
    dpP <- sigma_pP*L + rho_pP*R - zeta_P*pP - phi_P*pP - mu*pP 
    dpEP <- sigma_pEP*L + rho_pEP*R - zeta_EP*pEP - phi_EP*pEP - mu*pEP 
    dP <- zeta_P*pP - tau_P*P - mu_TB_P*P
    dEP <- zeta_EP*pEP - tau_EP*EP - mu_TB_EP*EP
    dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_pEP)*R - theta*R*FoI - mu*R
    # output derivatives
    c(dS, dL, dpP, dpEP,dP,dEP,dR)
  })
}

# variable names in order
varnames_all <- c("S",varnames_inf)
# input parameters
params <- c("birth"=1e4,
            "immigr_L"=1e4,
            "beta"=1/1e7, "alpha"=1/2,
            "mu"=0.01,
            "phi_P"=1e-6,
            "theta"=1/4,
            "sigma_pP"=0.1,"sigma_pEP"=0.1,
            "rho_pP"=1/20,"rho_pEP"=1/20,
            "phi_EP"=1e-6,
            "zeta_P"=0.1,"zeta_EP"=0.1,
            "tau_P"=2,"tau_EP"=2,
            "mu_TB_EP"=1/10,"mu_TB_P"=1/10,
            "theta_R"=0.03,"tot_pop"=794e3,"pop_susc"=0.86)

# INITIAL conditions
# init_susc <- 1e6; init_inf <- 100; init_conds <- c("S"=init_susc-init_inf,"L"=init_inf,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=0)
init_conds <- c("S"=0.677,"L"=0.047,"pP"=0.071,"pEP"=0.071,
                "P"=0.036,"EP"= 0.036,"R"=0.063,"P_incid"=0,"EP_incid"=0)*1e6

# STEADY STATE solution
# simple example
# dslnex <- function(x) {y <- numeric(2); y[1] <- x[1]^2+x[2]^2-2; y[2] <- exp(x[1]-1)+x[2]^3-2; return(y)}
# nleqslv(x =c(0,0), fn = dslnex)$x
# output of algebr function: TB_nonlin_algebr(state = init_conds,parameters = params)
stat_sol_nonlin <- nleqslv(x=c(S=0.7,L=0.05,pP=0.05,pEP=0.05,P=0.05,EP=0.05,R=0.05)*1e6, 
                           fn=TB_nonlin_algebr, jac=NULL, params)$x
round(stat_sol_nonlin)
round(100*stat_sol_nonlin/sum(stat_sol_nonlin),1)

# solve as ODE
solution_nonlin <- ode(y=c(stat_sol_nonlin,"P_incid"=0,"EP_incid"=0),
                       times=seq(0,100,by=1/12), func=TB_nonlin_system, parms=params)
# end of simul
tail(solution_nonlin %>% as.data.frame() %>% 
       mutate(P_incid=P_incid-lag(P_incid,n=1L),EP_incid=EP_incid-lag(EP_incid,n=1L)),3)
# final popul size
sum(solution_nonlin[nrow(solution_nonlin),varnames_all])
# as % of total popul
round(100*solution_nonlin[nrow(solution_nonlin),varnames_all]/sum(solution_nonlin[nrow(solution_nonlin),varnames_all]),1)

# popul size dynamics
solution_nonlin %>% as.data.frame() %>% pivot_longer(!time) %>% 
  filter(name %in% varnames_all) %>%
  group_by(time) %>% summarise(value=sum(value)) %>%
  ggplot(aes(x=time,y=value)) + geom_line() + ylab("total popul") + theme_bw()

# plot compartm dynamics
solution_nonlin %>% as.data.frame() %>% 
  mutate(P_incid=P_incid-lag(P_incid,n=1L),EP_incid=EP_incid-lag(EP_incid,n=1L)) %>%
  pivot_longer(!time) %>% 
  mutate(name=factor(name,levels=c(varnames_all,"P_incid","EP_incid"))) %>%
  ggplot() + geom_line(aes(x=time,y=round(value),group=name)) + 
  facet_wrap(~name,scales="free_y") +
  xlab("t") + ylab("x(t)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

# # fractions of steady state
# ll_nonlin <- list("tot_pop"=round(sum(tail(solution[,2:ncol(solution)],1))),
#   "compartments_thous"=round(tail(solution[,2:ncol(solution)],1)/1e3,1),
#   "compartments_fract"=round(tail(solution[,2:ncol(solution)],1)/sum(tail(solution[,2:ncol(solution)],1)),2))
