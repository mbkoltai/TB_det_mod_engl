### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# nonlinear ODE version

TB_nonlin_noagestruct_ODE <- function(time, state_vars, param_vals) {
  with(as.list(c(state_vars,param_vals)),{
    # force of inf
    beta_norm <- beta/tot_pop
    FoI <- beta_norm*(alpha*preP + P_u)
    new_inf <- S*FoI
    # immigration into susceptible/latent compartments
    immigr_S <- tot_immigr*(1-preval_immigr)
    immigr_L <- tot_immigr*preval_immigr
    # transition from fast to slow latent (L_f -> L_s)
    progr_Lf_Ls <- d_Lf_Ls*L_f
    # latent testing
    new_L_tests <- r_test_L*(L_s + L_f)
    # latent treatment
    latent_treatment <- tau_L*L_tr
    # disease progression: L -> preclinical
    preP_progr <- prop_pulm*(sigma_F*L_f + sigma_S*L_s)
    preEP_progr <- (1-prop_pulm)*(sigma_F*L_f + sigma_S*L_s)
    # progression from L_s vs L_f
    preclinical_from_L_s <- sigma_S*L_s
    preclinical_from_L_f <- sigma_F*L_f
    # testing preclinical P
    preP_testing <- r_test_L*preP
    preP_treatment <- tau_A*preP_tr
    # natural recovery: preP, preEP, P, EP -> L
    nat_recov_preP <- phi_pre*preP
    nat_recov_preEP <- phi_pre*preEP
    nat_recov_P_tr <- phi_P*P_tr
    nat_recov_EP_tr <- phi_EP*EP_tr
    nat_recov_P_u <- phi_P*P_u
    nat_recov_EP_u <- phi_EP*EP_u
    # clinical: untreated
    P_progr <- zeta_P*preP
    EP_progr <- zeta_EP*preEP
    # clinical: diagnosis
    P_diagn <- delta_P*P_u
    EP_diagn <- delta_EP*EP_u
    # clinical: treatm
    treatm_P <- tau_A*P_tr
    treatm_EP <- tau_A*EP_tr
    # REINF and RELAPSE
    new_reinf <- theta*R_t*FoI
    new_relapse <- rho*R_l
    
    # ODEs: using the processes above, except for deaths, which we do 1-by-1 in the equations
    dS <- birth + immigr_S - new_inf- mu*S
    # Latent fast progressors
    dL_f <- prop_L_f*immigr_L + new_inf + new_reinf - preclinical_from_L_f -  progr_Lf_Ls + 
      prop_L_f*(nat_recov_preP + nat_recov_preEP + nat_recov_P_tr + nat_recov_EP_tr + nat_recov_P_u + nat_recov_EP_u) -
      (r_test_L + mu)*L_f
    # Latent slow progressors
    dL_s <- (1-prop_L_f)*immigr_L - preclinical_from_L_s + progr_Lf_Ls +
      (1-prop_L_f)*(nat_recov_preP+nat_recov_preEP + nat_recov_P_tr + nat_recov_EP_tr + nat_recov_P_u + nat_recov_EP_u) -
      (r_test_L + mu)*L_s
    # tested Latent
    dL_tr <- new_L_tests - (tau_L + mu)*L_tr
    # preclinical stages
    dpreP <- preP_progr - P_progr - preP_testing - nat_recov_preP - mu*preP
    dpreEP <- preEP_progr - EP_progr - nat_recov_preEP - mu*preEP
    # preP tested
    dpreP_tr <- preP_testing - preP_treatment - mu*preP_tr
    # clinical stages: untreated
    dP_u <- P_progr + prop_pulm*new_relapse - P_diagn - nat_recov_P_u - (mu_TB_P_u)*P_u
    dEP_u <- EP_progr + (1-prop_pulm)*new_relapse - EP_diagn - nat_recov_EP_u - (mu_TB_EP_u)*EP_u
    # clinical stages: treated
    dP_tr <- P_diagn - treatm_P - nat_recov_P_tr - (mu_TB_P_tr)*P_tr
    dEP_tr <- EP_diagn - treatm_EP - nat_recov_EP_tr - (mu_TB_EP_tr)*EP_tr
    # recovered
    # L: relapse-prone, T: completely recovered
    dR_t <- (treatm_P + treatm_EP + latent_treatment + preP_treatment)*(1-p_relapse) - new_reinf - mu*R_t
    dR_l <- (treatm_P + treatm_EP + latent_treatment + preP_treatment)*p_relapse - new_relapse - mu*R_l
    
    all_clin_recovs <- (treatm_P + treatm_EP)
    # output derivatives
    return(list(c(dS, dL_f, dL_s, dL_tr, dpreP, dpreEP, dpreP_tr, dP_u, dEP_u, dP_tr, dEP_tr, dR_t,dR_l,
                  new_inf,new_L_tests,
                  preclinical_from_L_s,preclinical_from_L_f,preP_progr,preEP_progr,
                  P_progr,EP_progr,P_diagn,EP_diagn,
                  all_clin_recovs,new_reinf,new_relapse)))
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# algebr eqtns
TB_nonlin_noagestruct_algebr <- function(state, parameters) {
  with(as.list(c(state,parameters)),{
    vect_all <- unlist(TB_nonlin_noagestruct_ODE(time=c(), state_vars=state,param_vals=parameters))[1:length(state)]
    # return(vect_all)
    return(vect_all)
  })
}

