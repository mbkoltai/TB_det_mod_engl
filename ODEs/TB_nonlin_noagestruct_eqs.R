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
    # note: on 12/Oct/2023 we agreed to use the model structure with a bifurcation at infection
    # this is structure F in http://dx.doi.org/10.1016/S1473-3099(18)30134-8
    # latent test & treatment
    latent_test_trtm <- r_test_L*tau_L*(L_s + L_f)
    # disease progression: L -> preclinical
    L_to_P <- prop_pulm*(sigma_F*L_f + sigma_S*L_s)
    L_to_EP <- (1-prop_pulm)*(sigma_F*L_f + sigma_S*L_s)
    # progression from L_s vs L_f
    Ls_to_preclin <- sigma_S*L_s
    Lf_to_preclin <- sigma_F*L_f
    # preP testing & treatment
    preP_test_trtm <- r_test_L*tau_A*preP
    preEP_test_trtm <- r_test_L*tau_A*preEP
    # natural recovery: preP, preEP, P, EP -> L
    nat_recov_preP <- phi_pre*preP
    nat_recov_preEP <- phi_pre*preEP
    # nat_recov_P_tr <- phi_P*P_tr 
    # nat_recov_EP_tr <- phi_EP*EP_tr
    nat_recov_P_u <- phi_P*P_u
    nat_recov_EP_u <- phi_EP*EP_u
    # clinical: untreated
    preP_to_Pu <- zeta_P*preP
    preEP_to_EPu <- zeta_EP*preEP
    # clinical: symptoms to treatment
    P_symp_to_trtm <- delta_tr_P*P_u
    EP_symp_to_trtm <- delta_tr_EP*EP_u
    # clinical: dropout from treatment
    P_dropout_trtm <- delta_do_P*P_tr
    EP_dropout_trtm <- delta_do_EP*EP_tr
    # clinical: treatment (EP_tr/P_tr -> R_l/R_t)
    treatm_P <- tau_A*P_tr
    treatm_EP <- tau_A*EP_tr
    # REINF and RELAPSE
    new_reinf <- theta*R_t*FoI
    new_relapse <- rho*R_l
    
    # ODEs: using the flows above, except for deaths, which we do 1-by-1 in the equations
    dS <- birth + immigr_S - new_inf- mu*S
    # Latent fast progressors
    dL_f <- prop_L_f*immigr_L + prop_L_f*(new_inf + new_reinf) - Lf_to_preclin -  progr_Lf_Ls + 
      # prop_L_f*(nat_recov_preP + nat_recov_preEP + nat_recov_P_u + nat_recov_EP_u) -
      (r_test_L*tau_L + mu)*L_f
    # Latent slow progressors
    dL_s <- (1-prop_L_f)*immigr_L + (1-prop_L_f)*(new_inf + new_reinf) - Ls_to_preclin + # progr_Lf_Ls +
      (nat_recov_preP + nat_recov_preEP + nat_recov_P_u + nat_recov_EP_u) -
      (r_test_L*tau_L + mu)*L_s
    # preclinical stages
    dpreP <- L_to_P - preP_to_Pu - preP_test_trtm - nat_recov_preP - mu*preP
    dpreEP <- L_to_EP - preEP_to_EPu - preEP_test_trtm - nat_recov_preEP - mu*preEP
    # clinical stages: untreated
    dP_u <- preP_to_Pu + P_dropout_trtm - P_symp_to_trtm - nat_recov_P_u - (mu_TB_P_u)*P_u
    dEP_u <- preEP_to_EPu  + EP_dropout_trtm - EP_symp_to_trtm - nat_recov_EP_u - (mu_TB_EP_u)*EP_u
    # clinical stages: treated
    dP_tr <- P_symp_to_trtm + prop_pulm*new_relapse - treatm_P - P_dropout_trtm - (mu_TB_P_tr)*P_tr
    dEP_tr <- EP_symp_to_trtm + (1-prop_pulm)*new_relapse - treatm_EP - EP_dropout_trtm - (mu_TB_EP_tr)*EP_tr
    # recovered. R_l: relapse-prone, R_t: completely (terminal) recovered
    dR_t <- (treatm_P + treatm_EP)*(1-p_relapse)  + latent_test_trtm + preP_test_trtm + preEP_test_trtm - new_reinf - mu*R_t
    dR_l <- (treatm_P + treatm_EP)*p_relapse - new_relapse - mu*R_l
    
    all_clin_recovs <- (treatm_P + treatm_EP)
    preclin_test_trtm <- preP_test_trtm+preEP_test_trtm
    
    # output derivatives
    return(list(c(dS, dL_f, dL_s, dpreP, dpreEP, dP_u, dEP_u, dP_tr, dEP_tr, dR_t,dR_l,
                  # incidence variables
                  new_inf, latent_test_trtm,
                  Ls_to_preclin, Lf_to_preclin,
                  preclin_test_trtm,
                  preP_to_Pu, preEP_to_EPu,
                  P_symp_to_trtm, EP_symp_to_trtm,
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

