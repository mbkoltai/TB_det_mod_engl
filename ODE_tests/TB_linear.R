# initial TB model, using linear formalism
lapply(c("deSolve","tidyverse","zoo"), library, character.only=T)

# variables are: L, pP, pEP, P, EP, R
# we assume that immunity plays no signif role, so the rate of new infections
# scales w/ # of current infections, ie. lambda ~ (beta_p*pP + P)*population_size

varnames <- c("L","pP","pEP","P","EP","R")

process_list <- list(
    L=list(from=c("L","L","L","pP","pP","pEP","P","R"),
            proc_name=c("L_to_pP","L_to_pEP","L_to_R","inf_from_pP",
                        "pP_to_L","pEP_to_L", "inf_from_P","R_to_L"), 
            par_name=c("sigma_P","sigma_EP","test_L","beta_pre","phi_P","phi_EP","beta","theta"),
            value=c(NA)),
    pP=list(from=c("L","pP","pP","pP"),
              proc_name=c("L_to_pP","pP_to_L","pP_to_P","pP_to_R"), 
              par_name=c("sigma_P","phi_P","zeta_P","test_pP"),
              value=c(NA)),
    pEP=list(from=c("L","pEP","pEP"),
               proc_name=c("L_to_pEP","pEP_to_L","pEP_to_P"),
               par_name=c("sigma_EP","phi_EP","zeta_EP"),
               value=c(NA)),
    P=list(from=c("pP","P","P","R"), 
            proc_name=c("pP_to_P","P_to_R","P_to_D","R_to_P"),
            par_name=c("zeta_P","tau_P","mu_P","rho_EP"),
            value=c(NA)),
    EP=list(from=c("pEP","EP","EP","R"), 
             proc_name=c("pEP_to_EP","EP_to_R","EP_to_D","R_to_EP"),
             par_name=c("zeta_EP","tau_EP","mu_EP","rho_EP"),
             value=c(NA)),
     R=list(from=c("L","pP","P","EP","R","R","R"),
            proc_name=c("L_to_R","pP_to_R","P_to_R","EP_to_R","R_to_P","R_to_EP","R_to_L"),
            par_name=c("test_L","test_pP","tau_P","tau_EP","rho_P","rho_EP","theta"),
            value=c(NA))
     )

# parameter values - units are PER PERSON PER YEAR
par_values <- c("sigma_P"=0.1,"sigma_EP"=0.1,
                "test_L"=0.1/100,
                "beta_pre"=1e-3,"beta"=1e-2,
                "phi_P"=1e-6,"phi_EP"=1e-6,
                "zeta_P"=0.1,"test_pP"=0.1/100,"zeta_EP"=0.1,
                "tau_P"=0.1,"rho_P"=0.1/10,"mu_P"=1/100,
                "tau_EP"=0.1,"rho_EP"=0.1/10,"mu_EP"=0.1/100,
                "theta"=0.1)

# fill in parameter values
for (k_proc in 1:length(process_list)){
  for (k_var in 1:length(process_list[[k_proc]]$par_name))
  process_list[[k_proc]]$value[k_var] <- 
      par_values[names(par_values) %in% process_list[[k_proc]]$par_name[k_var]]
}

# fill in the matrix
K_proc <- matrix(0,ncol = length(varnames),nrow = length(varnames))
colnames(K_proc) <- varnames
for (k_var in 1:length(process_list)){
  for (k_col in 1:length(process_list[[k_var]]$from)) {
  rel_var <- which(varnames %in% process_list[[k_var]]$from[k_col])
  K_proc[k_var,rel_var] <- K_proc[k_var,rel_var] + process_list[[k_var]]$value[k_col]
  }
  # diagonal elements need to be negative
  K_proc[k_var,k_var] <- -K_proc[k_var,k_var]
}


inflow_vector <- matrix(0,ncol = 1,nrow = length(varnames))
rownames(inflow_vector) <- varnames
# births/immigration into L and R
inflow_vector[c("L","R"),] <- 10

# ODE system
TB_lin_vect_system <- function(time, state, parameters) {
  K = parameters$K
  inflow = parameters$B
  # Return the derivatives
  dX = inflow + K %*% state
  return(list(dX))
}

# init conds
init_conds <- c("L"=1e5,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=9e5)*0.7

# solve
solution <- ode(y=init_conds, times=seq(0,1e3,by=1), func=TB_lin_system, parms=list(K=K_proc,B=inflow_vector))

# plot
solution %>% as.data.frame() %>% pivot_longer(!time) %>% filter(time<2e2) %>%
  ggplot() + geom_line(aes(x=time,y=value/1e3,group=name)) + facet_wrap(~name,scales = "free_y") +
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

exact_sol <- t(-solve(K_proc) %*% inflow_vector)
# compare
t(sapply(c(10^seq.default(0,log10(max(solution[,1]))-1/16,by=1/16), log10(max(solution[,1]))), 
         function(x) c(t=x,solution[x,varnames]/c(exact_sol)))) %>%
  as.data.frame() %>% pivot_longer(!t) %>%
  ggplot(aes(x=t,y=value,color=name)) + geom_line() + geom_point() + 
  scale_x_log10() + theme_bw() + standard_theme

# normalised dataframe, one solution
# as.data.frame(matrix(unlist(
#   lapply(solution[,varnames] %>% as.data.frame(), function(x) x/tail(x,1) )), ncol = ncol(solution)-1) )

norm_df <- (solution[,varnames] %>% as.data.frame())/c((solution %>% as.data.frame())[nrow(solution),varnames]) 
p2 <- norm_df %>% mutate(time=solution[,"time"]) %>% filter(time<=500) %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value,group=name)) + facet_wrap(~name) + # ,scales = "free_y"
  xlab("t") + ylab("x(t)") + scale_x_continuous(expand=expansion(0.01,0)) + # scale_y_log10() +
  theme_bw() + standard_theme

(p2 <- autoplot(zoo(sol_from_c[,c(8,9,10)]), facets = NULL))


# compare plot
p1 + p2


### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# nonlinear version

TB_nonlin_system <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
  FoI <- beta*(alpha*pP + P)
  dS <- birth - S*FoI - mu*S
  dL <- S*FoI + phi_P*pP + theta*R*FoI - (sigma_pP + sigma_pEP)*L - mu*L
  dpP <- sigma_pP*L + rho_pP*R - zeta_P*pP - phi_P*pP - mu*pP 
  dpEP <- sigma_pEP*L + rho_pEP*R - zeta_EP*pEP - phi_EP*pEP - mu*pEP 
  dP <- zeta_P*pP - tau_P*P - mu_TB_P*P
  dEP <- zeta_EP*pEP - tau_EP*EP - mu_TB_EP*EP
  dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_pEP)*R - theta*R*FoI - mu*R
  # output derivatives
  return(list(c(dS, dL, dpP, dpEP,dP,dEP,dR)))
  })
}

params <- c("birth"=1e4,
  "beta"=2/1e7, "alpha"=1/2,
  "mu"=0.01,
  "phi_P"=1e-6,
  "theta"=1/4,
  "sigma_pP"=0.1,"sigma_pEP"=0.1,
  "rho_pP"=1/20,"rho_pEP"=1/20,
  "phi_EP"=1e-6,
  "zeta_P"=0.1,"zeta_EP"=0.1,
  "tau_P"=1/10,"tau_EP"=1/10,
  "mu_TB_EP"=1/10,"mu_TB_P"=1/10,
  "theta_R"=0.03,"tot_pop"=794e3,"pop_susc"=0.86)
# init conds
init_conds <- c("S"=677e3,"L"=16e3,"pP"=24e3,"pEP"=24e3,"P"=16e3,"EP"=16e3,"R"=24e3)
# c("S"=676124,"L"=15723,"pP"=23585,"pEP"=23585,"P"=15723,"EP"=15723,"R"=23585)
# init_inf=1e4; c("S"=800e3-init_inf,"L"=init_inf,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=0)

# solve
solution <- ode(y=init_conds, times=seq(0,1e3,by=1), func=TB_nonlin_system, parms=params)

# plot
solution %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time<2e2) %>%
  ggplot() + geom_line(aes(x=time,y=value/1e3,group=name)) + 
  facet_wrap(~name,scales="free_y") +
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

# fractions of steady state
ll <- list("tot_pop"=round(sum(tail(solution[,2:ncol(solution)],1))),
# "compartments_thous"=round(tail(solution[,2:ncol(solution)],1)/1e3,1),
"compartments_fract"=round(tail(solution[,2:ncol(solution)],1)/sum(
  tail(solution[,2:ncol(solution)],1)),2))

### ### ### ### ### ### ### ### ### ### 
# linear version

TB_lin_system <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    FoI <- beta*(alpha*pP + P)
    # dS <- birth - S*FoI - mu*S
    dL <- immig_rate + pop_susc*tot_pop*FoI + phi_P*pP + theta_R*tot_pop*FoI - (sigma_pP + sigma_pEP)*L - mu*L
    dpP <- sigma_pP*L + rho_pP*R - zeta_P*pP - phi_P*pP - mu*pP 
    dpEP <- sigma_pEP*L + rho_pEP*R - zeta_EP*pEP - phi_EP*pEP - mu*pEP 
    dP <- zeta_P*pP - tau_P*P - mu_TB_P*P
    dEP <- zeta_EP*pEP - tau_EP*EP - mu_TB_EP*EP
    dR <- tau_P*P + tau_EP*EP - (rho_pP+rho_pEP)*R - theta_R*tot_pop*FoI - mu*R
    # output derivatives
    return(list(c(dL, dpP, dpEP,dP,dEP,dR)))
  })
}

# init conds
# init_conds <- c("S"=677e3,"L"=16e3,"pP"=24e3,"pEP"=24e3,"P"=16e3,"EP"=16e3,"R"=24e3)
# c("S"=676124,"L"=15723,"pP"=23585,"pEP"=23585,"P"=15723,"EP"=15723,"R"=23585)
# init_inf=1e4; c("S"=800e3-init_inf,"L"=init_inf,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=0)
params["pop_susc"]=0.7; params["immig_rate"]=5e2

# solve
solution_lin <- ode(y=init_conds[varnames], times=seq(0,5e3,by=1), 
                    func=TB_lin_system, parms=params)

# plot
solution_lin %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time<2e2) %>%
  ggplot(aes(x=time,y=value/1e3,group=name)) + geom_line() + facet_wrap(~name,scales="free_y") +
  geom_point(data=data.frame(time=0,name=varnames,value=0),colour=NA) +
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

ll_lin <- list("tot_pop"=round(sum(tail(solution_lin[,2:ncol(solution_lin)],1))),
           # "compartments_thous"=round(tail(solution[,2:ncol(solution)],1)/1e3,1),
           "compartments_fract"=round(tail(solution_lin[,2:ncol(solution_lin)],1)/sum(
             tail(solution[,2:ncol(solution)],1)),2) )

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# SIR model with birth death, import of I
# steady state solution

SIR_open_inf_import <- function(time, state, parameters) {
  with(as.list(c(state,parameters)), 
    {
    FoI <- beta*I
    dS <- b0 - S*FoI - mu*S + omega*R
    dI <- b1 + S*FoI - (mu+alpha)*I 
    dR <- alpha*I - (mu+omega)*R
    # output derivatives
    return(list(c(dS,dI,dR)))
  })
}

params_SIR_imp <- c("b0"=7/1e3,"b1"=3/1e3,"beta"=1,"mu"=1/100,"alpha"=3,"omega"=0)
# solve
solution_SIR_imp <- ode(y=c("S"=0.99,"I"=0.01,"R"=0), times=seq(0,8e2,by=1), 
                    func=SIR_open_inf_import, parms=params_SIR_imp)

# plot
solution_SIR_imp %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time<2e2) %>%
  ggplot(aes(x=time,y=value,group=name)) + geom_line() + facet_wrap(~name,scales="free_y") +
  geom_point(data=data.frame(time=0,name=c("S","I","R"),value=0),colour=NA) +
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

S_analyt_sol <- with(as.list(c(params_SIR_imp)), { 
  beta_cap <- beta/(alpha+mu); b=b0+b1
  a <- beta_cap*mu; b = -(mu+b*beta_cap); c=b0
  # first_term <- (alpha+mu)/beta + (b0+b1)/mu
  # second_term <- sqrt( (1/4)*( (alpha+mu)/beta + (b0+b1)/mu )^2 - b0/(beta*mu/(alpha+mu))) 
  return(c(S_1=((-b)+sqrt(b^2-4*a*c))/(2*a),
           S_2=((-b)-sqrt(b^2-4*a*c))/(2*a)))
  } )
  
# ( (mu+b*beta_cap) - sqrt( (mu+b*beta_cap)^2 - 4*beta_cap*mu*b0) )/(2*beta_cap*mu)
with(as.list(c(params_SIR_imp)), {
  b <-b0+b1; beta_cap <- beta/(alpha+mu)
  ( (1/beta_cap+b/mu) - sqrt( (1/beta_cap+b/mu)^2 - 4*b0/(beta_cap*mu)) )/2
} )

