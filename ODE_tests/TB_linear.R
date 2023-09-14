# initial TB model, using linear formalism
lapply(c("deSolve","tidyverse","zoo","nleqslv"), library, character.only=T)

# variables are: L, pP, pEP, P, EP, R
# we assume that immunity plays no signif role, so the rate of new infections
# scales w/ # of current infections, ie. lambda ~ (beta_p*pP + P)*population_size

varnames_inf <- c("L","pP","pEP","P","EP","R")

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
K_proc <- matrix(0,ncol = length(varnames_inf),nrow = length(varnames_inf))
colnames(K_proc) <- varnames_inf
for (k_var in 1:length(process_list)){
  for (k_col in 1:length(process_list[[k_var]]$from)) {
  rel_var <- which(varnames_inf %in% process_list[[k_var]]$from[k_col])
  K_proc[k_var,rel_var] <- K_proc[k_var,rel_var] + process_list[[k_var]]$value[k_col]
  }
  # diagonal elements need to be negative
  K_proc[k_var,k_var] <- -K_proc[k_var,k_var]
}


inflow_vector <- matrix(0,ncol = 1,nrow = length(varnames_inf))
rownames(inflow_vector) <- varnames_inf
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

# solve
# EXACT solution
exact_sol <- t(-solve(K_proc) %*% inflow_vector)
# numerical solution
solution_lin_vect <- ode(y=c("L"=1e5,"pP"=0,"pEP"=0,"P"=0,"EP"=0,"R"=9e5)*(sum(exact_sol)/1e6), times=seq(0,1e3,by=1), 
                         func=TB_lin_vect_system,parms=list(K=K_proc,B=inflow_vector))

# plot
solution_lin_vect %>% as.data.frame() %>% pivot_longer(!time) %>% filter(time<2e2) %>%
  ggplot() + geom_line(aes(x=time,y=value/sum(),group=name)) + facet_wrap(~name) + # ,scales = "free_y"
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

# compare values
solution_lin_vect[nrow(solution_lin_vect),2:ncol(solution_lin_vect)]/exact_sol

# compare plot
t(sapply(c(10^seq.default(0,log10(max(solution_lin_vect[,1]))-1/16,by=1/16), log10(max(solution_lin_vect[,1]))), 
         function(x) c(t=x,solution_lin_vect[x,varnames_inf]/c(exact_sol)))) %>%
  as.data.frame() %>% pivot_longer(!t) %>%
ggplot(aes(x=t,y=value,color=name)) + geom_line() + geom_point() + 
  scale_x_log10() + theme_bw() + standard_theme

# normalised dataframe
l_num_exact_sol <- list("num"=c((solution %>% as.data.frame())[nrow(solution),varnames_inf]),
                        "exact"=c(data.frame(exact_sol)))
norm_df <- (solution[,varnames_inf] %>% as.data.frame())/ l_num_exact_sol$exact

# p2 <- 
norm_df %>% mutate(time=solution[,"time"]) %>% filter(time<=500) %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value,group=name)) + facet_wrap(~name) + # ,scales = "free_y"
  xlab("t") + ylab("x(t)/x_stat_sol_exact") + scale_x_continuous(expand=expansion(0.01,0)) + # scale_y_log10() +
  theme_bw() + standard_theme

# (p2 <- autoplot(zoo(sol_from_c[,c(8,9,10)]), facets = NULL))
# compare plot
# p1 + p2


### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# nonlinear version

TB_nonlin_system <- function(time, state, parameters) {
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
  P_incid <- zeta_P*pP
  EP_incid <- zeta_EP*pEP
  # output derivatives
  return(list(c(dS, dL, dpP, dpEP,dP,dEP,dR,P_incid,EP_incid)))
  })
}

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
init_conds <- c("S"=0.677,"L"=0.047,"pP"=0.071,"pEP"=0.071,"P"=0.036,"EP"= 0.036,"R"=0.063,"P_incid"=0,"EP_incid"=0)*1e6

# STEADY STATE solution
# simple example
# dslnex <- function(x) {  y <- numeric(2);   y[1] <- x[1]^2 + x[2]^2 - 2;  y[2] <- exp(x[1]-1) + x[2]^3 - 2;   return(y) }
# nleqslv(x =c(0,0), fn = dslnex)$x
# output of algebr function: TB_nonlin_algebr(state = init_conds,parameters = params)
stat_sol_nonlin <- nleqslv(x=c(S=0.7,L=0.05,pP=0.05,pEP=0.05,P=0.05,EP=0.05,R=0.05)*1e6, fn=TB_nonlin_algebr, jac=NULL, params)$x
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
solution_lin <- ode(y=init_conds[varnames_inf], times=seq(0,5e3,by=1), 
                    func=TB_lin_system, parms=params)

# plot
solution_lin %>% as.data.frame() %>% pivot_longer(!time) %>% # filter(time<2e2) %>%
  ggplot(aes(x=time,y=value/1e3,group=name)) + geom_line() + facet_wrap(~name,scales="free_y") +
  geom_point(data=data.frame(time=0,name=varnames_inf,value=0),colour=NA) +
  xlab("t") + ylab("x(t) (thousands)") + scale_x_continuous(expand=expansion(0.01,0)) +
  theme_bw() + standard_theme

ll_lin <- list("tot_pop"=round(sum(tail(solution_lin[,2:ncol(solution_lin)],1))),
           "compartments_thous"=round(tail(solution_lin[,2:ncol(solution_lin)],1)/1e3,1),
           "compartments_fract"=round(tail(solution_lin[,2:ncol(solution_lin)],1)/sum(
             tail(solution[,2:ncol(solution)],1)),2) )

# compare nonlin and linear models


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

