# initial TB model, using linear formalism
lapply(c("deSolve","tidyverse"), library, character.only=T)

# variables are: L, pP, pEP, P, EP, R
# we assume that immunity plays no signif role, so the rate of new infections
# scales w/ # of current infections, ie. lambda ~ (beta_p*pP + P)*population_size

varnames <- c("L","pP","pEP","P","EP","R")

process_list <- list(
    L=list(from=c("L","L","L","pP","pP","pEP","P","R"),
            proc_name=c("L_to_pP","L_to_pEP","L_to_R","inf_from_pP","pP_to_L","pEP_to_L", "inf_from_P","R_to_L"), 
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
  process_list[[k_proc]]$value[k_var] <- par_values[names(par_values) %in% process_list[[k_proc]]$par_name[k_var]]
  # names(process_list[[k_proc]]$value[k_var]) <- names(par_values[names(par_values) %in% process_list[[k_proc]]$par_name[k_var]])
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
TB_lin_system <- function(time, state, parameters) {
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
