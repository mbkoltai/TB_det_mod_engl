# initial TB model, using linear formalism

# variables are: L, pP, pEP, P, EP, R
# we assume that immunity plays no signif role, so the rate of new infections
# scales w/ # of current infections, ie. lambda ~ (beta_p*pP + P)*population_size

varnames <- c("L","pP","pEP","P","EP","R")

list(L=list(from=c("L","L","pP","pP","pEP","P","R"), 
            proc_name=c("L_to_pP","L_to_pEP","inf_from_pP","pP_to_L","pEP_to_L",
            "inf_from_P","R_to_L"), 
            par_name=c("sigma_P","sigma_EP","beta_pre","phi_P","phi_EP","beta","theta"),
            value=rep(NA,7)),
     pP=list(from=c("L","pP","pP"), 
              proc_name=c("L_to_pP","pP_to_L","pP_to_P"), 
              par_name=c("sigma_P","phi_P","zeta_P"),
              value=rep(NA,7)),
     pEP=list(from=c("L","pEP","pEP"),
               proc_name=c("L_to_pEP","pEP_to_L","pEP_to_P"),
               par_name=c(),
               value=rep(NA,7)),
     P=list(from=c(), 
            proc_name=c(), 
            par_name=c(),
            value=rep(NA,7)),
     EP=list(from=c(), 
             proc_name=c(), 
             par_name=c(),
             value=rep(NA,7)),
     R=list(from=c(), 
            proc_name=c(), 
            par_name=c(),
            value=rep(NA,7))
     )

transition_table <- data.frame(from=,
                               to=,proc_name=,par_name=value=)

