sum(params_TB_nonlin_noagestruct["zeta_P"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"]) + 
    params_TB_nonlin_noagestruct["zeta_EP"]*mean(
      df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preEP"]))
# NEW treated clin cases
sum(params_TB_nonlin_noagestruct["delta_tr_P"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]) + 
    params_TB_nonlin_noagestruct["delta_tr_EP"]*mean(
      df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "EP_u"]) )
# relapses
params_TB_nonlin_noagestruct["rho"]*mean(
  df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "R_l"])
# reinfections
n_reinf = ((params_TB_nonlin_noagestruct["beta"]/df_all_stat_sols_parscan$N_t)*params_TB_nonlin_noagestruct["theta"]*
             df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "R_t"]*
             (params_TB_nonlin_noagestruct["alpha"]*
                df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"] + 
                df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]) )
# new infections
n_newinf = ((params_TB_nonlin_noagestruct["beta"]/df_all_stat_sols_parscan$N_t)*
              df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "S"]*
              (params_TB_nonlin_noagestruct["alpha"]*
                 df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "preP"] + 
                 df_all_stat_sols_parscan$value[df_all_stat_sols_parscan$name %in% "P_u"]))

#  hist(log2(n_reinf/n_newinf))
