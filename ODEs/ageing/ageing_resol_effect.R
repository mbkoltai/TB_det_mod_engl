# ageing process with 1-yr vs 5-yr brackets

# yearly
ode_yrly_ageing <- function(time, state_vars, parms) {
  with(as.list(c(state_vars,parms)),{
    # output derivatives
    dx_dt <- K_age %*% state_vars
    return(list(dx_dt))
  })
}

# yrly ageing
age_step <- 1; n_agebox <- (1/age_step)*85; integr_step=1/2
k_yr_age=matrix(0,n_agebox,n_agebox); diag(k_yr_age) <- (-1/age_step)
for (k in 1:(n_agebox-1)) {k_yr_age[k+1,k] <- 1/age_step }; diag(k_yr_age)[nrow(k_yr_age)] <- 0
tic(); df_yrly_age <- ode(y=c(1,rep(0,n_agebox-1)), times=seq.default(0,85,by=1/2), 
                      func=ode_yrly_ageing, parms=list(K_age=k_yr_age)); toc()
# dynamics
df_yrly_age %>% data.frame() %>% pivot_longer(!time,names_to="age") %>%
  mutate(age_num=as.numeric(gsub("X","",age))/(1/age_step),
         dec_age=ceiling(age_num/10),
         intra_age=age_num-(dec_age-1)*10) %>%
ggplot(aes(x=time,y=value,color=factor(intra_age),group=intra_age)) + geom_line() +
  facet_wrap(~dec_age,scales="free_y") + theme_bw()
# age distrib at t=85
plot(df_yrly_age[nrow(df_yrly_age),2:ncol(df_yrly_age)],type="b")
# CUMUL age distrib at t=85
plot(cumsum(df_yrly_age[nrow(df_yrly_age),2:ncol(df_yrly_age)]),type="b")
# total pop size
plot( (1:nrow(df_yrly_age))*integr_step,rowSums(df_yrly_age[,2:ncol(df_yrly_age)]),
     type="b")
#
# # 5-yr
# ode_5yr_ageing <- function(time, state_vars, parms) {
#   with(as.list(c(state_vars,parms)),{
#     # output derivatives
#     dx_dt <- K_age %*% state_vars
#     return(list(dx_dt))
#   })
# }

