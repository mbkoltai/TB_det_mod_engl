### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# toy ODE model to test dynamics of competing rates

toy_ODE_comp_rates <- function(time, state, parameters) {
  with(as.list(c(state,parameters)),{
    dx0=-(k1+k2)*x0
    dx1=k1*x0
    dx2=k2*x0
    return(list(c(dx0,dx1,dx2))) 
  })
}
toy_params <- c("k1"=1/20,"k2"=19/20)
toy_model_sol <- ode(y=c("x0"=1,"x1"=0,"x2"=0), times=seq(0,5.5,by=1/10),
                     func=toy_ODE_comp_rates, parms = toy_params) 
hor_l <- data.frame(time=c(0,0),name=c("x1","x2"),
                    value=c(toy_params["k1"]/(toy_params["k1"]+toy_params["k2"]),
                            toy_params["k2"]/(toy_params["k1"]+toy_params["k2"])))

toy_model_sol %>% data.frame() %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value)) + facet_wrap(~name,scales = "free_y") +
  geom_hline(data = hor_l,aes(yintercept=value*(1-1/exp(1))),color="red") +
  theme_bw() + standard_theme
