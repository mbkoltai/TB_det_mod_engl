# run models in C with deSolve

system("R CMD SHLIB ODE_tests/mymod.c")
dyn.load("ODE_tests/mymod.so")
# dyn.load(paste("mymod", .Platform$dynlib.ext, sep = ""))

# parms <- c(k1 = 0.04, k2 = 1e4, k3=3e7)
# Y <- c(y1 = 1.0, y2 = 0.0, y3 = 0.0)
# times <- c(0, 0.4*10^(0:11) )
out <- ode(y=c(y1 = 1.0, y2 = 0.0, y3 = 0.0), times = c(0, 0.4*10^(0:11) ), 
           func = "derivs", parms = c(k1=0.04, k2=1e4,k3=3e7),
           jacfunc = "jac", dllname = "mymod",
           initfunc = "initmod", nout = 1, outnames = "Sum")

out %>% as.data.frame() %>% select(!Sum) %>% pivot_longer(!time) %>% 
  ggplot() + geom_line(aes(x=time,y=value,color=name)) + 
  scale_x_log10() + theme_bw() + standard_theme