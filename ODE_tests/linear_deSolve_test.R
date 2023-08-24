# generate a linear system that describes flows between nodes, 
# so we have conservations: dX/dt = K*X, so that columns of K sum to 0, 
# diagonal elements are out-flows from nodes, 
# off-diagonal elements are K(i,j) is the coefficient for the flow x_j -> x_i
# (cf. Laplacian dynamics, https://en.wikipedia.org/wiki/Laplacian_matrix)

library(deSolve)

# ODE system
lin_ode_system <- function(time, state, parameters) {
  K = omega <- parameters$K # omega <- parameters["omega"]
  # Return the derivatives
  dX = K %*% state
  return(list(dX))
}

runtime_per_ndim_ntstep <- c()
# system dimension
sys_sizes <- c(50,100,200,300,400,500)
for (k_dim in 1:length(sys_sizes)) {

n_dim=sys_sizes[k_dim]; K_matr <- matrix(0,nrow = n_dim, ncol = n_dim)
# add edges (flows)
for (n_c in 1:n_dim) {
  nonzero_rows <- sort(unique(sample(1:n_dim, size = sample(0:(0.1*n_dim),size = 1), replace = F)))
  K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min = 0, max = 1)
  K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
}

# Define the initial conditions
initial_state <- runif(n_dim, min = 0, max = 1); initial_state=initial_state/sum(initial_state)
# Define the time span
times <- seq(0, 3, by = 1/100)

# Solve the ODE system
num_simulations=1e2; execution_times<-c()
for (i in 1:num_simulations) {
start_time <- Sys.time()
solution <- ode(y=initial_state, times=times, func=lin_ode_system, parms=list(K=K_matr))
end_time <- Sys.time()
execution_times[i] <- as.numeric(end_time - start_time, units = "secs")
}

# median runtime
round(summary(execution_times)[c("Median","Mean")],4)
# per n variable per time step
runtime_per_ndim_ntstep[k_dim] <- summary(execution_times)["Mean"]/(length(times)*n_dim)
message(k_dim)
}

# speed 
plot(sys_sizes,runtime_per_ndim_ntstep,type = "b")

# does conservation work?
rowSums(solution[,2:ncol(solution)])

# plot dynamics
solution %>% as.data.frame() %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value,group=name),alpha=1/4) + # facet_wrap(~name,scales = "free_y") + 
  xlab("t") + ylab("x(t)") + scale_x_continuous(expand=expansion(0.01,0)) + scale_y_log10() +
  theme_bw() + standard_theme

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# same in ODIN
library(odin)

# create params
# n_dim=500; 
K_matr <- matrix(0,nrow = n_dim, ncol = n_dim)
# add edges (flows)
for (n_c in 1:n_dim) {
  nonzero_rows <- sort(unique(sample(1:n_dim, size = sample(0:(0.1*n_dim),size = 1), replace = F)))
  K_matr[nonzero_rows,n_c] <- runif(length(nonzero_rows), min = 0, max = 1)
  K_matr[n_c,n_c] <- 0; K_matr[n_c,n_c] <- -sum(K_matr[,n_c])
}
# Define the initial conditions
initial_state <- runif(n_dim, min=0, max=1); initial_state=initial_state/sum(initial_state)

# create ODIN object
generator_lapl_dyn <- odin("ODE_tests/lapl_dyn_odin.R")
# create object
mod <- generator_lapl_dyn$new(user = list(n_dim=n_dim, K = K_matr, y0 = initial_state))
# ODIN
n_t_steps <- 500
system.time(y <- mod$run(seq(0, 5, length.out = n_t_steps)))
# compare to deSolve
system.time(solution <- ode(y=initial_state, times=seq(0,5,length.out=n_t_steps), 
                            func=lin_ode_system, parms=list(K=K_matr)))

solution %>% as.data.frame() %>% pivot_longer(!time) %>%
  ggplot() + geom_line(aes(x=time,y=value,group=name),alpha=1/4) + # facet_wrap(~name,scales = "free_y") + 
  xlab("t") + ylab("x(t)") + scale_x_continuous(expand=expansion(0.01,0)) + scale_y_log10() +
  theme_bw() + standard_theme
# are they identical?
sum(abs(y[,2:ncol(y)]-solution[,2:ncol(solution)]))

# try sample Lorenz attractor model
# generator <- odin("ODE_tests/lorenz.R")
# mod <- generator$new()
# tt <- seq(0, 100, length.out = 2e4)
# system.time(y <- mod$run(tt))
# pairs(y[, -1L], panel = lines, lwd = .2, col = "#00000055")
# 
# ###
# # Lorenz model in vectorised form
# generator <- odin("ODE_tests/lorenz4D_vano2006.R")
# # parameters to pass in
# pars <- list(r = c(1.00, 0.72, 1.53, 1.27),
#              a = rbind(c(1.00, 1.09, 1.52, 0.00),
#                        c(0.00, 1.00, 0.44, 1.36),
#                        c(2.33, 0.00, 1.00, 0.47),
#                        c(1.21, 0.51, 0.35, 1.00)),
#              y0 = c(0.3013, 0.4586, 0.1307, 0.3557))
# # create object
# mod <- generator$new(user = pars)
# # mod <- gen$new(user = pars)
# t <- seq(0, 2000, length.out = 10001)
# system.time(y <- mod$run(t))
# pairs(y[, -1], panel = lines, col = "#00000055", lwd = 0.2)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# https://mrc-ide.github.io/deterministic-malaria-model//index.html

# library(ICDMM)

# function (age = c(0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 1.75, 2, 
#                   3.5, 5, 7.5, 10, 15, 20, 30, 40, 50, 60), EIR = 10, ft = 0.4, 
#           admin2 = "Tororo", time = 365) {
#   mpl <- model_param_list_create(num_int = 1)
#   state <- equilibrium_init_create(age_vector = age, EIR = EIR, 
#                                    ft = ft, model_param_list = mpl, het_brackets = 5, admin_unit = admin2)
#   generator <- odin_model
#   state_use <- state[names(state) %in% coef(generator)$name]
#   mod <- generator(user = state_use, use_dde = TRUE)
#   tt <- seq(0, time, 1)
#   mod_run <- mod$run(tt)
#   out <- mod$transform_variables(mod_run)
#   hum <- list(S = out$S, T = out$T, D = out$D, A = out$A, U = out$U, 
#               P = out$P)
#   humsum <- lapply(hum, function(x) {
#     apply(x, sum, MARGIN = 1)
#   })
#   df <- as.data.frame(matrix(unlist(humsum), nrow = length(tt)))
#   colnames(df) <- c("S", "T", "D", "A", "U", "P")
#   df$t <- tt
#   brks <- seq(from = 0, to = time, by = 365)
#   ret <- ggplot(melt(df, id.vars = "t"), 
#                 aes(x = t, y = .data$value, col = .data$variable)) + geom_line() + 
#     scale_colour_manual(values = c("#000000", "#CC0000", "#339900", "#3333FF", "#CC9933", "#CC3399"),
#  name = "Compartment", labels = c("S", "T", "D", "A", "U", "P")) + 
#     scale_x_continuous(breaks = brks, labels = 0:(length(brks) - 1)) + xlab("Years") + ylab("Proportion of population")
#   return(list(plot = ret, dat = out))
# }
