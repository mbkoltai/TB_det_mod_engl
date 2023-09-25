# ODE system
deriv(y[]) <- sum(Ky[i, ])
Ky[,] <- K[i, j] * y[j]
# initial conditions
initial(y[]) <- y0[i]
# user-supplied parameters
y0[] <- user()
K[,] <- user()
n_dim <- user()

# n_spp <- ncol(K)
dim(y) <- n_dim
dim(y0) <- n_dim
dim(K) <- c(n_dim, n_dim)
dim(Ky) <- c(n_dim, n_dim)

# solver
# config(base) <- "lv4"