# packages we will need ---------------------------------------------------
library(deSolve)    # for ode solvers
library(socialmixr) # for population data
library(ggplot2)    # for plotting
library(zoo)        # for plotting
library(patchwork)  # for plotting


# prepare the data --------------------------------------------------------
contact_data <- contact_matrix(
    polymod,
    countries = "United Kingdom",
    age.limits = c(0,20,65),
    symmetric = TRUE
)

contact_matrix <- t(contact_data$matrix)
demography_vector <- contact_data$demography$population

initial_conditions <- matrix(
    c(S = 1-(1e-6), E = 0, I = 1e-6, R = 0),
    nrow = nrow(contact_matrix),
    ncol = 4L,
    byrow = TRUE
)

vac_start_times <- rep(100, nrow(contact_matrix))
vac_end_times <- rep(250, nrow(contact_matrix))
nu <- rep(0.0001, nrow(contact_matrix))
# vac_start_times <- vac_start_times
# vac_end_times <- vac_end_times

alpha <- 1/3
beta <- 1.5/7
gamma <- 1/7


time_end <- 600
increment <- 1

# Basic R version ---------------------------------------------------------
seirv_r <- function(
        initial_conditions,
        alpha,
        beta,
        gamma,
        vac_start_times,
        vac_end_times,
        nu,
        contact_matrix,
        demography_vector,
        time_end,
        increment = 1
) {
    # scale the contact matrix
    cm <- contact_matrix / max(Re(eigen(contact_matrix)$values))
    cm <- cm / demography_vector

    # pull out the number of age categories
    n_age <- nrow(contact_matrix)

    # scale the initial conditions to the population level and convert to vector
    init <- c(initial_conditions * demography_vector)

    # pull out the indices that will be used for the odes
    s_index <- 1:n_age
    e_index <- s_index + n_age
    i_index <- e_index + n_age
    r_index <- i_index + n_age

    # pull out the
    .ode <- function(t, y, params, ...) {

        S <- y[s_index]
        E <- y[e_index]
        I <- y[i_index]
        R <- y[r_index]

        idx <- vac_start_times <= t & t < vac_end_times
        StoV <- nu * idx * S

        StoE <- beta * S * cm %*% I
        EtoI <- alpha * E
        ItoR <- gamma * I

        dS <- -StoE - StoV
        dE <- StoE - EtoI
        dI <- EtoI - ItoR
        dR <- ItoR

        list(c(dS, dE, dI, dR))
    }

    deSolve::ode(
        y = init,
        times = seq(from = 0, to = time_end, by = increment),
        func = .ode,
        params = NULL
    )

}

out_r <- seirv_r(
    initial_conditions,
    alpha,
    beta,
    gamma,
    vac_start_times = vac_start_times,
    vac_end_times = vac_end_times,
    nu = nu,
    contact_matrix,
    demography_vector,
    time_end,
    increment )

(p1 <- autoplot(zoo(out_r[,c(8,9,10)]), facets = NULL))


# code to generate C version ----------------------------------------------
.generate_c_seirv <- function(outfile, n) {

    # functions to generate text for the derivatives
    .s_to_e_string <- function(i) {
        index <- seq_len(n) - 1L
        matrix <- paste(sprintf("m_%d_%d * y[%d]", i, index, 2*n + index), collapse = " + ")
        sprintf("y[%d]*beta*(%s)", i, matrix)
    }

    .s_to_v_string <- function(i) {
        sprintf("y[%d]*nu_%d*(vac_start_%d <= *t && *t < vac_end_%d)", i, i, i, i)
    }

    .e_to_i_string <- function(i) {
        sprintf("alpha*y[%d]", n + i)
    }

    .i_to_r_string <- function(i) {
        sprintf("gamma*y[%d]", 2*n + i)
    }

    .ds_string <- function(i) {
        sprintf("ydot[%d] = -%s -%s", i, .s_to_e_string(i), .s_to_v_string(i))
    }

    .de_string <- function(i) {
        sprintf("ydot[%d] = %s -%s", n + i, .s_to_e_string(i), .e_to_i_string(i))
    }

    .di_string <- function(i) {
        sprintf("ydot[%d] = %s -%s", 2*n + i, .e_to_i_string(i), .i_to_r_string(i))
    }

    .dr_string <- function(i) {
        sprintf("ydot[%d] = %s", 3*n + i, .i_to_r_string(i))
    }

    .derivs <- function(n) {
        top <- "void derivs (int *neq, double *t, double *y, double *ydot, double *yout, int *ip) {"
        index <- seq_len(n) - 1L
        s <- sapply(index, .ds_string)
        e <- sapply(index, .de_string)
        i <- sapply(index, .di_string)
        r <- sapply(index, .dr_string)
        middle <- paste0("\t", c(s,e,i,r), ";")
        bottom <- "}"
        c(top, "", middle,"", bottom)
    }

    # open file connection
    f <- file(outfile, open = "w")

    # helper function to save with an extra newline
    .write_with_newline <- function(txt) {
        writeLines(c(txt, ""), f)
    }

    # include R.h
    .write_with_newline("#include <R.h>")

    # define the global parameter variables
    length <- n*n + 3L*(n+1L)
    txt <- sprintf("static double parms[%d];", length)
    .write_with_newline(txt)

    # define alpha
    .write_with_newline("#define alpha parms[0]")

    # define beta
    .write_with_newline("#define beta parms[1]")

    # define gamma
    .write_with_newline("#define gamma parms[2]")

    # define the vaccination times
    index <- seq_len(n) - 1L
    starts <- sprintf("#define vac_start_%d parms[%d]", index, 3L + index)
    ends <- sprintf("#define vac_end_%d parms[%d]", index, n + 3L + index)
    txt <- c(starts, "", ends)
    .write_with_newline(txt)

    # define nu
    index <- seq_len(n) - 1L
    txt <- sprintf("#define nu_%d parms[%d]", index, 3 + 2*n + index)
    .write_with_newline(txt)

    # define matrix
    index <- seq_len(n^2) - 1L
    rows <- rep(seq_len(n) - 1L, times = n)
    cols <- rep(seq_len(n) - 1L, each = n)
    txt <- sprintf("#define m_%d_%d parms[%d]", rows, cols, 3*(n+1) + index)
    .write_with_newline(txt)

    # add initializer function
    length <- n*n + 3L*(n+1L)
    top <- "void initmod(void (* odeparms)(int *, double *)) {"
    middle <- sprintf("\tint N = %d;", length)
    middle <- c(middle, "\todeparms(&N, parms);")
    bottom <- "}"
    txt <- c(top, "", middle,"", bottom)
    .write_with_newline(txt)

    # add derivatives function
    txt <- .derivs(n)
    .write_with_newline(txt)

    close(f)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# save the compiled code
f <- tempfile(fileext = ".c")
.generate_c_seirv(f, nrow(contact_matrix))

# compile and load
dir <- setwd(dirname(f))
cmd <- sprintf("R CMD SHLIB %s", basename(f))
system(cmd)
so <- sub(".c", ".so", basename(f), fixed=TRUE)
dyn.load(so)
setwd(dir)

# prepare data for compiled ODE
# scale the contact matrix
cm <- contact_matrix / max(Re(eigen(contact_matrix)$values))
cm <- cm / demography_vector
init <- c(initial_conditions * demography_vector)

microbenchmark::microbenchmark(
    out_r = seirv_r( initial_conditions,
        alpha,        beta,        gamma,
        vac_start_times = vac_start_times,
        vac_end_times = vac_end_times,
        nu = nu,
        contact_matrix,         demography_vector,
        time_end,         increment ),
    # C code
    out_c = ode( init,
    times = seq(from = 0, to = time_end, by = increment),
    func = "derivs",
    parms = c(alpha, beta, gamma, vac_start_times, vac_end_times, nu, cm),
    dllname = tools::file_path_sans_ext(so),
    initfunc = "initmod") )

# C solution
sol_from_c <- ode( init, times = seq(from = 0, to = time_end, by = increment),
                   func = "derivs",
                   parms = c(alpha, beta, gamma, vac_start_times, vac_end_times, nu, cm),
                   dllname = tools::file_path_sans_ext(so), initfunc = "initmod")

(p2 <- autoplot(zoo(sol_from_c[,c(8,9,10)]), facets = NULL))


# compare plot
p1 + p2
