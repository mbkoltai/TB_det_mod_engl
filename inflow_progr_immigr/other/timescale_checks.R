source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# =============================================================================
# ETS main plots
# =============================================================================

ETS_timesinceent_ukentyr <- read_csv(
  "data/ETS files/ETS_timesinceent_ukentyr_100226_v2_NEW_TSE.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# CHECK IF IDENTICAL

ETS_timesinceent_ukentyr %>%
  filter(grepl("African|India|Bangl|Pakist", ethgrp)) %>%
  rename(country=ethgrp, value=n) %>%
  mutate(
    country = case_when(
      grepl("Afric", country) ~ "Sub_Saharan_Africa",
      grepl("Bangl", country) ~ "Bangladesh",
      grepl("Pakist", country) ~ "Pakistan",
      grepl("India", country) ~ "India",
      .default = country),
    tse = year - ukentyr,
    n_tse = ceiling((tse+1) / 2)          # match your existing bracket logic
  ) %>%
  group_by(country, year, n_tse) %>%
  summarise(value = sum(value, na.rm=T), .groups="drop") %>%
  mutate(source = "raw") %>%
  bind_rows(
    imap_dfr(
      l_params$data$l_ets_plot_multi_cntr, ~ .x$df_ets_plot %>%
        mutate(country = .y) ) %>%
      group_by(country, year, n_tse) %>%
      summarise(value = sum(value, na.rm=T), .groups="drop") %>%
      mutate(source = "aggregated") ) %>%
  filter(n_tse<=30) %>% 
ggplot(aes(x = n_tse*2, y=value, colour = source, group = source)) +
  facet_grid(str_wrap(country, width=10) ~ year, scales="free_y") +
  geom_point(shape=21,alpha=1/2) + geom_line() +
  labs(y = "number of cases", x = "TSE (years)", colour = NULL) +
  theme_bw() +
  l_params$joint$standard_theme +
  theme(strip.text.y = element_text(angle=0),legend.position="top")


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT FOR PAPER
# BY TSE

# helper to run both versions
walk(
  list(
    list(bracket=FALSE, suffix=""),
    list(bracket=TRUE,  suffix="_2yr_brackets")
  ),
  function(cfg) {

    # --- shared base ---
    base_tse <- ETS_timesinceent_ukentyr %>%
      filter(grepl("African|India|Bangl|Pakist", ethgrp)) %>%
      rename(country=ethgrp, value=n) %>%
      mutate(
        country = case_when(
          grepl("Afric", country) ~ "Sub-Sah. Africa",
          grepl("Bangl", country) ~ "Bangl.",
          .default = country),
        tse = year - ukentyr
      )

    base_age <- base_tse   # same filters/renames, just group differently

    # --- TSE plot ---
    df_tse <- base_tse %>%
      { if (cfg$bracket)
          mutate(., tse = floor(tse / 2) * 2)   # 0,1->0  2,3->2  etc
        else . } %>%
      group_by(country, year, tse) %>%
      summarise(value=sum(value, na.rm=T), .groups="drop") %>%
      group_by(country, year) %>%
      mutate(max_tse_with_data = max(tse[value > 0], na.rm=T)) %>%
      filter(tse <= max_tse_with_data) %>%
      ungroup()

    x_lab_tse <- if (cfg$bracket) {"TSE (2-yr bracket start)"} else {"time-since-entry (TSE)"}

    p_tse <- ggplot(df_tse, aes(x=tse, y=value, group=1)) +
      facet_grid(str_wrap(country, width=10) ~ year, scales="free") +
      geom_line() +
      labs(x=x_lab_tse, y="number of cases") +
      theme_bw() + l_params$joint$standard_theme +
      theme(strip.text.y = element_text(angle=0, size=18))

    ggsave(
      paste0("output/inflow_progr_immigr/other/ETS_data/TSE_distrib", cfg$suffix, ".png"),
      plot=p_tse, width=44, height=22, units="cm"
    )

    # --- age plot ---
    df_age <- base_age %>%
      { if (cfg$bracket)
          mutate(., age = floor(age / 2) * 2)
        else . } %>%
      group_by(country, year, age) %>%
      summarise(value=sum(value, na.rm=T), .groups="drop")

    x_lab_age <- if (cfg$bracket) "age (2-yr bracket start)" else "age"

    p_age <- ggplot(df_age, aes(x=age, y=value, group=1)) +
      facet_grid(str_wrap(country, width=10) ~ year, scales="free") +
      geom_line(alpha=3/4) +
      labs(x=x_lab_age, y="number of cases") +
      theme_bw() + l_params$joint$standard_theme +
      theme(strip.text.y = element_text(angle=0, size=18))

    ggsave(
      paste0("output/inflow_progr_immigr/other/ETS_data/age_distrib", cfg$suffix, ".png"),
      plot=p_age, width=44, height=22, units="cm"
    )

    message("saved: ", cfg$suffix)
  }
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# =============================================================================
# plot cases by TSE, compare to simple exponential
# =============================================================================

local({

  load("inflow_progr_immigr/l_params.Rdata")
  
  list_out <- l_params$data$l_ets_plot_multi_cntr
  
df_plot <- imap_dfr(
  list_out, ~ .x$df_ets_plot %>%
      mutate(country=.y) ) %>%
  group_by(country, year, n_tse) %>%
  summarise(value=sum(value, na.rm=T), .groups="drop") %>%
  mutate(TSE=paste0((n_tse-1)*2, "-",n_tse*2),
    TSE=factor(TSE,levels=unique(TSE))) %>%
  group_by(country, year) %>%
  mutate(
    n_all_case=sum(value),
    share_ann_cases=value / n_all_case
  ) %>%
  filter(n_tse <= 15)  
  
  # print(levels(df_plot$TSE))

  lambda <- 1/8
  exp_curve <- abs(diff(exp(-2*lambda*(0:max(df_plot$n_tse)) ) + 1))
  exp_curve[1] <- exp_curve[1]/2
  exp_df <- tibble(n_tse=1:max(df_plot$n_tse), # with(list(lambda=1/8),
      expected=exp_curve ) %>%
    mutate( TSE=factor(
      paste0((n_tse-1)*2,"-",n_tse*2),
      levels=levels(df_plot$TSE) ) ) 
  
  # %>%  filter(n_tse<=15)
  
ggplot(df_plot,
       aes(x=TSE, y=share_ann_cases, group=year, fill=year)) +
  facet_wrap(~country) +
  geom_col(position="dodge",alpha=1/2,color="black",linewidth=1/8 ) +
  geom_crossbar( data=exp_df,
    aes(x=TSE, y=expected, ymin=expected, ymax=expected),
    inherit.aes=F, colour="red", width=0.9 ) +
  labs(fill="",y="% of all cases in given year") + 
  ggtitle(paste0("sigma_F=1/",1/lambda)) +
  theme_bw() +
  l_params$joint$standard_theme + 
  theme(# legend.position ="none",
    legend.key.height=unit(3,"cm"))

})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# =============================================================================
#  SEIR model with open population (inflow + outflow) and arrival-year cohorts
# =============================================================================
#
#  WHAT THIS DOES
#  --------------
#  * Standard SEIR dynamics (Susceptible -> Exposed -> Infectious -> Recovered).
#  * Open population: people enter (immigration / births) and leave (mortality mu).
#  * The population is split into COHORTS by year of arrival. Cohort 1 is the
#    founding population present at t=0; cohort k (k > 1) receives its arrivals
#    only during year k. Transmission is well-mixed across all cohorts (everyone
#    shares the same force of infection), but we keep separate compartments per
#    cohort so we can read off how the epidemic plays out within each arrival
#    group.
#  * A 5th column per cohort, "Cinc", is a ledger that accumulates new infections
#    so you can track CASES by cohort, not just current prevalence.
#
#  TIME UNIT: years (mu=1/80 => ~80-year life expectancy).
# =============================================================================

# library(deSolve)

# -----------------------------------------------------------------------------
#  STATE LAYOUT  (this is the part the original code got wrong)
# -----------------------------------------------------------------------------
#  We store the state as a C x 5 matrix X, with columns:
#      [, 1]=S     [, 2]=E     [, 3]=I     [, 4]=R     [, 5]=Cinc
#  and one row per cohort.
#
#  deSolve works with a flat vector, so we flatten with as.vector() and rebuild
#  with matrix(). The CRITICAL rule: the flatten and the rebuild must use the
#  SAME ordering. R's as.vector() is COLUMN-major, so we must rebuild with
#  matrix(state, ncol=5) WITHOUT byrow=TRUE. Using byrow=TRUE (as in the
#  original) scrambles the compartments AND permutes the derivative vector
#  relative to the state vector, which silently corrupts the whole solve.
# -----------------------------------------------------------------------------

# helper: matrix of one compartment over time, columns=cohorts
get_compartment <- function(df, comp, C) {
  cols <- paste0(comp, "_", seq_len(C))
  as.matrix(df[, cols, drop=FALSE])
}

seir_cohort <- function(t, state, params) {
  with(params, {
    X <- matrix(state, ncol=6)        # was 5: cols 5 & 6 are now both ledgers
    C <- nrow(X)
    S <- X[, 1]; E <- X[, 2]; I <- X[, 3]; R <- X[, 4]

    N      <- sum(X[, 1:4])             # living pop only; cols 5,6 are tallies
    I_tot  <- sum(I)
    lambda <- beta * I_tot / N

    A <- matrix(c(
      -mu,    0,            0,           0,
       0,  -(sigma + mu),  sigma,        0,
       0,    0,        -(gamma + mu),  gamma,
       0,    0,            0,         -mu
    ), nrow=4, byrow=TRUE)

    active <- floor(t) + 1
    dX <- matrix(0, nrow=C, ncol=6)
    for (k in seq_len(C)) {
      dX[k, 1:4] <- X[k, 1:4] %*% A

      new_inf  <- lambda * S[k]         # S -> E  (acquisition)
      dX[k, 1] <- dX[k, 1] - new_inf
      dX[k, 2] <- dX[k, 2] + new_inf

      dX[k, 5] <- new_inf               # ledger A: locally-acquired infections
      dX[k, 6] <- sigma * E[k]          # ledger B: progressions to infectious (E -> I)

      if (k == active && active <= C) {
        dX[k, 1] <- dX[k, 1] + inflowS[k]
        dX[k, 2] <- dX[k, 2] + inflowE[k]
        dX[k, 4] <- dX[k, 4] + inflowR[k]
      }
    }
    list(as.vector(dX))
  })
}

# -----------------------------------------------------------------------------
#  PARAMETERS AND INITIAL CONDITIONS
# -----------------------------------------------------------------------------
list_out <- local({

C <- 200   # number of arrival-year cohorts

params <- list(
  beta=0.2,        # transmission rate
  sigma=1/2,      # 1 / latent period (E -> I)
  gamma=1/2,      # 1 / infectious period (I -> R)
  mu=1/80      # background mortality (and outflow) rate
)

# per-cohort yearly inflow (50 susceptibles/yr into each cohort during its year)
params$inflowS <- rep(50, C)
params$inflowE <- rep(50,  C)
params$inflowR <- rep(50,  C)

# initial matrix: cohorts start EMPTY and fill up when their arrival year comes.
# The founding population lives in cohort 1, with one exposed person to seed the
# epidemic (otherwise I_tot=0 and nothing ever happens).
X0 <- matrix(0, nrow=C, ncol=6)
X0[1, 1] <- 1000
X0[1, 2] <- 1



# flatten to the vector deSolve integrates, and NAME the slots so the output
# columns come back labelled (S_1, E_1, ..., Cinc_10). Names follow the same
# column-major order as as.vector(X0): all S, then all E, etc.
state <- as.vector(X0)
compartments <- c("S", "E", "I", "R", "Acq", "Prog")   # Acq=S->E, Prog=E->I
names(state) <- as.vector(vapply(
  compartments,
  function(cm) paste0(cm, "_", seq_len(C)),
  character(C)
))

times <- seq(0, C, by=1)   # 60 years; cohorts 1..10 arrive over the first 10

# -----------------------------------------------------------------------------
#  SOLVE
# -----------------------------------------------------------------------------
#  Note: the yearly inflow is a step function (a discontinuous right-hand side).
#  lsoda is more robust to that than a fixed Runge-Kutta like ode45, so we use
#  it here. If you prefer ode45, keep the step size small.
out <- ode(
  y  =state,
  times=times,
  func =seir_cohort,
  parms=params,
  method="lsoda"
)
out <- as.data.frame(out)

return(list("out"=out,"params"=params,"C"=C))

})

# -----------------------------------------------------------------------------
#  POST-PROCESSING: pull out per-cohort series
# -----------------------------------------------------------------------------

# cumulative cases, per cohort
annual_progression <- apply(get_compartment(list_out$out, "Prog", list_out$C), 2, diff)
# annual_incidence <- apply(get_compartment(list_out$out, "Acq", list_out$C), 2, diff)

exp_curve <- abs(diff(exp(-list_out$params$sigma*(0:21))))
exp_curve[1] <- exp_curve[1]/2

# PLOT: for each year, distrib of cases by TSE
annual_progression %>% as.data.frame() %>% 
  mutate(time=row_number()) %>%
  pivot_longer(!time) %>%
  mutate(TSE=time-as.numeric(gsub("Prog_","",name))) %>%
  group_by(time) %>%
  mutate(total_ann_cases=sum(value),
        prop_ann_cases=value/total_ann_cases) %>%
  filter(TSE>=0 & TSE<=20) %>%
  filter(time>=100 & time<=150) %>%
ggplot(aes(x=TSE,y=prop_ann_cases,group=time,color=time)) + 
  geom_line(alpha=1/2) + geom_point(shape=21,alpha=1/2,size=2) + 
  geom_line(data=data.frame(TSE=0:20,
    prop_ann_cases=exp_curve,time=1), color="red" ) +
  scale_x_continuous(breaks=seq(0,20,2) ) +
  labs(y="proportion of annual cases") +
  theme_bw() + l_params$joint$standard_theme
