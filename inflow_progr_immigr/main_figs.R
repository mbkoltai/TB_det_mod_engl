# load libraries
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
load("inflow_progr_immigr/l_params.Rdata")
base_folder <- "repo_output/red_foi_exp_decay/"

### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOT: immigr trend vs case numbers

local({

  save_flag <- F

  model_spec_folder <- "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN/"
  
ETS_timesinceent_ukentyr <- read_csv(
  "data/ETS files/ETS_timesinceent_ukentyr_100226_v2_NEW_TSE.csv")

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# panel 2

df_imm_trends <- l_params$data$migr_journ |> 
  bind_rows(.id="ethn") |>  # $status_year_end
  filter(year==year_issued, year<=2019) |>
  group_by(ethn,year) |>
  summarise(value=sum(value)) |>
  mutate(type="Migrant Journey") |>
  bind_rows(
    l_params$data$l_migr |>
      filter(grepl("Bangladesh|India|Pakistan|Sub_Saharan_Africa|SAHARAN",region),
             #  %in% c("Bangladesh","India","Pakistan","Sub_Saharan_Africa")
             grepl("IPS",name), year<=2019) |>
      mutate(type="International Passenger Survey (IPS)") |>
      rename(ethn=region) |> select(!name)
  ) |>
  mutate(ethn=ifelse(grepl("SUB-SAHAR|Sub_Sahar",ethn),"Sub-Saharan Africa",ethn)) |>
  filter(grepl("Migrant",type) | 
      (grepl("Int",type) & year %in% 2002:2004)) #  & grepl("Africa",ethn) 

df_turn_point_case <- df_imm_trends |> 
                  filter( grepl("Migrant",type) & 
                    ((grepl("Bangl",ethn) & year==2011) |
                            (grepl("India",ethn) & year==2012) |
                            (grepl("Pakist",ethn) & year==2013) |
                            (grepl("Africa",ethn) & year==2006))  )
df_turn_point_imm <- df_imm_trends |> 
                  filter( grepl("Migrant",type) &  
                      ( (grepl("Bangl",ethn) & year==2009) |
                            (grepl("India",ethn) & year==2009) |
                            (grepl("Pakist",ethn) & year==2011) |
                            (grepl("Africa",ethn) & year==2004) )
                    )

p2_imm <- df_imm_trends |>
  filter(year %in% 2002:2018) |>
ggplot(aes(x=year,y=value,group=type,color=type)) + # 
  facet_wrap(~ethn,scales="free_y",nrow = 4) +
  geom_line(linetype="dashed") + # linewidth=2/3
  geom_point(shape=21,size=3.5) +
  geom_point(data=df_turn_point_case,color="red2",size=3.5) +
  geom_point(data=df_turn_point_imm,color="steelblue",size=3.5) +
  scale_x_continuous(breaks=seq.default(2002,2018,4)) +
  scale_y_continuous(limits=c(0,NA)) +
  scale_color_manual(values=c("grey26","black")) +
  geom_vline(xintercept=c(2006,2018),linetype="dashed") +
  labs(x="",y="Number of arrivals",color="") +
  theme_bw() + l_params$joint$standard_theme +
  theme(legend.position="none") + 
  theme(axis.text.x=element_text(angle=0))

# print(p2_imm)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# panel 3: fits with constant FoI

p3_fits <- local({

  if (!exists("l_all_models")) {
      source("inflow_progr_immigr/functions/load_qs_files.R") 
    }
  
  save_flag <- F

  if (!exists("l_params")) {
    load(
      list.files(pattern=".Rdata",
                    path=paste0(base_folder,
                            model_spec_folder),
                    full.names=T)[1]
      )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }

  # ── unpack metadata ───────────────────────────────────────────────────────
  model_tags <- unname(attr(df_multi_mod_par_sampl, "meta")$model_tags)

  # keep the three constant-FoI versions: both fixed, constant-CoB, constant-UK
  keep_tags <- model_tags[1:3]

meta <- list(
  base_folder=paste0("output/inflow_progr_immigr/mcmc/",
                               "red_foi_exp_decay/"),
  model_tags=model_tags,
  model_colours=attr(df_multi_mod_par_sampl, "meta")$model_colours,
  model_labels_short=setNames(
    c("constant-FoI-all", "constant-FoI-CoB", "constant-FoI-UK",
      "start yr=2000", "start yr=2005",
      "start yr=2010"), # , "start yr=2010,\nPAK=2005"
    model_tags)
)

attr(l_all_models, "meta") <- meta
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags

  # drop the model versions we don't want, before rebuilding the df
  # l_all_models <- l_all_models[names(l_all_models) %in% keep_tags]
  l_all_models <- l_all_models[sub("_NONLIN$", "", names(l_all_models)) %in% keep_tags]
  names(l_all_models) <- sub("_NONLIN$", "", names(l_all_models))   # <- this line
  
  
  l_data   <- l_params$data$l_ets_plot_multi_cntr
  data_yrs <- unique(l_data$India$df_ets_plot$year)
  y_fixed  <- F

  # ── reconstruct df from list-of-lists ────────────────────────────────────
  df_time_trend <- map2_dfr(
  l_all_models, names(l_all_models),
  function(l_model, mod_name) {
    imap_dfr(l_model, function(df_eth, eth_name) {

      llh_val <- as.numeric(attr(df_eth, "LLH"))

      df_eth |>
        filter(year %in% 2006:2018) |>
        group_by(year, n_sim) |>
        summarise(value=sum(value),.groups="drop") |>
        mutate(
          eth  =eth_name,
          model=mod_name,
          LLH  =llh_val     # scalar, same for all rows
        )
    })
  }
) |>
  group_by(model, eth) |>
  mutate(
    LLH  =mean(LLH),
    model=factor(model, levels=keep_tags)   # restrict factor levels to the 3 kept
  ) |>
  ungroup() |>
    mutate(eth=ifelse(grepl("Africa",eth),"Sub-Saharan Africa",eth))

  # ── mean trajectory + Poisson 95% ribbon per model × eth × year ───────────
  df_mean <- df_time_trend |>
    group_by(model, eth, year) |>
    summarise(mean_val=mean(value), .groups="drop") |>
    mutate(
      lo=qpois(0.025, mean_val),
      hi=qpois(0.975, mean_val)
    )

  df_llh <- df_time_trend |>
    group_by(model, eth) |>
    summarise(LLH  =unique(LLH),
              value=max(value),.groups="drop")

  df_data <- imap(l_data,
    ~.x$df_ets_plot |> mutate(eth =.y)) |>
    bind_rows() |>
    group_by(year, eth) |>
    summarise(data=sum(value, na.rm=T),.groups="drop") |>
    mutate(eth=ifelse(grepl("Africa",eth),"Sub-Saharan Africa",eth))


  df_turn_point <- df_data |>
                  filter( (grepl("Bangl",eth) & year==2011) |
                            (grepl("India",eth) & year==2012) |
                            (grepl("Pakist",eth) & year==2013) |
                            (grepl("Africa",eth) & year==2006) )

  df_turn_point_imm <- df_data |>
                  filter( (grepl("Bangl",eth) & year==2009) |
                            (grepl("India",eth) & year==2009) |
                            (grepl("Pakist",eth) & year==2011) |
                            (grepl("Africa",eth) & year==2004)
                    )

  # ── plot ──────────────────────────────────────────────────────────────────
  p <- df_mean |>
    ggplot(aes(x=year, colour=model)) +
    facet_wrap(~eth, scales=ifelse(y_fixed, "fixed", "free_y"), nrow = 4) +
    # Poisson 95% ribbon, tinted by model
    geom_ribbon(aes(ymin=lo, ymax=hi, fill=model, group=model),
                alpha=0.2, colour=NA) +
    # mean trajectory
    geom_line(aes(y=mean_val, group=model), linewidth=0.7) +
    # data: thin dashed black connecting line + empty black circles
    geom_vline(xintercept=c(2006,2018), linetype="dashed") +
    geom_line(data=df_data,
              aes(x=year, y=data, group=eth),
              colour="black", linewidth=0.4, linetype="dashed",
              inherit.aes=F) +
    geom_point(data=df_data,
               aes(x=year, y=data),
               shape=21, fill=NA, colour="black",
               size=3.5, stroke=0.6,
               inherit.aes=F) +
    # highlight turning point year
    geom_point(data=df_turn_point,aes(x=year,y=data),color="red2",size=3.5,
               inherit.aes=F) +
    geom_point(data=df_turn_point_imm,aes(x=year,y=data),color="steelblue",size=3.5,
               inherit.aes=F) +
    scale_colour_manual(name= "",
                        values=model_colours,
                        labels=model_labels_short) +
    scale_fill_manual(  name  ="",
                        values=model_colours,
                        labels=model_labels_short) +
    scale_x_continuous(breaks=seq(min(data_yrs), max(data_yrs), 4)) +
    scale_y_continuous(limits=c(0, NA)) +
    xlab("") + ylab("Number of diagnosed cases") +
    guides(colour=guide_legend(override.aes=list(alpha=1,linewidth=1.5)),
           fill=guide_legend(override.aes=list(alpha=1, linewidth=1.5))
      ) +
    theme_bw() + l_params$joint$standard_theme +
    theme(legend.position="none") +
    theme(axis.text.x=element_text(angle=0))

  # print(p)
})

# print(p2_imm)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# COMBINE
library(patchwork)
p_comb <- (p2_imm | p3_fits) +
  plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=32, face="bold"),
        plot.margin=margin(5, 12, 5, 12)
    #    plot.background=element_rect(colour="grey40", linewidth=0.5)
    )

if (save_flag) {
ggsave(plot = p_comb,"repo_output/main_figs/fig1_imm_case_trend_ribbon.png",
  width=4e3,height=4e3,units="px",dpi=300)
}

print(p_comb)

})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ONE PLOT TYPE AND ALL ETHNICITIES — with a second (row) dimension

local({

  # master copy, stripped once, never mutated inside the loop
  l_all_models_master <- l_all_models
  names(l_all_models_master) <- sub("_NONLIN$", "", names(l_all_models_master))

for (k_num in 1:5) { #
  save_flag <- T

  # ══ GLOBAL KNOBS ═════════════════════════════════════════════════
  plot_type   <- c("cases_year","tse","age",
                   "age_band_year","tse_band_year")[k_num]
  sel_models  <- c(1, 4)
  sel_ethn    <- names(l_params$cntr_spec)   # panel columns
  filter_yrs  <- c(2010, 2018)      # row dim for "tse" / "age"
  age_targets <- c("30-39","40-49") # row dim for "age_band_year"
  tse_targets <- c("0-10","10-20","20-30")
  tse_band_yrs     <- diff(as.numeric(strsplit(tse_targets[1],"-")[[1]]))
  obs_col     <- "red"
  # ═════════════════════════════════════════════════════════════════

  # ── metadata ──────────────────────────────────────────────────────
  meta0          <- attr(df_multi_mod_par_sampl, "meta")
  model_tags_all <- unname(meta0$model_tags)
  model_tags     <- model_tags_all[sel_models]
  l_all_models   <- l_all_models_master[model_tags]

  model_colours      <- meta0$model_colours[model_tags]
  # colour overrides: both-fixed → faint grey; fit-2000 → stronger amber
  override_cols <- c(
    "cobtrendzero_uktrendzero_foicobfit_foiukfit"                   = "grey70",
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant" = "#D55E00"
  )
  for (tg in names(override_cols))
    if (tg %in% names(model_colours)) model_colours[tg] <- override_cols[tg]

  model_labels_short <- setNames(
    c("both-fixed", "\u03b2-CoB-fixed", "\u03b2-UK-fixed",
      "fit-2000", "fit-2005", "fit-2010")[sel_models],
    model_tags)

  l_data   <- l_params$data$l_ets_plot_multi_cntr
  data_yrs <- unique(l_data[[sel_ethn[1]]]$df_ets_plot$year)
  sel_yrs  <- data_yrs
  yr_brks  <- seq(min(data_yrs), max(data_yrs), 2)

  std_theme <- l_params$joint$standard_theme +
    theme(legend.position="top",
          strip.text=element_text(size=16))
  std_theme$axis.text.x$angle <- 0

  # helper: age → 10-yr bands ────────────────────────────────────────
  age_band_yrs <- 10
  age_range    <- c(10, 60)
  add_age_band <- function(df, age_rng=age_range) {
    df <- df |> ungroup() |>
      mutate(age_num=as.numeric(
        sub("\\[(\\d+),.*|^(\\d+)\\+$", "\\1\\2", as.character(age))))
    if (!is.null(age_rng))
      df <- df |> filter(age_num >= age_rng[1], age_num < age_rng[2])
    df |>
      mutate(age_band=paste0(floor(age_num/age_band_yrs)*age_band_yrs, "-",
                             floor(age_num/age_band_yrs)*age_band_yrs +
                               (age_band_yrs-1)),
             age_band=if_else(
               floor(age_num/age_band_yrs)*age_band_yrs >= 80,
               "80+", age_band))
  }

  # helper: n_tse → TSE bands ────────────────────────────────────────
  tse_yrs_per_step <- 2
  steps_per_band   <- tse_band_yrs / tse_yrs_per_step
  add_tse_band <- function(df) {
    df |> ungroup() |>
      mutate(
        tse_lo   = (ceiling(n_tse / steps_per_band) - 1) * tse_band_yrs,
        tse_band = paste0(tse_lo, "-", tse_lo + tse_band_yrs)
      ) |>
      select(-tse_lo)
  }

  # ── per-plot-type config ───────────────────────────────────────────
  cfg <- switch(plot_type,
    cases_year = list(
      xlab="year",
      ylab="total number of\ncases per year",
      discrete=FALSE, year_x=TRUE, has_rows=FALSE, row_levels=NULL,
      prep=function(df) df |> filter(year %in% 2006:2018) |>
        group_by(year, n_sim) |>
        summarise(simulated=sum(value), .groups="drop") |> rename(xval=year),
      prep_obs=function(df) df |> group_by(year) |>
        summarise(data=sum(value, na.rm=T), .groups="drop") |> rename(xval=year)),

    tse = list(
      xlab="time since entry (years)",
      ylab="number of cases",
      discrete=FALSE, year_x=FALSE, has_rows=TRUE, row_levels=filter_yrs,
      prep=function(df) df |> filter(year %in% filter_yrs) |>
        group_by(year, n_tse, n_sim) |>
        summarise(simulated=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=n_tse, rowval=year),
      prep_obs=function(df) df |> filter(year %in% filter_yrs) |>
        group_by(year, n_tse) |>
        summarise(data=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=n_tse, rowval=year)),

    age = list(
      xlab="age",
      ylab="number of cases",
      discrete=TRUE, year_x=FALSE, has_rows=TRUE, row_levels=filter_yrs,
      prep=function(df) df |> filter(year %in% filter_yrs) |>
        group_by(year, age, n_sim) |>
        summarise(simulated=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=age, rowval=year),
      prep_obs=function(df) df |> filter(year %in% filter_yrs) |>
        group_by(year, age) |>
        summarise(data=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=age, rowval=year)),

    age_band_year = list(
      xlab="year",
      ylab="number of cases",
      discrete=FALSE, year_x=TRUE, has_rows=TRUE, row_levels=age_targets,
      prep=function(df) df |> filter(year %in% sel_yrs) |> add_age_band() |>
        filter(age_band %in% age_targets) |>
        group_by(year, age_band, n_sim) |>
        summarise(simulated=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=year, rowval=age_band),
      prep_obs=function(df) df |> add_age_band() |>
        filter(age_band %in% age_targets) |>
        group_by(year, age_band) |>
        summarise(data=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=year, rowval=age_band)),

    tse_band_year = list(
      xlab="year",
      ylab="number of cases",
      discrete=FALSE, year_x=TRUE, has_rows=TRUE, row_levels=tse_targets,
      prep=function(df) df |> filter(year %in% sel_yrs) |> add_tse_band() |>
        filter(tse_band %in% tse_targets) |>
        group_by(year, tse_band, n_sim) |>
        summarise(simulated=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=year, rowval=tse_band),
      prep_obs=function(df) df |> add_tse_band() |>
        filter(tse_band %in% tse_targets) |>
        group_by(year, tse_band) |>
        summarise(data=sum(value, na.rm=T), .groups="drop") |>
        rename(xval=year, rowval=tse_band))
  )

  # ── build simulated + observed across models × ethnicities ────────
  df_sim <- imap_dfr(l_all_models, function(l_model, mod_name) {
    map_dfr(sel_ethn, function(eth_raw) {
      cfg$prep(l_model[[eth_raw]]) |>
        mutate(eth=eth_raw,
               model=factor(mod_name, levels=model_tags))
    })
  })

  df_obs <- map_dfr(sel_ethn, function(eth_raw) {
    cfg$prep_obs(l_data[[eth_raw]]$df_ets_plot) |>
      mutate(eth=eth_raw)
  })

  # ── collapse draws → mean + Poisson 95% ribbon ────────────────────
  grp_cols <- c("model", "eth", "xval", if (cfg$has_rows) "rowval")
  df_mean <- df_sim |>
    group_by(across(all_of(grp_cols))) |>
    summarise(mean_val=mean(simulated), .groups="drop") |>
    mutate(lo=qpois(0.025, mean_val),
           hi=qpois(0.975, mean_val))

  # keep facet order matching sel_ethn (full names)
  df_mean$eth <- factor(df_mean$eth, levels=sel_ethn)
  df_obs$eth  <- factor(df_obs$eth,  levels=sel_ethn)
  if (cfg$has_rows) {
    df_mean$rowval <- factor(df_mean$rowval, levels=cfg$row_levels)
    df_obs$rowval  <- factor(df_obs$rowval,  levels=cfg$row_levels)
  }

  # ── plot ──────────────────────────────────────────────────────────
  p <- ggplot(df_mean, aes(x=xval)) +
    geom_ribbon(aes(ymin=lo, ymax=hi, fill=model, group=model),
                alpha=0.25, colour=NA) +
    geom_line(aes(y=mean_val, colour=model, group=model), linewidth=0.7) +
    geom_point(data=df_obs, aes(y=data),
               colour=obs_col, alpha=1/2, size=3) +
    scale_colour_manual(name="", values=model_colours,
                        labels=model_labels_short) +
    scale_fill_manual(name="", values=model_colours,
                      labels=model_labels_short) +
    labs(x=cfg$xlab, y=cfg$ylab) +
    guides(colour=guide_legend(override.aes=list(alpha=1, linewidth=1.5), nrow=1),
           fill=guide_legend(nrow=1)) +
    theme_bw() + std_theme

  # ── faceting ──────────────────────────────────────────────────────
  if (cfg$has_rows) {
    if (requireNamespace("ggh4x", quietly=TRUE)) {
      p <- p + ggh4x::facet_grid2(rowval ~ eth,
                                  scales="free_y", independent="y")
    } else {
      message("ggh4x not installed — y is shared within each row; ",
              "small ethnicities may be squashed.")
      p <- p + facet_grid(rowval ~ eth, scales="free_y")
    }
  } else {
    p <- p + facet_wrap(~eth, nrow=1, scales="free_y")
  }

  # ── x scale ───────────────────────────────────────────────────────
  if (cfg$discrete) {
    p <- p + scale_x_discrete(breaks=show_every_nth(n=10))
  } else if (cfg$year_x) {
    p <- p + scale_x_continuous(breaks=yr_brks) +
      scale_y_continuous(limits=c(0, NA))
  } else {
    p <- p + scale_x_continuous()
  }

  print(p)

  if (cfg$has_rows) {
    fig_w <- 45; fig_h <- 24
  } else {
    fig_w <- 45; fig_h <- 13
  }

  if (save_flag) {
    plot_out <- paste0("repo_output/main_figs/all_ethn_one_plot_type/",
                       "byethn_", plot_type, ".png")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, p, width=fig_w, height=fig_h, units="cm", dpi=300)
  }

  }

})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### 4-panel composite — for ONE selected ethnic group ─────────────────────────────────
# show: 1) total # of cases per yr 
# 2) TSE distribution of cases in 2018
# 3) age distribution of cases in 2018
# 4) dynamics of age group 30-39

local({
  
  # library(patchwork)
  save_flag <- T

  # master copy, stripped once, never mutated inside the loop
  l_all_models_master <- l_all_models
  names(l_all_models_master) <- sub("_NONLIN$", "", names(l_all_models_master))
  
  for (k_ctr in 1:4) {
  # ══ GLOBAL KNOBS ═════════════════════════════════════════════════
  sel_models <- c(1, 2, 3, 4, 5)   # both-fixed, β-CoB, β-UK, fit-2000, fit-2005
  sel_ethn   <- names(l_params$cntr_spec)[k_ctr]
  filter_yr  <- 2018         # year used for the two distribution panels
  age_target <- "30-39"      # band used for panel D
  obs_col    <- "red"
  # ═════════════════════════════════════════════════════════════════
  
  if (!exists("l_params")) {
    load(
      list.files(pattern=".Rdata",
                 path=paste0(base_folder,
                             "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst_NONLIN/"),
                 full.names=T)[1]
    )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }
  
  # ── metadata (read ONCE, before df_multi_mod_par_sampl gets reassigned) ──────────
  meta0          <- attr(df_multi_mod_par_sampl, "meta")
  model_tags_all <- unname(meta0$model_tags)
  model_tags     <- model_tags_all[sel_models]

  # subset the stripped master (never mutate it), so each iteration is clean
  l_all_models <- l_all_models_master[model_tags]
  
  model_colours      <- meta0$model_colours[model_tags]
  model_labels_short <- setNames(
    c("both-fixed", "\u03b2-CoB-fixed", "\u03b2-UK-fixed",
      "fit-2000", "fit-2005", "fit-2010")[sel_models],
    model_tags)
  
  l_data   <- l_params$data$l_ets_plot_multi_cntr
  data_yrs <- unique(l_data[[sel_ethn]]$df_ets_plot$year)
  sel_yrs  <- data_yrs
  yr_brks  <- seq(min(data_yrs), max(data_yrs), 2)
  
  std_theme <- l_params$joint$standard_theme
  std_theme <- l_params$joint$standard_theme +
    theme(legend.position="top",
          plot.tag=element_text(size=30, face="bold"))
  std_theme$axis.text.x$angle <- 0
  
  # helper: age → 10-yr bands (from block 3) ────────────────────────
  age_band_yrs <- 10
  age_range    <- c(10, 60)
  add_age_band <- function(df, age_rng=age_range) {
    df <- df %>% ungroup() %>%
      mutate(age_num=as.numeric(
        sub("\\[(\\d+),.*|^(\\d+)\\+$", "\\1\\2", as.character(age))))
    if (!is.null(age_rng))
      df <- df %>% filter(age_num >= age_rng[1], age_num < age_rng[2])
    df %>%
      mutate(age_band=paste0(floor(age_num/age_band_yrs)*age_band_yrs, "-",
                             floor(age_num/age_band_yrs)*age_band_yrs +
                               (age_band_yrs-1)),
             age_band=if_else(
               floor(age_num/age_band_yrs)*age_band_yrs >= 80,
               "80+", age_band))
  }
  
  # ══ PANEL A — cases per year ═════════════════════════════════════
  dfA <- imap_dfr(l_all_models, function(l_model, mod_name) {
    l_model[[sel_ethn]] %>%
      filter(year %in% 2006:2018) %>%
      group_by(year, n_sim) %>%
      summarise(value=sum(value), .groups="drop") %>%
      mutate(model=factor(mod_name, levels=model_tags))
  })
  
  dfA_obs <- l_data[[sel_ethn]]$df_ets_plot %>%
    group_by(year) %>%
    summarise(data=sum(value, na.rm=T), .groups="drop")
  
  pA <- ggplot(dfA, aes(x=year, colour=model)) +
    geom_line(aes(y=value, group=interaction(n_sim, model)),
              alpha=1/4, linewidth=0.4) +
    geom_point(data=dfA_obs, aes(x=year, y=data),
               colour=obs_col, alpha=1/2, size=3.5, inherit.aes=F) +
    scale_colour_manual(name="", values=model_colours,
                        labels=model_labels_short) +
    scale_x_continuous(breaks=yr_brks) +
    scale_y_continuous(limits=c(0, NA)) +
    labs(x="", y="case number", title="Cases per year") +
    guides(colour=guide_legend(
      override.aes=list(alpha=1,linewidth=1.5), nrow=1)) +
    theme_bw() + std_theme
  
  # ══ PANELS B & C — TSE / age distributions, single year ══════════
  make_dist_panel <- function(sel_var, xlab_str, ttl, discrete_x) {
    
    df_sim <- imap_dfr(l_all_models, function(l_model, mod_name) {
      l_model[[sel_ethn]] %>%
        filter(year %in% filter_yr) %>%
        group_by(!!sym(sel_var), n_sim) %>%
        summarise(simulated=sum(value, na.rm=T), .groups="drop") %>%
        mutate(model=factor(mod_name, levels=model_tags))
    })
    
    df_obs <- l_data[[sel_ethn]]$df_ets_plot %>%
      filter(year %in% filter_yr) %>%
      rename(data=value) %>%
      group_by(!!sym(sel_var)) %>%
      summarise(data=sum(data, na.rm=T), .groups="drop")
    
    p <- ggplot(df_sim, aes(x=!!sym(sel_var))) +
      geom_line(aes(y=simulated, group=interaction(n_sim, model),
                    colour=model), alpha=1/4, linewidth=0.4) +
      geom_point(data=df_obs, aes(y=data),
                 colour=obs_col, alpha=1/2, size=3.5) +
      scale_colour_manual(name="", values=model_colours,
                          labels=model_labels_short) +
      labs(x=xlab_str, y=ifelse(grepl("age",sel_var),"case number",""), title=ttl) + # case number
      guides(colour=guide_legend(
        override.aes=list(alpha=1,linewidth=1.5), nrow=1)) +
      theme_bw() + std_theme
    
    if (discrete_x) p + scale_x_discrete(breaks=show_every_nth(n=8)) else p
  }
  
  pB <- make_dist_panel("n_tse", "time since entry (years)",
                        paste0("TSE distribution (", filter_yr, ")"),
                        discrete_x=F)
  pC <- make_dist_panel("age", "age",
                        paste0("Age distribution (", filter_yr, ")"),
                        discrete_x=T)
  
  # ══ PANEL D — one age band, over years ═══════════════════════════
  dfD <- imap_dfr(l_all_models, function(l_model, mod_name) {
    l_model[[sel_ethn]] %>%
      filter(year %in% sel_yrs) %>%
      add_age_band() %>%
      filter(age_band == age_target) %>%
      group_by(year, n_sim) %>%
      summarise(simulated=sum(value, na.rm=T), .groups="drop") %>%
      mutate(model=factor(mod_name, levels=model_tags))
  })
  
  dfD_obs <- l_data[[sel_ethn]]$df_ets_plot %>%
    rename(data=value) %>%
    add_age_band() %>%
    filter(age_band == age_target) %>%
    group_by(year) %>%
    summarise(data=sum(data, na.rm=T), .groups="drop")
  
  pD <- ggplot(dfD, aes(x=year, colour=model)) +
    geom_line(aes(y=simulated, group=interaction(n_sim, model)),
              alpha=1/4, linewidth=0.4) +
    geom_point(data=dfD_obs, aes(x=year, y=data),
               colour=obs_col, alpha=1/2, size=3.5, inherit.aes=F) +
    scale_colour_manual(name="", values=model_colours,
                        labels=model_labels_short) +
    scale_x_continuous(breaks=yr_brks) +
    scale_y_continuous(limits=c(0, NA)) +
    labs(x="", y="", # case number
         title=paste0("Age ", age_target, ", cases per year")) +
    guides(colour=guide_legend(
      override.aes=list(alpha=1,linewidth=1.5), nrow=1)) +
    theme_bw() + std_theme
  
  # ══ COMPOSE ══════════════════════════════════════════════════════
  composite <- guide_area() / (pA + pB) / (pC + pD) +
    plot_layout(guides="collect", heights=c(0.2, 1, 1)) +
    plot_annotation(
      tag_levels="A" # ,
      # caption=paste0("Red points: observed data (", sel_ethn, ")")
    )
  
  print(composite)
  
  if (save_flag) {
    plot_out <- paste0("repo_output/main_figs/one_ethn_mult_plot_types/",
                       "composite_4panel_", sel_ethn, ".png")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, composite, width=45, height=30, units="cm")
  }
  }
})

# convert to png
# for f in output/.../composite*.pdf; do
# d=$(dirname "$f"); b=$(basename "${f%.pdf}")
# mkdir -p "$d/png"
# convert -density 300 "$f" -quality 100 "$d/png/$b.png"
# done


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# SI Figures

# total case number aggreg by TSE: 0-1,1-2,>2
local({
  df_plot <- read_csv(
  "data/ETS files/ETS_timesinceent_ukentyr_100226_v2_NEW_TSE.csv") |>
  filter(grepl("African|India|Bangl|Pakist", ethgrp)) |>
  mutate(
    ethgrp=case_when(
      grepl("Afric", ethgrp) ~ "Sub-Saharan Africa",
      grepl("Pakist", ethgrp) ~ "Pakistan",
      grepl("India", ethgrp) ~ "India",
      grepl("Bangl", ethgrp) ~ "Bangladesh",
      .default=ethgrp ) ) |>
    filter(!is.na(timesinceent)) |>
    rename(value=n,ethn=ethgrp) |>
    mutate(TSE = case_when(
        timesinceent == 0 ~ "TSE=0-1y",
        timesinceent == 1 ~ "TSE=1-2y",
        timesinceent > 1  ~ "TSE>2y",
  TRUE ~ NA_character_ )) |>
    group_by(year, TSE,ethn) |>
    summarise(value=sum(value, na.rm=TRUE), .groups="drop")

  df_summary <- df_plot |>
  group_by(ethn, TSE) |>
  summarise(
    year_max  =year[which.max(value)],
    value_max =max(value, na.rm=TRUE),
    year_last =year[which.max(year)],
    value_last=value[which.max(year)],
    .groups="drop") |>
  mutate(
    decline    =value_last - value_max,
    pct_decline=decline / value_max * 100,
    lbl        =paste0(round(pct_decline, 0), "%"),
    # small horizontal offset so the two TSE categories' arrows don't overlap
    x_nudge=0 # if_else(TSE == "TSE>1yr", 0, 0) # -0.15
  )

# ---- 2. plot ----

p <- df_plot |>
  ggplot(aes(x=year, y=value, color=TSE)) +
  facet_wrap(~ethn, scales="free_y") +
  geom_line() + geom_point() +
  # black circle on the peak value point
  geom_point(
    data=df_summary,
    aes(x=year_max, y=value_max),
    inherit.aes=F, shape=21, color="black", fill=NA, stroke=1.2) +
    # size=4, 
  # vertical arrow at the peak year, from peak value down to last value
  geom_segment(
    data=df_summary,
    aes(x=year_max + x_nudge, xend=year_max + x_nudge,
        y=value_max, yend=value_last, color=TSE),
    inherit.aes=F,
    arrow=arrow(length=unit(0.18, "cm"), type="closed"),
    linewidth=0.6, show.legend=F) +
  # decline label next to the arrow
  geom_text(data=df_summary,
    aes(x=year_max + x_nudge, y=(value_max + value_last) / 2,
        label=decline, color=TSE),
    inherit.aes=F,
    hjust=-0.25, size=5, fontface="bold",
    show.legend=F) +
  # geom_hline(
  #   data=df_summary,
  #   aes(yintercept=value_last, color=TSE),
  #   linetype="dashed",linewidth=0.4,show.legend=F) +
  scale_x_continuous(breaks=seq(2006, 2018, 2)) +
  # scale_y_continuous(limits=c(0, NA)) +
  # scale_y_log10() +
  labs(color="", x="",y="Number of TB diagnoses") +
  theme_bw() + l_params$joint$standard_theme +
    theme(axis.text.x=element_text(angle=0))
  print(p)
  ggsave(plot = p,"repo_output/SI_Figs/case_total_TSE_SE_LT_1_2_more_yr.png",
    width=30, height=20, units="cm")
  
})

# local({
# df_all <- lapply(l_params$data$l_ets_plot_multi_cntr, \(x) 
#        x$df_ets_plot |> 
#          ungroup() |>
#          group_by(year) |>
#          summarise(value=sum(value, na.rm=T))) |>
#   bind_rows(.id="country")
# 
# df_all |>
#   group_by(country) |>
#   group_modify(~ bind_rows(
#     slice_max(.x, value, n=1, with_ties=F) |> mutate(point="max"),
#     slice_max(.x, year,  n=1, with_ties=F) |> mutate(point="last")
#   )) |>
#   ungroup()
# 
# })
# 
# ### totals
# 
# lapply(l_params$data$l_ets_plot_multi_cntr, \(x) 
#        x$df_ets_plot |> 
#          # filter(year %in% 2006:2012) |>
#          # filter(year %in% 2012:2018) |>
#          # ungroup() |>
#          group_by(year) |>
#          summarise(value=sum(value,na.rm=T))) # |> bind_rows(.id=)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
# Ratio of foreign- to uk-born cases

ETS_total_TB_cases <- read_csv("data/ETS files/ETS_total_TB_cases.csv")

local({
library(patchwork)

df <- ETS_total_TB_cases |> 
  filter(grepl("African|India|Bangl|Pakist", ethgrp)) |>
  mutate(
    ethgrp=case_when(
      grepl("Afric", ethgrp) ~ "Sub-Saharan Africa",
      grepl("Pakist", ethgrp) ~ "Pakistan",
      grepl("India", ethgrp) ~ "India",
      grepl("Bangl", ethgrp) ~ "Bangladesh",
      .default=ethgrp ) ) |>
  group_by(year,ethgrp,ukborn) |>
  summarise(n=sum(n)) |>
  filter(!grepl("miss",ukborn)) |>
  mutate(ukborn=ifelse(grepl("non",ukborn),"foreign-born","UK-born")) 

p_main <- df |>
ggplot(aes(x=year,y=n,color=ukborn)) + 
  facet_wrap(~ethgrp,scale="free_y") +
  geom_line() + geom_point() +
  labs(x="",y="number of TB diagnoses",color="UK/foreign-born") +
  scale_x_continuous(breaks=seq(2006,2018,2)) +
  scale_y_continuous(limits = c(0,NA),expand = expansion(c(0.01,0.1))) +
  theme_bw() + theme(legend.position = "top")

# ── compute UK-born proportion per ethgrp/year ────────────────────────────
df_ratio <- df |>
  group_by(year, ethgrp) |>
  summarise(
    ratio_for_uk = n[ukborn == "foreign-born"]/n[ukborn == "UK-born"],
    .groups = "drop"
  )

# ── ratio plot ─────────────────────────────────────────────────────────────
p_ratio <- df_ratio |>
  ggplot(aes(x = year, y = ratio_for_uk)) +
  facet_wrap(~ethgrp,nrow=1) + # , color = ethgrp
  geom_line() + geom_point(alpha=1/4) +
  labs(x = "", y = "ratio of foreign to UK-born cases", color = "") +
  scale_x_continuous(breaks = seq(2006, 2018, 4)) +
  scale_y_continuous(limits = c(1,13)) + # labels = scales::percent, 
  theme_bw()

# ── glue together ───────────────────────────────────────────────────────────
p_all <- p_main / p_ratio + plot_layout(heights = c(2, 1))
print(p_all)
ggsave(plot=p_all,"repo_output/SI_Figs/ukborn_foreignborn_total_cases.png",
    width=30, height=20, units="cm")
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# LTBI PREVALENCE VS MODEL

# can delete large object "l_all_models"
# rm(l_all_models)

### prevalence plot


local({

load(list.files(paste0(
    "output/inflow_progr_immigr/mcmc/",
    "red_foi_exp_decay/trend_startyr_2000/",
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN/"),
  pattern=".Rdata",full.names=T)[1] )

  
save_flag <- F
n_sample <- 20

# toggle: "facets" = same facet_wrap(~eth), data shown on every panel
#         "single" = one panel, eth as faint colored lines
plot_option <- c("facets","single")[2]

# ── sample n_sample parameter sets ───────────────────────────────────────
l_runs <- lapply(1:n_sample, \(i) {
  l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
    datafr_mcmc=tail(l_mcmc$df_mcmc_params,2e3),
    list_par   =l_params,
    sel_opt    =list("type"="range", "min_max"=c(i, i))
  )

  print(paste0(i,"/",n_sample))

  fcn_plot_cob_preval_dyn(
    list_par       =l_params,
    list_single_run=l_singlerun,
    age_spec_preval=F,
    plot_flag      =F
  ) %>%
    mutate(n_sim=i)
})

# ── bind and process ──────────────────────────────────────────────────────
df_sims <- bind_rows(l_runs) %>%
  pivot_longer(!c(eth, year, n_sim)) %>%
  mutate(LTBI_pos=name %in% c("Ls", "Lf", "R")) %>%
  filter(LTBI_pos) %>%
  group_by(eth, year, n_sim) %>%
  summarise(value=sum(value),.groups="drop") %>%
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
  filter(year > 2014 & year<2020)

# ── 2016-18 aggregate (not disaggregated by country of birth) ────────────
# Source: Tuberculosis in England, 2024 report
df_data_agg <- tibble(
  year  = 2016:2018,
  value = c(18.1, 17.0, 15.8),
  lower = c(17.3, 16.4, 15.3),
  upper = c(18.9, 17.6, 16.4)
)

caption_txt <- paste0(
        "Source: Tuberculosis in England: 2019 report.\n",
        "2016-2018 estimate (with 95% CI) not disaggregated by country of birth.\n",
        "Modelled prevalence=Ls+Lf+R. Model version: FoI-UK decline from 2000")

source("inflow_progr_immigr/functions/load_plot_theme.R")

# ── plot: option "facets" ──────────────────────────────────────────────────
if (plot_option == "facets") {

  p <- ggplot() +
    facet_wrap(~eth) +
    geom_line(data=df_sims %>% filter(year>2013),
              aes(x=year, y=value*100,
                  group=n_sim, color="Model"),
              linewidth=1/2, alpha=1/3) +
    # df_data_agg has no `eth` column -> ggplot repeats this layer
    # identically on every facet panel
    geom_pointrange(data=df_data_agg,
                     aes(x=year, y=value, ymin=lower, ymax=upper,
                         color="Data"),
                     size=0.6, alpha=0.7,linewidth=1) +
    scale_color_manual(name="",
                       values=c("Model"="black","Data"="blue")) +
    xlab("") + ylab("% LTBI positive") +
    labs(caption=caption_txt) +
    scale_x_continuous(breaks=2000:2024) +
    scale_y_continuous(limits=c(0, NA)) +
    theme_bw() + # l_params$joint$standard_theme +
    theme(plot.caption=element_text(size=13))

# ── plot: option "single" ──────────────────────────────────────────────────
} else if (plot_option == "single") {

  p <- ggplot() +
    geom_line(data=df_sims %>% filter(year>2013),
              aes(x=year, y=value*100,
                  group=interaction(eth, n_sim), color=eth),
              alpha=0.4) + # linewidth=2, 
    geom_pointrange(data=df_data_agg,
                     aes(x=year, y=value, ymin=lower, ymax=upper),
                     color="black", size=1,alpha=3/4,linewidth = 1) +
    scale_color_brewer(name="", palette="Set1") +
    xlab("") + ylab("% LTBI positive") +
    labs(caption=caption_txt) +
    scale_x_continuous(breaks=2000:2024) +
    scale_y_continuous(limits=c(0, NA)) +
    theme_bw() + # l_params$joint$standard_theme +
    theme(
      plot.caption=element_text(size=12),
      axis.text.x=element_text(size=14),
      axis.text.y=element_text(size=14),
      axis.title.y=element_text(size=16),
      legend.text = element_text(size=14))

}

if (save_flag) {
    ggsave(paste0("repo_output/SI_Figs/",
      "LTBI_preval_no_age_model_report_2016_2018.png"),
          width=25,height=18,units="cm")
}
print(p)
})


# local({
# 
# load(list.files(paste0(
#     "output/inflow_progr_immigr/mcmc/",
#     "red_foi_exp_decay/trend_startyr_2000/",
#     "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN/"),
#   pattern=".Rdata",full.names=T)[1] )
# 
# save_flag <- F
# n_sample <- 2
# 
# # ── sample n_sample parameter sets ───────────────────────────────────────
# l_runs <- lapply(1:n_sample, \(i) {
#   l_singlerun <- fcn_assign_single_paramvect_from_mcmc(
#     datafr_mcmc=tail(l_mcmc$df_mcmc_params,2e3),
#     list_par   =l_params,
#     sel_opt    =list("type"="range", "min_max"=c(i, i))
#   )
# 
#   print(paste0(i,"/",n_sample))
# 
#   fcn_plot_cob_preval_dyn(
#     list_par       =l_params,
#     list_single_run=l_singlerun,
#     age_spec_preval=F,
#     plot_flag      =F
#   ) %>%
#     mutate(n_sim=i)
# })
# 
# # ── bind and process ──────────────────────────────────────────────────────
# df_sims <- bind_rows(l_runs) %>%
#   pivot_longer(!c(eth, year, n_sim)) %>%
#   mutate(LTBI_pos=name %in% c("Ls", "Lf", "R")) %>%
#   filter(LTBI_pos) %>%
#   group_by(eth, year, n_sim) %>%
#   summarise(value=sum(value),.groups="drop") %>%
#   mutate(eth=fcn_shorten_geogr_names(eth)) %>%
#   filter(year > 2010)
# 
# source("inflow_progr_immigr/functions/load_plot_theme.R")
# # ── plot ──────────────────────────────────────────────────────────────────
# p <- ggplot() +
#   facet_wrap(~eth) +
#   geom_line(data=df_sims %>% filter(year>2013),
#             aes(x=year, y=value*100,
#                 group=n_sim, color="Model"),
#             linewidth=1/2, alpha=1/3) +
#   geom_point(data=l_params$data$latent_testing_2019_2023 %>%
#                mutate(eth=fcn_shorten_geogr_names(CoB)) %>%
#                filter(grepl("positivit", name)),
#              aes(x=year, y=value*100, color="Data"),  # adjust y if needed
#              size=5, alpha=1/2) +
#   scale_color_manual(name="",
#                      values=c("Model"="black","Data"="blue")) +
#   xlab("") + ylab("% LTBI positive") +
#   labs(caption=paste0(
#         "Source: Data from Tuberculosis in England, 2024 report.\n",
#         "Modelled prevalence=Ls+Lf+R\n",
#         "Model version: FoI-UK decline from 2005"  )) +
#   scale_x_continuous(breaks=2000:2024) +
#   scale_y_continuous(limits=c(0, NA)) +
#   theme_bw() + # l_params$joint$standard_theme +
#   theme(plot.caption=element_text(size=13))
# 
# if (save_flag) {
#     ggsave(paste0("repo_output/SI_Figs/",
#       "LTBI_preval_no_age_model_report.png"),
#           width=44,height=22,units="cm")
# }
# print(p)
# })

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# OTHER / NOT USED
# p1_tot_cases <- local({
#   
#   df_total <- ETS_timesinceent_ukentyr |>
#   filter(grepl("African|India|Bangl|Pakist", ethgrp)) |>
#   rename(country=ethgrp, value=n) |>
#   mutate(
#     country=case_when(
#       grepl("Afric", country) ~ "Sub-Saharan Africa",
#       grepl("Pakist", country) ~ "Pakistan",
#       grepl("India", country) ~ "India",
#       grepl("Bangl", country) ~ "Bangladesh",
#       .default=country ) ) |>
#   group_by(country, year) |>
#   summarise(value=sum(value, na.rm=TRUE), .groups="drop") |>
#     ungroup() |> mutate(ymax_all=1.05*max(value,na.rm=T)) |>
#   group_by(country) |>
#   mutate(ymax=ifelse(max(value)>500, ymax_all, 500) ) |>
#   ungroup()
# 
#   df_turn_point <- df_total |> 
#                   filter( (grepl("Bangl",country) & year==2011) |
#                             (grepl("India",country) & year==2012) |
#                             (grepl("Pakist",country) & year==2013) |
#                             (grepl("Africa",country) & year==2006) )
#   df_turn_point_imm <- df_total |> 
#                   filter( (grepl("Bangl",country) & year==2009) |
#                             (grepl("India",country) & year==2009) |
#                             (grepl("Pakist",country) & year==2011) |
#                             (grepl("Africa",country) & year==2004)
#                     )
# 
#   
# p_total <- ggplot(df_total, aes(x=year, y=value)) +
#   facet_wrap(~country, scales="free_y") + # 
#   geom_line(linetype="dashed") + # linewidth=2/3
#   geom_point(shape=21,size=2.5,stroke=1/2) +
#   geom_blank(aes(y=ymax)) +
#   geom_point(data=df_turn_point,color="firebrick4",size=2.5) +
#   geom_point(data=df_turn_point_imm,color="steelblue",size=2.5) +
#   labs(x="", y="Number of cases" ) +
#   theme_bw() + 
#   scale_x_continuous(breaks=seq.default(2006,2018,4)) +
#   scale_y_continuous( limits=c(0,NA) ) +
#   # coord_cartesian(ylim=c(0,1e3)) +
#   l_params$joint$standard_theme 
#   # + theme(axis.text.x=element_text(size=16,angle=0),
#   #       axis.title.x=element_text(size=24),
#   #       axis.title.y=element_text(size=24),
#   #       strip.text=element_text(size=24)  )
# 
# print(p_total) 
# })
