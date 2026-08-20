# source fcns
rm(list=ls())
source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")

# folder
base_folder <- "repo_output/red_foi_exp_decay/"
# paste0(
#   "output/inflow_progr_immigr/mcmc/",
#   "red_foi_exp_decay/") # "trend_coeff_upper_limit_100_longer_runs/"

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load from multiple model setups

if (!exists("df_plot")) {

df_plot <- local({

  # save_flag <- T

  # ── 0. Folders / model labels ──────────────────────────────────────────────

  model_tags <- c(
    "cobtrendconstant_uktrend_fitted_expdecay",
    "cobtrendfitted_foiukconstant_expdecay_startyr2000",
    # "foicob_constant_foiuk_constant_50k",
    "foicob_foiuk_fixed_expdecay_startyr2000",
    "foicob_foiuk_fixed_expdecay_startyr2005",
    "foicob_foiuk_fixed_expdecay_startyr2010" # ,
    # "foicob_foiuk_fixed_expdecay_startyr2010_PAK2005"
    )

  model_labels_short <- gsub("foicob_foiuk_fixed_expdecay_", "", model_tags)
  model_labels_short[grepl("cobtrendconstant", model_tags)] <- "constant\nCoB"
  model_labels_short[grepl("foiukconstant", model_tags)] <- "constant\nUK"
  
  model_colours <- setNames(
      c("grey", # for constant
        # "darkgrey",
        "black",
        "#E69F00",
        "#56B4E9",
        "#009E73"# ,
        # "#CC79A7"
        ), model_tags)

  output_folders <- setNames(paste0(base_folder, model_tags, "/"), model_tags)

  # ── 1. Read all chains ─────────────────────────────────────────────────────

  all_draws_multi <- map2_dfr(
    output_folders, names(output_folders),
    function(folder, model_label) {
      files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
      # print(files)
      map2_dfr(files, seq_along(files),
~extract_mcmc_params(.x,.y, burn_in=0, adapt_burn_in=F)) %>%
mutate(model=model_label)
    }
  ) %>%
    mutate(
      model=factor(model, levels=model_tags),
      parameter=fcn_shorten_geogr_names(gsub("cob_trend_coeff","FoI",parameter)),
      parameter=factor(
parameter,
levels=c(
  unique(parameter[!str_detect(parameter, "LLH")]),
  unique(parameter[ str_detect(parameter, "LLH")])
)
      )
    )

  # ── 2. Filter to last n iters, drop LLH params ────────────────────────────

  n_last <- 2e3

  out <- all_draws_multi %>%
    # filter(!grepl("sum|post|LLH", parameter)) %>%
    group_by(model, file) %>%
    mutate(n_it_rel=1 + n_it - min(n_it)) %>%
    filter(n_it_rel > max(n_it_rel) - n_last) %>%
    ungroup()

  # ── Store metadata as attributes so the plot block can access them ─────────
  attr(out, "meta") <- list(
    model_tags=model_tags,
    model_labels_short=model_labels_short,
    model_colours=model_colours,
    base_folder=base_folder,
    n_last=n_last )

  out
})

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# summary table (means, medians, CI95s)

library(gt); library(webshot2)

local({

  param_labels <- c(
  "p_F"              =html("p<sub>F</sub>"),
  "sigma_F"          =html("&sigma;<sub>F</sub>"),
  "slow_progr_expdep"=html("&gamma;"),
  "uk_trend_coeff"   =html("FoI.trend.UK"),
  "FoI.IND"          =html("FoI.trend.IND"),
  "FoI.PAK"          =html("FoI.trend.PAK"),
  "FoI.BGD"          =html("FoI.trend.BGD"),
  "FoI.SSA"          =html("FoI.trend.SSA")
)
  
df_summary <- df_plot %>%
  filter(!grepl("LLH",parameter)) %>%
  group_by(model, parameter) %>%
  summarise(
    mean  =mean(value,     na.rm=T),
    median=median(value,   na.rm=T),
    ci_low=quantile(value, 0.025, na.rm=T),
    ci_up =quantile(value, 0.975, na.rm=T),.groups="drop"
  ) %>%
  mutate(across(c(mean, median, ci_low, ci_up), ~signif(.x, 3))) %>%
  mutate(ci=paste0("[", ci_low, "–", ci_up, "]")) %>%
  select(model, parameter, mean, median, ci)

# ── save CSV ──────────────────────────────────────────────────────────────
write_csv(df_summary,
          paste0(base_folder, "summary_plots/param_summary.csv"))

# ── save HTML ─────────────────────────────────────────────────────────────
model_labels <- c(
  "cobtrendconstant_uktrend_fitted_expdecay"=
    "FoI-trend-CoB constant, FoI-trend-UK fitted (start yr: 2000)",
  "cobtrendfitted_foiukconstant_expdecay_startyr2000"=
    "FoI-trend-CoB fitted (start yr: 2000), FoI-trend-UK constant",
  "foicob_foiuk_fixed_expdecay_startyr2000"=
    "FoI-trend-CoB fitted, FoI-trend-UK fitted (start yr: 2000)",
  "foicob_foiuk_fixed_expdecay_startyr2005"=
    "FoI-trend-CoB fitted, FoI-trend-UK fitted (start yr: 2005)",
  "foicob_foiuk_fixed_expdecay_startyr2010"=
    "FoI-trend-CoB fitted, FoI-trend-UK fitted (start yr: 2010)"
)

walk(names(model_labels), function(mod_tag) {

  gt_table <- df_summary %>%
    filter(model == mod_tag) %>%
    select(!model) %>%
    mutate(parameter=as.character(parameter)) %>%
    gt() %>%
    tab_header(
      title=model_labels[[mod_tag]]  # model name as title
    ) %>%
    cols_label(
      parameter="Parameter",
      mean     ="Mean",
      median   ="Median",
      ci       ="95% CI"
    ) %>%
    text_transform(
      locations=cells_body(columns=parameter),
      fn=function(x) {
        ifelse(x %in% names(param_labels),
               as.character(param_labels[x]),
               x)
      }
    ) %>%
    tab_options(table.font.size=13)

  # clean filename from model tag
  gtsave(gt_table,
    paste0(base_folder,
      "summary_plots/param_summary_table/param_summary_", mod_tag, ".html"))
  gtsave(gt_table,
    paste0(base_folder,
      "summary_plots/param_summary_table/param_summary_", mod_tag, ".png"))
})

})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT (summary box plots)

load(list.files("repo_output/red_foi_exp_decay/cobtrendconstant_uktrend_fitted_expdecay/",
                full.names = T)[1])
source("inflow_progr_immigr/functions/load_plot_theme.R")

local({
  save_flag <- F

  # filter for parameters
  df_plot <- df_plot %>% 
    filter((!grepl("LLH",parameter)) | grepl("post_LLH",parameter)) %>% # ,"post_LLH","prior_LLH"
    mutate(
        parameter=gsub("FoI","FoI\\.trend",parameter),
        parameter=gsub("sigma_F","σ[F]",parameter),
        parameter=gsub("p_F","p[F]",parameter),
        parameter=gsub("slow_progr_expdep","γ",parameter),
        parameter=gsub("uk_trend_coeff","FoI.trend.UK",parameter),
        parameter=gsub("post_LLH","LLH",parameter),
        parameter=factor(parameter, levels=c(setdiff(unique(parameter), "LLH"), "LLH"))
      ) 
  
  # ── Unpack metadata from df_plot ──────────────────────────────────────────
  meta<- attr(df_plot, "meta")
  model_tags <- meta$model_tags
  model_labels_short <- meta$model_labels_short
  
  model_labels_short <- meta$model_labels_short %>%
      gsub("startyr", "",.) %>%  # "startyr2000" → "start yr=2000"
      gsub("_PAK(\\d+)", "\nPAK=\\1",.) %>%      # "_PAK2005"    → ",\nPAK=2005"
      gsub("=2010,", "=2010",.)    # clean up double comma edge case
  # print(model_labels_short)
  
  model_colours      <- meta$model_colours
  base_folder<- meta$base_folder
  n_last     <- meta$n_last

  # ── 3. Per-model median ────────────────────────────────────────────────────

  # df_median <- df_plot %>%
  #   group_by(model, parameter) %>%
  #   summarise(median_val=median(value),.groups="drop")
  df_median <- df_plot %>%
    group_by(model, parameter) %>%
    summarise(
      median_val=median(value),
      q25_val= quantile(value, 0.25),   # <── add this.groups="drop"
    )
    
  # View(df_median)
  
  if (!exists("l_params")) {
    load( with(attr(df_plot,"meta"), 
          list.files(paste0(base_folder, model_tags[1]),
          pattern="\\.Rdata$", full.names=T)[1]) )
    load("inflow_progr_immigr/l_params.Rdata")
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }
  
  # ── 4. Plot ────────────────────────────────────────────────────────────────

  title_str <- paste0( "Posterior distributions by model structure")
  caption_str <-  paste0("last ", n_last, " iterations per chain")
    

  p <- df_plot %>%
    ggplot(aes(x=model, y=value, fill=model, colour=model)) +
    # 95% CI whiskers
    stat_summary(
      fun.min=function(x) quantile(x, 0.025),
      fun.max=function(x) quantile(x, 0.975),
      fun=median,
      geom="linerange",
      linewidth=0.6,
      position =position_dodge(width=0.75) ) +
    # IQR box (25–75%)
    stat_summary(
      fun.min  =function(x) quantile(x, 0.25),
      fun.max  =function(x) quantile(x, 0.75),
      fun=median, geom="crossbar",
      width=0.5, linewidth=0.4, alpha=0.35,
      position=position_dodge(width=0.75) ) +
    # Median dot
    stat_summary( fun=median, geom="point",
      shape=18, size=2.5,
      colour="black",
      position=position_dodge(width=0.75) ) +
    # Median label
    geom_text(
      data=df_median,
      aes(x=model,y=q25_val,  # anchor to bottom of box
            label=ifelse(abs(median_val) > 1e3, round(median_val),
                signif(median_val,2))),
            vjust=1.3,    # push just below the box bottom
            # hjust=1,      # right-align, grows leftward
            # nudge_x=-0.04,  # shift left of whisker
            size=4.5, colour= "black", inherit.aes=F) +
    # facet_wrap(~parameter, scales="free_y") +
    facet_wrap(~parameter,scales="free_y",labeller=label_parsed) +
    ### ### ### ### ### ### ### ### ### 
    scale_fill_manual(
      name="FoI reduction \nstart year",
      values=model_colours,
      labels=model_labels_short ) +
    scale_colour_manual(
      name="FoI reduction \nstart year",
      values=model_colours,
      labels=model_labels_short ) +
    scale_x_discrete(
      labels=setNames(model_labels_short, model_tags),
      expand=expansion(mult=c(0.13,0.125))    ) +
    scale_y_continuous(expand=c(0.15,0.15)) + # limits=c(0,NA)
    ### ### ### ### ### ### ### ### ### 
    labs(x="", y="Parameter value", title=title_str) +
    theme_bw() +
    l_params$joint$standard_theme +
    theme(
      axis.text.x=element_text(angle=0, size=13, vjust=0.5),
      strip.text=element_text(size=15),
      # panel.grid=element_blank(),
      legend.position="top")

  # ── 5. Save ────────────────────────────────────────────────────────────────

  if (save_flag) {
    plot_out <- paste0(base_folder, 
  "summary_plots/model_comparison_summ", 
      ifelse(any(grepl("LLH",unique(df_plot$parameter))),"_LLH","" ),".png")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, plot=p, width=48, height=25, units="cm")
  }

  print(p)
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# calculate DIC metrics

local({
  df_dic <- df_plot %>%   # MCMC chains df
    filter(parameter == "post_LLH") %>%
    group_by(model) %>%
    filter(n_it_rel > max(n_it_rel) - 2e3) %>%
    summarise(
      D_bar=mean(-2*value),   # posterior mean deviance
      p_D=0.5*var(-2*value)  # effective number of parameters
      # D_at_mean =-2 * mean(value), # deviance at posterior mean LLH.groups   ="drop"
    ) %>%
    mutate(
      DIC=D_bar + p_D,  #=2*D_bar - D_at_mean
      mean_LLH =-D_bar / 2,  # for display
      delta_DIC=DIC - min(DIC)
    ) %>%
    arrange(delta_DIC)

  df_table <- df_dic %>%
    mutate(
      `FoI-UK`= if_else(grepl("foiukconstant", model), "constant", "fitted"),
      `FoI-CoB`= if_else(grepl("cobtrendconstant", model), "constant", "fitted"),
      `Start year`=case_when(
  grepl("cobtrendconstant",  model) ~ "",
  grepl("foiukconstant",  model) ~ "",
  # exp decay
  grepl("startyr2000$",  model) ~ "2000",
  grepl("startyr2005$",  model) ~ "2005",
  grepl("startyr2010$",  model) ~ "2010",
  # grepl("startyr2010_PAK2005", model) ~ "2010 (PAK: 2005)",
  # grepl("constant",      model) ~ "\u2014"
      ),
      `Mean LLH` =round(mean_LLH),
      `p_D`=round(p_D, 1),    # effective params — informative to show
      `DIC`=round(DIC),
      `dDIC`     =round(delta_DIC, 1)
    ) %>%
    select(`FoI-UK`, `FoI-CoB`, `Start year`,
     `Mean LLH`, `p_D`, DIC, `dDIC`)

  ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
  names(df_table)[names(df_table) == "dDIC"] <- "\u0394DIC"

  # save as csv
  df_table %>%
    write_csv(file=paste0(base_folder, "summary_plots/DIC_scores/DIC_scores.csv"))
  
  # View(df_table)
  
  # Word
  flextable::flextable(df_table) %>%
    flextable::bold(part="header") %>%
    flextable::autofit() %>%
    flextable::save_as_docx(path=paste0(base_folder,
      "summary_plots/DIC_scores/DIC_scores.docx"))

  # LaTeX
  df_table %>%
    kableExtra::kbl(format="latex", booktabs=T,
  caption="Model comparison via DIC",
  escape=F) %>%
    kableExtra::kable_styling(latex_options=c("striped", "hold_position"))

  # markdown
  knitr::kable(df_table, format="markdown", align="llrrrrr") %>%
    writeLines(paste0(base_folder, "summary_plots/DIC_scores/DIC_scores.md"))
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# density summary_plots

local({

  save_flag <- F

  # ── Unpack metadata ────────────────────────────────────────────────────────
  meta               <- attr(df_plot, "meta")
  model_tags         <- meta$model_tags
  model_colours      <- meta$model_colours
  base_folder        <- meta$base_folder
  n_last             <- meta$n_last
  
  # ── Relabel model axis labels same way as box plot ────────────────────────
  model_labels_short <- meta$model_labels_short %>%
    gsub("startyr", "start yr=", .) %>%
    gsub("_PAK(\\d+)", ",\nPAK=\\1", .)
  
  # ── 1. Prep data  ─────────────────────────────────────────────────────────
  # df_plot already filtered to last n_last iters & LLH dropped
  # just need to pool chains → drop 'file', keep 'model'
  
  df_dens <- df_plot %>%
    ungroup() %>%
    filter(!grepl("prior|sum",parameter)) %>%
    droplevels() %>%  
    select(model, parameter, value) %>%  # pool all chains within model
    mutate(
        parameter=gsub("FoI","FoI\\.trend",parameter),
        parameter=gsub("sigma_F","σ[F]",parameter),
        parameter=gsub("p_F","p[F]",parameter),
        parameter=gsub("slow_progr_expdep","γ",parameter),
        parameter=gsub("uk_trend_coeff","FoI.trend.UK",parameter),
        parameter=gsub("post_LLH","LLH",parameter),
        parameter=factor(parameter, levels=c(setdiff(unique(parameter), "LLH"), "LLH"))
      ) 
  # ── 1b. Rename parameters ─────────────────────────────────────────────────
  rename_map <- c(
    "slow_progr_expdep"="slow progr.\nage-dep.",
    "uk_trend_coeff"= "FoI.England",
    "sigma_F" ="\u03c3_F"          # σ_F  (optional greek)
  )
  
  levels(df_dens$parameter) <- levels(df_dens$parameter) %>%
    { ifelse(. %in% names(rename_map), rename_map[.],.) }
  
  # # ── 1b. Clip to central 99% per parameter ─────────────────────────────────
  # df_dens <- df_dens %>%
  #   group_by(parameter) %>%
  #   filter(value >= quantile(value, 0.005),
  #          value <= quantile(value, 0.995)) %>%
  #   ungroup()
  
  # ── 1c. Add model group ───────────────────────────────────────────────────
  df_dens <- df_dens %>%
    mutate(
        model_group=factor(
        case_when(
          model %in% c("foicob_foiuk_fixed_expdecay_startyr2000",
                       "foicob_foiuk_fixed_expdecay_startyr2005") ~ "early",
          grepl("constant", model) ~ "constant",.default="late"),
          levels=c("constant", "early", "late")   # ← constant first
      ),
      param_group=paste0(parameter, " (", model_group, ")"),
      param_group=factor(param_group,
                           levels=unique(param_group[order(parameter, model_group)]))
    )
  
  # print(unique(df_dens$param_group))
  
  # ── define parameter groups ───────────────────────────────────────────────
  all_params     <- levels(df_dens$parameter)
  llh_params     <- all_params[ grepl("LLH", all_params)]
  non_llh_params <- all_params[!grepl("LLH", all_params)]
  
   desired_order <- c(
    paste0(non_llh_params, " (constant)"),   # ← constant first
    paste0(non_llh_params, " (early)"),
    paste0(non_llh_params, " (late)"),
    # 
    paste0(llh_params,     " (constant)"),
    paste0(llh_params,     " (early)"),
    paste0(llh_params,     " (late)")
  )
  
  df_dens <- df_dens %>%
    mutate(param_group=factor(param_group, levels=desired_order))
  
  
  # ── 2. Per-model mean (vertical line anchor) ───────────────────────────────
  df_means <- df_dens %>%
    group_by(param_group,model) %>%
    summarise(mean_val=mean(value),
              .groups="drop")
  
  # ── 3. Plot (loop over param/LLH split) ───────────────────────────────────
  plot_specs <- list(
    list(tag="params",params=non_llh_params,title="Posterior densities (parameters)"),
    list(tag="LLH",params=llh_params,title="Posterior densities (likelihoods)")
  )
  
  for (spec in plot_specs[1]) {
    
    keep_groups <- c(paste0(spec$params, " (early)"),
                     paste0(spec$params, " (constant)"),
                     paste0(spec$params, " (late)"))
    
    df_sub <- df_dens %>% 
      filter(param_group %in% keep_groups) %>% 
      droplevels()
    df_m_sub <- df_dens %>%
      filter(param_group %in% keep_groups) %>%
      group_by(model_group, parameter, model) %>%
      summarise(mean_val=mean(value),
        .groups="drop")
    
        p <- df_sub %>%
      ggplot(aes(x=value, colour=model, fill=model, group=model)) +
      # geom_density(alpha=0.15, linewidth=0.7) +
      geom_density(aes(y=after_stat(scaled)), alpha=0.15, linewidth=0.7) +
      geom_vline(data=df_m_sub,
                 aes(xintercept=mean_val, colour=model),
                 linewidth=0.5, linetype="dashed",
                 show.legend=F) +

      # ── facet_grid: rows=model_group, cols=parameter ─────────────────
      facet_grid(model_group ~ parameter,
                 scales  ="free",
                 switch  ="y", 
                 labeller=label_parsed ) +        # model_group label on left side

      scale_colour_manual(name  ="",
                          values=model_colours,
                          labels=model_labels_short) +
      scale_fill_manual(  name  ="",
                          values=model_colours,
                          labels=model_labels_short) +
      scale_x_continuous(breaks=scales::pretty_breaks(n=3)) +
      labs(x="",y="",
           title=paste0(spec$title),
           caption=paste0("Last ", n_last, " iterations per chain")  ) +
      theme_bw() + l_params$joint$standard_theme +
      theme(
        axis.text.x=element_text(angle=0, size=12),
        strip.text=element_text(size=14),
        strip.placement="outside",
        plot.caption=element_text(size=13),
        # panel.grid=element_blank(),
        legend.position="top" )
    
    print(p)
    
    if (save_flag) {
      plot_out <- paste0(base_folder,
        "summary_plots/density_", spec$tag, ".png")
      dir.create(dirname(plot_out), showWarnings=F, recursive=T)
      ggsave(plot_out, plot=p, width=44, height=22, units="cm")
    }
  }
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# read in all models

# !!!!!!
# WARNING: these are very large files, loading them can make the session run out of memory and crash
# !!!!!!

# ── 0. Define models / run simulations ───────────────────────────────────────
if (!exists("l_all_models")){
  
  if ( length( list.files(paste0(base_folder,"summary_plots/qs_files"), 
          pattern="\\.qs$", full.names=T) )>0
    ) {
    
    # READ IN QS FILES
    l_all_models <- grep("foicob|foiukconstant|cobtrendconstant",
      list.files(paste0(base_folder,"summary_plots/qs_files"), 
          pattern="\\.qs$", full.names=T),
          value=T) %>%
          setNames(tools::file_path_sans_ext(basename(.))) %>%
          lapply(qs2::qs_read)
    
  } else {
    
    # this creates the QS files
    
local({
  
  base_folder <- paste0("output/inflow_progr_immigr/mcmc/",
                        "red_foi_exp_decay/")
  
  model_label <- "cobtrendconstant_uktrend_fitted_expdecay"  # ← first constant model
  folder      <- paste0(base_folder, model_label, "/")
  
  n_sample   <- 30
  n_last_its <- 2e3
  
  files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
  
  all_draws <- map2_dfr(files, seq_along(files),
                        ~extract_mcmc_params(.x,.y,
                          burn_in      =0,
                          adapt_burn_in=F))
  
  env <- new.env()
  load(files[1], envir=env)
  l_params_mod <- env$l_params
  
  # constant model → turn off FoI trend flags
  l_params_mod$joint$foi_cob_trend_truthval <- F
  l_params_mod$joint$foi_cob_exp_decay      <- F
  
  df_mcmc <- all_draws %>%
    pivot_wider(names_from=parameter, values_from=value) %>%
    group_by(file) %>%
    filter(n_it >= max(n_it) - n_last_its) %>%
    rename(n_it_hist=n_it) %>%
    mutate(n_it=as.numeric(row_number())) %>%
    relocate(n_it,.before=n_it_hist) %>%
    slice_sample(n=n_sample) %>%
    ungroup() %>%
    select(all_of(intersect(colnames(.), colnames(env$l_mcmc$df_mcmc_params))))
  
  pars <- lapply(1:n_sample, \(x)
                 fcn_assign_single_paramvect_from_mcmc(
                   datafr_mcmc=df_mcmc,
                   list_par   =l_params_mod,
                   sel_opt    =list("type"="range", "min_max"=c(x, x)))
  )
  
  list_results <- lapply(seq_along(pars), \(x) {
    out <- fcn_calc_joint_params_all_groups(
      joint_params           =l_params_mod$joint,
      fit_params             =pars[[x]],
      list_cntr_spec_params  =l_params_mod$cntr_spec,
      list_data              =l_params_mod$data,
      flag_reshape           =T,
      LLH_age_struct         =list(calc=F, LLH=F))
    cat(sprintf("  sim %d/%d\n", x, n_sample))
    out
  })
  
  result <- lapply(seq_along(list_results), \(n_l)
             imap(list_results[[n_l]],
                  ~.x$result %>% mutate(LLH =.x$LLH, eth=.y, n_sim=n_l)) %>%
               bind_rows()
  ) %>%
    bind_rows() %>%
    ungroup() %>%
    select(!c(time, age_br, preval))
  
  # ── compute mean LLH per ethnicity before dropping ────────────────────────
llh_by_eth <- result %>%
  group_by(eth) %>%
  summarise(LLH=mean(LLH, na.rm=T),.groups="drop") %>%
  deframe()  # named vector: eth -> LLH

# ── split by ethnicity, drop eth + LLH columns, attach LLH as attr ────────
result_list <- split(result, result$eth) %>%
  map(~select(.x, -eth, -LLH)) %>%
  imap(~{attr(.x, "LLH") <- llh_by_eth[[.y]];.x})
  
  # ── save ──────────────────────────────────────────────────────────────────
  out_path <- paste0(base_folder, "summary_plots/", model_label, ".qs")
  # dir.create(dirname(out_path), showWarnings=F, recursive=T)
  qs2::qs_save(result_list, out_path)
  cat("Saved to:", out_path, "\n")

})
    
  }

}

# qs_save(l_all_models, paste0(base_folder, "l_all_models.qs"))
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# attach meta-data

attr(l_all_models, "meta") <- list(
  base_folder=base_folder,
  model_tags=names(l_all_models),
  model_colours=setNames(
    unname(attr(df_plot, "meta")$model_colours), #  "#CC79A7",
    names(l_all_models)),
  model_labels_short=setNames(
    gsub("yr"," yr=",gsub("\n","-",attr(df_plot,"meta")$model_labels_short)),
    names(l_all_models))
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### 4-panel composite — India only ─────────────────────────────────
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### 4-panel composite — India only ─────────────────────────────────
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### 4-panel composite — India only ─────────────────────────────────
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

local({
  
  # library(patchwork)
  save_flag <- T
  
  # ══ GLOBAL KNOBS ═════════════════════════════════════════════════
  sel_models <- c(1, 2, 4, 5)   # <-- change this; applies to ALL 4 panels
  sel_ethn   <- names(l_params$cntr_spec)[1]
  filter_yr  <- 2018         # year used for the two distribution panels
  age_target <- "30-39"      # band used for panel D
  obs_col    <- "red"
  # ═════════════════════════════════════════════════════════════════
  
  if (!exists("l_params")) {
    load(
      list.files(pattern=".Rdata",
                 path=paste0(base_folder,
                             "foicob_foiuk_fixed_expdecay_startyr2005/"),
                 full.names=T)[1]
    )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }
  
  # ── metadata (read ONCE, before df_plot gets reassigned) ──────────
  meta0          <- attr(df_plot, "meta")
  model_tags_all <- unname(meta0$model_tags)
  model_tags     <- model_tags_all[sel_models]
  l_all_models   <- l_all_models[model_tags]
  
  model_colours      <- meta0$model_colours[model_tags]
  model_labels_short <- setNames(
    c("constant-CoB", "constant-UK",
      "start yr=2000", "start yr=2005",
      "start yr=2010")[sel_models],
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
    plot_out <- paste0(meta0$model_tags,  # base_folder is defined above
                       "")[0]             # placeholder guard
    plot_out <- paste0("output/inflow_progr_immigr/mcmc/red_foi_exp_decay/",
                       "summary_plots/fit/composite_4panel_",
                       sel_ethn, ".pdf")
    dir.create(dirname(plot_out), showWarnings=F, recursive=T)
    ggsave(plot_out, composite, width=45, height=30, units="cm")
  }
})

# convert to png
# for f in output/inflow_progr_immigr/mcmc/red_foi_exp_decay/summary_plots/fit/composite*.pdf; do
# d=$(dirname "$f"); b=$(basename "${f%.pdf}")
# mkdir -p "$d/png"
# convert -density 300 "$f" -quality 100 "$d/png/$b.png"
# done

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ── 2. Plot: all cases per year, colour=model ───────────────────────────────

local({

  save_flag <- F

  if (!exists("l_params")) {
    load(
      list.files(pattern=".Rdata",
                    path=paste0(base_folder,
                            "foicob_foiuk_fixed_expdecay_startyr2005/"),
                    full.names=T)[1]
      )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }

  # ── unpack metadata ───────────────────────────────────────────────────────
  model_tags <- unname(attr(df_plot, "meta")$model_tags)

meta <- list(
  base_folder=paste0("output/inflow_progr_immigr/mcmc/",
                               "red_foi_exp_decay/"),
  model_tags=model_tags,
  model_colours=attr(df_plot, "meta")$model_colours,
  model_labels_short=setNames(
    c("constant-CoB", "constant-UK",
      "start yr=2000", "start yr=2005",
      "start yr=2010"), # , "start yr=2010,\nPAK=2005"
    model_tags)
)

attr(l_all_models, "meta") <- meta
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags

  l_data   <- l_params$data$l_ets_plot_multi_cntr
  data_yrs <- unique(l_data$India$df_ets_plot$year)
  y_fixed  <- F

  # ── reconstruct df from list-of-lists ────────────────────────────────────
  df_plot <- map2_dfr(
  l_all_models, names(l_all_models),
  function(l_model, mod_name) {
    imap_dfr(l_model, function(df_eth, eth_name) {

      llh_val <- as.numeric(attr(df_eth, "LLH"))

      df_eth %>%
        filter(year %in% 2006:2018) %>%
        group_by(year, n_sim) %>%
        summarise(value=sum(value),.groups="drop") %>%
        mutate(
          eth  =eth_name,
          model=mod_name,
          LLH  =llh_val     # scalar, same for all rows
        )
    })
  }
) %>%
  # only light work left here — no explosion of rows
  group_by(model, eth) %>%
  mutate(
    LLH  =mean(LLH),
    model=factor(model, levels=model_tags)
  ) %>%
  ungroup()

  df_llh <- df_plot %>%
    group_by(model, eth) %>%
    summarise(LLH  =unique(LLH),
              value=max(value),.groups="drop")

  df_data <- imap(l_data,
    ~.x$df_ets_plot %>% mutate(eth =.y)) %>%
    bind_rows() %>%
    group_by(year, eth) %>%
    summarise(data=sum(value, na.rm=T),.groups="drop")

  # ── plot ──────────────────────────────────────────────────────────────────
  p <- df_plot %>%
    ggplot(aes(x=year, colour=model)) + # , fill=model
    facet_wrap(~eth, scales=ifelse(y_fixed, "fixed", "free_y")) +
    geom_line(aes(y=value, group=interaction(n_sim, model)),
              alpha=1/4, linewidth=0.4) +
    geom_point(data=df_data,
               aes(x=year, y=data),
               colour="red", alpha=1/2, size=4,
               inherit.aes=F) +
    geom_text(data=df_llh,
              aes(y    =-Inf, x=-Inf,
                  vjust=-0.5 - (as.numeric(model) - 1) * 1.5,
                  label=paste0("LLH=", round(LLH))),
                  hjust=-0.1,
                  size=5,
                  show.legend=F) +
    scale_colour_manual(name= "",
                        values=model_colours,
                        labels=model_labels_short) +
    # scale_fill_manual(  name  ="",
    #                     values=model_colours,
    #                     labels=model_labels_short) +
    scale_x_continuous(breaks=seq(min(data_yrs), max(data_yrs), 2)) +
    scale_y_continuous(limits=c(0, NA)) +
    xlab("") + ylab("case number") +
    guides(colour=guide_legend(override.aes=list(alpha=1,linewidth=1.5)),
           # fill=guide_legend(override.aes=list(alpha=1, linewidth=1.5))
      ) +
    ggtitle("All cases per year") + # 
    theme_bw() + l_params$joint$standard_theme +
    theme(legend.position="top")

  print(p)

  if (save_flag) {
    plot_out <- paste0(base_folder,
      "summary_plots/fit/all_cases_model_comparison.pdf")
    dir.create(dirname(plot_out), showWarnings=T,recursive=T)
    ggsave(plot_out, plot=p, width=40,height=33,units="cm")
  }
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# TSE and age distributions

local({

  save_flag <- F

  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(l_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags

  l_ets      <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs    <- unique(l_ets$India$df_ets_plot$year)
  filter_yrs <- c(2006,2010,2014,2018)
  plot_pars  <- list(alpha=1/3, size=2)

  # ── observed data (same across models) ────────────────────────────────────
  df_data_base <- lapply(names(l_ets), \(x)
    l_ets[[x]]$df_ets_plot %>% mutate(eth=x)) %>%
    bind_rows() %>%
    filter(year %in% filter_yrs) %>%
    rename(data=value) %>%
    mutate(eth=fcn_shorten_geogr_names(eth))

  for (sel_var in c("n_tse", "age")[1]) {

    # ── simulated: summarise per chunk before binding ─────────────────────
    df_plot <- map2_dfr(
      l_all_models, names(l_all_models),
      function(l_model, mod_name) {
        imap_dfr(l_model, function(df_eth, eth_name) {
          df_eth %>%
            filter(year %in% sel_yrs, year %in% filter_yrs) %>%
            # group_by(year, age, n_tse, n_sim) %>%
            group_by(year, !!sym(sel_var), n_sim) %>%
            summarise(simulated=sum(value, na.rm=T),.groups="drop") %>%
            # group_by(year, !!sym(sel_var), n_sim) %>%
            # summarise(simulated=sum(simulated, na.rm=T),.groups="drop") %>%
            mutate(
              eth  =fcn_shorten_geogr_names(eth_name),
              model=factor(mod_name, levels=model_tags)
            )
        })
      }
    )
    # print(df_plot)
    
    # ── observed ──────────────────────────────────────────────────────────
    df_data <- df_data_base %>%
      group_by(year, !!sym(sel_var), eth) %>%
      summarise(data=sum(data, na.rm=T),.groups="drop")

    xlab_str <- ifelse(grepl("age", sel_var), "age", "time since entry (years)")

    p <- df_plot %>%
      ggplot(aes(x=!!sym(sel_var))) +
      facet_grid(eth ~ year, scales="free") +
      geom_line(aes(y=simulated,
                    group=interaction(n_sim, model),
                    colour=model),
                alpha=1/4, linewidth=2) +
      geom_point(data  =df_data,
                 aes(y=data),
                 colour="black", alpha=plot_pars$alpha,
                 size  =plot_pars$size) +
      scale_colour_manual(name  ="",
                          values=model_colours,
                          labels=model_labels_short) +
      guides(colour=guide_legend(
        override.aes=list(alpha=1, linewidth=1.5))) +
      xlab(xlab_str) + ylab("case number") +
      ggtitle(paste0(
        ifelse(grepl("age", sel_var), "Age", "Time-since-entry"),
        " distributions — model comparison")) +
      theme_bw() +
      l_params$joint$standard_theme +
      theme(legend.position="top")

    p <- p + if (grepl("age", sel_var)) {
      scale_x_discrete(breaks=show_every_nth(n=8))
    } else {
      scale_x_continuous()
    }

    if (save_flag) {
      plot_out <- paste0(base_folder,
              "summary_plots/fit/distrib_", sel_var,
              "_",length(filter_yrs),"year.pdf")
      dir.create(dirname(plot_out), showWarnings=F, recursive=T)
      ggsave(plot_out, p, width=32, height=24, units="cm")
    }

    print(p)

    rm(df_plot)
    gc()

  } # end for loop
})



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PANELS ARE TSE/AGE, YEARS are on X-AXIS

local({

  save_flag <- F

  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(l_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags

  l_ets        <- l_params$data$l_ets_plot_multi_cntr
  sel_yrs      <- unique(l_ets$India$df_ets_plot$year)
  tse_show_max <- 5
  plot_pars    <- list(alpha=1/3, size=2)

  # ── observed data (same across models) ────────────────────────────────────
  df_data_base <- lapply(names(l_ets), \(x)
    l_ets[[x]]$df_ets_plot %>% mutate(eth=x)) %>%
    bind_rows() %>%
    rename(data=value) %>%
    mutate(eth=fcn_shorten_geogr_names(eth))

    for (sel_var in c("n_tse", "age")[2]) {

    # ── age bands (only for age) ───────────────────────────────────────────
    age_band_yrs <- 10   # change to 5 if you want finer bands
    age_range <- c(10, 60)
    
    # function
    add_age_band <- function(df, age_rng = age_range) {
  df <- df %>%
    ungroup() %>%
    mutate(
      age_num = as.numeric(sub("\\[(\\d+),.*|^(\\d+)\\+$", "\\1\\2",
                               as.character(age)))
    )

  # ── flexible age filter (half-open interval [lo, hi)) ──
  if (!is.null(age_rng)) {
    df <- df %>% filter(age_num >= age_rng[1], age_num < age_rng[2])
  }

  df %>%
    mutate(
      age_band = paste0(floor(age_num/age_band_yrs)*age_band_yrs, "-",
                        floor(age_num/age_band_yrs)*age_band_yrs + (age_band_yrs-1)),
      age_band = if_else(
        floor(age_num/age_band_yrs)*age_band_yrs >= 80, "80+", age_band)
    ) %>%
    mutate(
      age_band = factor(age_band,
        levels = c(paste0(seq(0, 70, age_band_yrs), "-",
                          seq(age_band_yrs - 1, 79, age_band_yrs)), "80+"))
    ) %>%
    mutate(age_band = droplevels(age_band))   # drop now-empty bands
}

    # ── simulated: summarise per chunk before binding ─────────────────────
    df_plot <- map2_dfr(
      l_all_models, names(l_all_models),
      function(l_model, mod_name) {
        imap_dfr(l_model, function(df_eth, eth_name) {

          df_out <- df_eth %>%
            filter(year %in% sel_yrs)

          if (sel_var == "n_tse") {
            df_out <- df_out %>%
              ungroup() %>%
              filter(n_tse <= tse_show_max) %>%
              # select(year, age, value, n_sim) %>%
              group_by(year, n_tse, n_sim) %>%
              summarise(simulated=sum(value, na.rm=T),.groups="drop") %>%
              mutate(sel_var_val=factor(
                  paste0("TSE=[", 2*(n_tse-1), ",", 2*n_tse, ")"),
                  levels=paste0("TSE=[",2*(seq_len(tse_show_max)-1), ",",
                                    2* seq_len(tse_show_max),    ")") )) %>%
              select(!n_tse)

          } else {  # age
            df_out <- # df_out %>%
              add_age_band(df_out) %>% # ,has_age_br=F
              group_by(year,age_band,n_sim) %>%
              summarise(simulated=sum(value, na.rm=T),.groups="drop") %>%
              rename(sel_var_val=age_band)
          }

          df_out %>%
            mutate(eth  =fcn_shorten_geogr_names(eth_name),
                   model=mod_name)
        })
      }
    ) %>%
      mutate(model=factor(model, levels=model_tags))

    # ── observed ──────────────────────────────────────────────────────────
    df_data <- if (sel_var == "n_tse") { # df_data_base %>% { 
          df_data_base %>% 
            group_by(.,year,n_tse,eth) %>%
            summarise(data=sum(data, na.rm=T),.groups="drop") %>%
            filter(n_tse <= tse_show_max) %>%
            mutate(sel_var_val=factor(
              paste0("TSE=[", 2*(n_tse-1), ",", 2*n_tse, ")"),
              levels=paste0(
                      "TSE=[", 2*(seq_len(tse_show_max)-1), ",",
                      2* seq_len(tse_show_max),")") )) %>%
            select(!n_tse)
        } else {
          add_age_band(df_data_base) %>% # ,has_age_br=T
            group_by(year, age_band, eth) %>%
            summarise(data=sum(data, na.rm=T),.groups="drop") %>%
            rename(sel_var_val=age_band)
        }
      # }

    # ── plot ──────────────────────────────────────────────────────────────
    p <- df_plot %>%
      ggplot(aes(x=year)) +
      facet_grid(eth ~ sel_var_val, scales="free_y") +

      geom_line(aes(y     =simulated,
                    group =interaction(n_sim, model),
                    colour=model),
                alpha=1/3, linewidth=2/3) +

      geom_point(data  =df_data,
                 aes(x=year, y=data),
                 colour="black", alpha=plot_pars$alpha,
                 size  =plot_pars$size) +

      scale_colour_manual(name="",
                          values=model_colours,
                          labels=model_labels_short) +
      guides(colour=guide_legend(
        override.aes=list(alpha=1, linewidth=1.5))) +
      xlab("")+ylab("case number") +
      ggtitle(paste0(
        ifelse(sel_var == "age", "Age", "Time-since-entry"),
        " dynamics - model comparison")) +
      theme_bw() +
      l_params$joint$standard_theme +
      theme(axis.text.x=element_text(angle=0, size=13),
        strip.text=element_text(size=16),
            legend.position="top")

    # no scale_x_discrete needed — x is always year here
    p <- p+scale_x_continuous()

    if (save_flag) {
      plot_out <- paste0(base_folder,
                          "summary_plots/fit/distrib_", sel_var,
                         "_year_xaxis.pdf")
      dir.create(dirname(plot_out), showWarnings=F, recursive=T)
      ggsave(plot_out, p, width=40, height=24, units="cm")
    }

    print(p)

    rm(df_plot, df_data)
    gc()

  } # end for loop

})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOTS PER ethnicity: age distributions (x-axis) 
# faceted by time-since-entry (rows) and year (columns)
# *selected models on one plot*

local({
  
  save_flag      <- F
  x_n_show_discr <- 8
  y_axes_up_lim  <- NA
  line_w_val     <- 1
  y_scale_val    <- "free"
  sel_yrs        <- seq(2006, 2018, 4)
  
  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(l_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags
  
  list_par <- l_params
  
  # ── select only 3 models ──────────────────────────────────────────────────
  sel_models <- model_tags
  #[grepl("cobtrendconstant|foiukconstant|startyr2000|startyr2005",
  #                                model_tags)]
  
  # ── TSE brackets (computed once) ──────────────────────────────────────────
  tse_brackets <- c("0-2", "2-6", "6-10", "10-20", "20+")
  brk_df <- tibble(lab=tse_brackets) %>%
    mutate(
      lower=parse_number(sub("-.+$", "", lab)),
      upper=if_else(grepl("\\+", lab), Inf,
                    parse_number(sub("^.+-", "", lab)))
    )
  tse_breaks <- sort(unique(c(brk_df$lower[1],
                              brk_df$upper[is.finite(brk_df$upper)],
                              Inf)))
  
  # ── observed data (computed once) ─────────────────────────────────────────
  df_data_all <- lapply(
    names(list_par$data$l_ets_plot_multi_cntr),
    \(sel_eth)
    list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
      mutate(
        eth      =sel_eth,
        tse_val  =n_tse * list_par$joint$d_age,
        tse_bracket=cut(tse_val, breaks=tse_breaks,
                        labels=tse_brackets,
                        right=T, include.lowest=T)
      ) %>%
      group_by(eth, year, tse_bracket, age) %>%
      summarise(value=sum(value, na.rm=T),
                type ="data",.groups="drop")
  ) %>% bind_rows()
  
  # ── loop: ethnicity only ──────────────────────────────────────────────────
  for (sel_eth in names(list_par$data$l_ets_plot_multi_cntr)[1]) {
    
    cat("Plotting:", sel_eth, "\n")
    
    # ── combine simulated data across the 3 selected models ───────────────
    df_simul <- map_dfr(sel_models, function(mod_tag) {
      l_all_models[[mod_tag]][[sel_eth]] %>%
        filter(year %in% sel_yrs) %>%
        mutate(
          tse_val  =n_tse * list_par$joint$d_age,
          tse_bracket=cut(tse_val, breaks=tse_breaks,
                          labels=tse_brackets,
                          right=T, include.lowest=T),
          model    =mod_tag
        ) %>%
        group_by(year, tse_bracket, age, n_sim, model) %>%
        summarise(value=sum(value, na.rm=T),.groups="drop") %>%
        mutate(type="simul")
    })
    
    # ── observed for this eth ─────────────────────────────────────────────
    df_data <- df_data_all %>%
      filter(eth == sel_eth, year %in% sel_yrs) %>%
      select(!eth)
    
    # ── plot ──────────────────────────────────────────────────────────────
    p <- ggplot() +
      facet_grid(tse_bracket ~ year, scales=y_scale_val) +
      geom_line(data   =df_simul,
                aes(x  =age,
                    y  =value,
                    group=interaction(n_sim, model),
                    colour=model),
                linewidth=line_w_val,
                alpha  =1/3) +
      
      geom_point(data=df_data,
                 aes(x=age,y=value),size=1,
                 colour="black", alpha=1/2) +
      
      scale_x_discrete(breaks=show_every_nth(n=x_n_show_discr)) +
      scale_y_continuous(expand=expansion(0.02, 0.12)) +
      scale_colour_manual(
        values=model_colours[sel_models],
        labels=model_labels_short[sel_models],
        name="") +
      labs(x     ="",
           y     ="case number",
           title =sel_eth
           # subtitle="constant-CoB vs constant-UK vs start yr=2000"
      ) +
      theme_bw() +
      list_par$joint$standard_theme +
      theme(legend.position="top",
            plot.subtitle=element_text(size=15)) +
      guides(colour=guide_legend(
        override.aes=list(alpha=1, linewidth=1.5)))
    
    if (!is.na(y_axes_up_lim)) {
      p <- p + ylim(NA, y_axes_up_lim)
    }
    
    # ── save ──────────────────────────────────────────────────────────────
    if (save_flag) {
      filename <- paste0(
        base_folder, "summary_plots/fit/tse_age_sim_fit/tse_age_year_",
        sel_eth, "_overlay_constant_startyr2000",
        ifelse(grepl("fix", y_scale_val), "_yfixed", ""),
        "_sel_yrs.pdf")
      dir.create(dirname(filename), showWarnings=F, recursive=T)
      cat("Saving:", basename(filename), "\n")
      ggsave(filename, plot=p, width=33, height=26,
             units="cm", device=cairo_pdf)
    }
    
    print(p)
    
    rm(df_simul, df_data, p)
    gc()
    
  } # end eth loop
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# PLOTS PER ethnicity: age distributions (x-axis) 
# faceted by time-since-entry (rows) and year (columns)
# *each model on separate plots*

local({

  save_flag      <- F
  x_n_show_discr <- 8
  y_axes_up_lim  <- NA
  line_w_val     <- 1/2
  y_scale_val    <- "fixed"
  sel_yrs        <- seq(2006, 2018, 2)

  # ── unpack metadata ───────────────────────────────────────────────────────
  meta               <- attr(l_all_models, "meta")
  base_folder        <- meta$base_folder
  model_colours      <- meta$model_colours
  model_labels_short <- meta$model_labels_short
  model_tags         <- meta$model_tags

  list_par <- l_params

  # ── TSE brackets (computed once) ──────────────────────────────────────────
  tse_brackets <- c("0-2", "2-6", "6-10", "10-20", "20+")
  brk_df <- tibble(lab=tse_brackets) %>%
    mutate(
      lower=parse_number(sub("-.+$", "", lab)),
      upper=if_else(grepl("\\+", lab), Inf,
                      parse_number(sub("^.+-", "", lab)))
    )
  tse_breaks <- sort(unique(c(brk_df$lower[1],
                               brk_df$upper[is.finite(brk_df$upper)],
                               Inf)))

  # ── observed data (computed once, outside loops) ──────────────────────────
  df_data_all <- lapply(
    names(list_par$data$l_ets_plot_multi_cntr),
    \(sel_eth)
      list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
        mutate(
          eth        =sel_eth,
          tse_val    =n_tse * list_par$joint$d_age,
          tse_bracket=cut(tse_val, breaks=tse_breaks,
                            labels=tse_brackets,
                            right=T, include.lowest=T)
        ) %>%
        group_by(eth, year, tse_bracket, age) %>%
        summarise(value=sum(value, na.rm=T),
                  type ="data",.groups="drop")
  ) %>% bind_rows()

  # ── loop: ethnicity × model ───────────────────────────────────────────────
  for (sel_eth in names(list_par$data$l_ets_plot_multi_cntr)) {
    for (k_model in seq_along(model_tags)) {

      mod_tag   <- model_tags[k_model]
      mod_label <- model_labels_short[[k_model]]
      mod_col   <- model_colours[[k_model]]

      cat("Plotting:", sel_eth, "|", mod_label, "\n")

      # ── simulated for this eth × model ────────────────────────────────
      # access directly from list — no filter needed
      df_eth <- l_all_models[[mod_tag]][[sel_eth]]

      df_tse_brackets <- df_eth %>%
        filter(year %in% sel_yrs) %>%
        mutate(
          tse_val    =n_tse * list_par$joint$d_age,
          tse_bracket=cut(tse_val, breaks=tse_breaks,
                            labels=tse_brackets,
                            right=T, include.lowest=T)
        )

      # mean across sims per L_type (for stacked bar)
      sim_by_type <- df_tse_brackets %>%
        group_by(year, tse_bracket, age, n_sim, L_type) %>%
        summarise(value=sum(value, na.rm=T),.groups="drop") %>%
        group_by(year, tse_bracket, age, L_type) %>%
        summarise(value=mean(value),.groups="drop")

      # observed for this eth
      df_data <- df_data_all %>%
        filter(eth == sel_eth, year %in% sel_yrs)

      # combined for geom_line / geom_point
      df_plot <- bind_rows(
        df_tse_brackets %>%
          group_by(year, tse_bracket, age, n_sim) %>%
          summarise(value=sum(value), type="simul",.groups="drop"),
        df_data %>% select(!eth)
      )

      # ── plot ───────────────────────────────────────────────────────────
      p <- df_plot %>%
        ggplot(aes(x=age, y=value)) +
        facet_grid(tse_bracket ~ year, scales=y_scale_val) +

        geom_line(data     =df_plot %>% filter(grepl("sim", type)),
                  aes(group=n_sim),
                  linewidth=line_w_val,
                  colour   =mod_col,
                  alpha    =1/3) +

        geom_point(data  =df_plot %>% filter(grepl("data", type)),
                   colour="red", alpha=1/2) +

        geom_bar(data =sim_by_type,
                 aes(fill=L_type, group=1),
                 stat  ="identity",
                 alpha =1/3, colour=NA) +

        scale_x_discrete(breaks=show_every_nth(n=x_n_show_discr)) +
        scale_y_continuous(expand=expansion(0.02, 0.12)) +
        scale_fill_manual(values=c("lightgrey", "blue")) +

        labs(x="", y="case number", fill="latent type",
             title   =sel_eth,
             subtitle=mod_label) +

        theme_bw() +
        list_par$joint$standard_theme +
        theme(legend.position="top")

      if (!is.na(y_axes_up_lim)) {
        p <- p + ylim(NA, y_axes_up_lim)
      }

      # ── save ───────────────────────────────────────────────────────────
      if (save_flag) {
        filename <- paste0(
          base_folder, "summary_plots/fit/tse_age_sim_fit/tse_age_year_",
          sel_eth, "_",
          gsub("foicob_foiuk_fixed_expdecay_|foicob_|foiuk_", "", mod_tag),
          ifelse(grepl("fix", y_scale_val), "_yfixed", ""),
          ".pdf")
        dir.create(dirname(filename), showWarnings=F, recursive=T)
        cat("Saving:", basename(filename), "\n")
        ggsave(filename, plot=p, width=44, height=22,
               units="cm", device=cairo_pdf)
      }

      print(p)

      rm(df_eth, df_tse_brackets, sim_by_type, df_plot)
      gc()

    } # end model loop
  }   # end eth loop
})


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# LTBI PREVALENCE VS MODEL

# can delete large object "l_all_models"
rm(l_all_models)

local({

load(list.files(paste0(base_folder,
    "foicob_foiuk_fixed_expdecay_startyr2005/"),pattern=".Rdata",full.names=T)[1] )

save_flag <- F  
n_sample <- 2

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
  filter(year > 2010)



source("inflow_progr_immigr/functions/load_plot_theme.R")
# ── plot ──────────────────────────────────────────────────────────────────
p <- ggplot() +
  facet_wrap(~eth) +
  geom_line(data=df_sims %>% filter(year>2013),
            aes(x=year, y=value*100,
                group=n_sim, color="Model"),
            linewidth=1/2, alpha=1/3) +
  geom_point(data=l_params$data$latent_testing_2019_2023 %>%
               mutate(eth=fcn_shorten_geogr_names(CoB)) %>%
               filter(grepl("positivit", name)),
             aes(x=year, y=value*100, color="Data"),  # adjust y if needed
             size=5, alpha=1/2) +
  scale_color_manual(name="",
                     values=c("Model"="black","Data"="blue")) +
  xlab("") + ylab("% LTBI positive") +
  labs(caption=paste0(
        "Source: Data from Tuberculosis in England, 2024 report.\n",
        "Modelled prevalence=Ls+Lf+R\n",
        "Model version: FoI-UK decline from 2005"  )) +
  scale_x_continuous(breaks=2000:2024) +
  scale_y_continuous(limits=c(0, NA)) +
  theme_bw() + # l_params$joint$standard_theme + 
  theme(plot.caption=element_text(size=13))

if (save_flag) {
    ggsave(paste0(base_folder,"summary_plots/",
      "LTBI_preval_no_age_model_report.png"),
          width=44,height=22,units="cm")
}
print(p)
})

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###  
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# local({
# 
#   qs_files <- grep("foicob_f",list.files(paste0(base_folder,"summary_plots"),
#           pattern="\\.qs$", full.names=T),value=T)
# 
#   for (f in qs_files) {
#     
#     model_name <- tools::file_path_sans_ext(basename(f))
#     cat("Processing:", model_name, "\n")
#     
#     df <- qs2::qs_read(f)
#     
#     # ── extract LLH per ethnicity before dropping ─────────────────────────
#     llh_by_eth <- df %>%
#       distinct(eth, LLH) %>%
#       deframe()   # named vector: eth → LLH
#     
#     # ── split by eth, drop redundant cols ────────────────────────────────
#      l_out <- df %>%
#       select(!c(age_br, preval, LLH)) %>%
#       group_by(eth) %>%
#       group_split(.keep=T) %>%          #.keep=T retains eth col temporarily
#       lapply(\(d) {
#         eth_name <- unique(d$eth)            # get name from the data itself
#         d %>%
#           select(!eth) %>%
#           structure(LLH=llh_by_eth[eth_name])
#       }) %>%
#       setNames(sapply(., \(d) {             # name from attribute after the fact
#         names(attr(d, "LLH"))
#       }))
#     
#     # ── re-save ───────────────────────────────────────────────────────────
#     qs2::qs_save(l_out, f)   # gsub("\\.qs","_trim.qs",f)
#     
#     rm(df, l_out)
#     gc()
#     
#     cat("  done\n")
#   }
# })
