# quick check of a result
# ll = qs2::qs_read(
#   paste0("output/inflow_progr_immigr/mcmc/red_foi_exp_decay/",
#   "summary_plots/qs_files/cobtrend2000_uktrend2000/",
#   "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant_NONLIN.qs"))

# ll$India |> 
#   filter(year %in% 2006:2018) |> 
#   group_by(year,n_sim) |>
#   summarise(value=sum(value)) |>
# ggplot(aes(x=year,y=value,group=n_sim)) + 
#   geom_line(alpha=1/2) + theme_bw()

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load from multiple model setups

# if (!exists("df_plot")) {# }

df_plot <- local({

  # save_flag <- T

  
  base_folder <- "output/inflow_progr_immigr/mcmc/red_foi_exp_decay/"
    
  # ── 0. Folders / model labels ──────────────────────────────────────────────

  model_tags <- c(
    # no trend
    "cobtrendzero_uktrendzero_foicobfit_foiukfit",
    # from 2000
      # one trend zero
      "cobtrendzero_2000_uktrendfit_2000_foicobfit_foiukconstant",
      "cobtrendfit_2000_uktrendzero_2000_foicobconstant_foiukfit",
      # both trends fitted
      "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant",
    # from 2005, both trends fitted
    "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst",
    # from 2010, both trends fitted
    "cobtrendfit_2010_uktrendfit_2010_foicobconstant_foiukconstant"
    )

  # NB: "zero" and "constant" both mean the trend is fixed to 0
  #     (differing only by an earlier naming convention).

  # ── Short labels built from the new tags ───────────────────────────────────
  model_labels_short <- vapply(model_tags, function(tag) {
    yr      <- stringr::str_extract(tag, "20\\d{2}")
    cob_fit <- grepl("cobtrendfit", tag)
    uk_fit  <- grepl("uktrendfit",  tag)

    if (cob_fit && uk_fit) {
      paste0("fitted\n", yr)               # both trends fitted
    } else if (!cob_fit && !uk_fit) {
      "constant\nβ-all"                    # both fixed
    } else if (!cob_fit) {
      "constant\nβ-CoB"                    # CoB fixed, UK fitted
    } else {
      "constant\nβ-UK"                     # UK fixed, CoB fitted
    }
  }, character(1), USE.NAMES = FALSE)

  model_colours <- setNames(
      c("black",   # for constant (both fixed)
        "darkgrey", # CoB fixed
        "grey",     # UK fixed
        "#E69F00", # 2000, both fitted
        "#56B4E9", # 2005
        "#009E73"# , # 2010
        # "#CC79A7"
        ), model_tags)

  output_folders <- setNames(
    paste0(base_folder, model_tags, "_NONLIN/"),
    model_tags
  )
  stopifnot(all(dir.exists(output_folders)))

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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# !!!!!!
# WARNING: these are large files, 
# loading them can make the session run out of memory and crash
# !!!!!!

# ── 0. Define models / run simulations ───────────────────────────────────────
if (!exists("l_all_models")){

  base_folder <- "output/inflow_progr_immigr/mcmc/red_foi_exp_decay/"
  qs_dir      <- paste0(base_folder, "summary_plots/qs_files/")

  model_tags <- c(
    "cobtrendzero_uktrendzero_foicobfit_foiukfit",
    "cobtrendzero_2000_uktrendfit_2000_foicobfit_foiukconstant",
    "cobtrendfit_2000_uktrendzero_2000_foicobconstant_foiukfit",
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant",
    "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst",
    "cobtrendfit_2010_uktrendfit_2010_foicobconstant_foiukconstant"
  )

  # subfolder = cobtrend{yr}_uktrend{yr}/ for the year models, root otherwise
  subfolder <- vapply(model_tags, function(tag) {
    yr <- stringr::str_extract(tag, "20\\d{2}")
    if (is.na(yr)) "" else paste0("cobtrend", yr, "_uktrend", yr, "/")
  }, character(1))

  qs_paths <- setNames(
    paste0(qs_dir, subfolder, model_tags, "_NONLIN.qs"),
    paste0(model_tags, "_NONLIN")
  )

  if (all(file.exists(qs_paths))) {

    # ── slim reader: drop L_type (re-load at full resolution if ever needed),
    #    filter to year >= 2000, keep age & n_tse, preserve the LLH attribute ──
    slim_qs <- function(path, min_year = 2000L) {
      ll <- qs2::qs_read(path)
      out <- lapply(ll, function(df) {
        llh <- attr(df, "LLH")
        df  <- df[df$year >= min_year, , drop = FALSE]
        if ("L_type" %in% names(df)) {
          df <- df |>
            group_by(n_tse, year, age, n_sim) |>
            summarise(value = sum(value), .groups = "drop")
        }
        attr(df, "LLH") <- llh
        df
      })
      rm(ll); gc()
      out
    }

    # READ IN QS FILES (one full object live at a time)
    l_all_models <- lapply(qs_paths, slim_qs)

  } else {

    # this creates the QS files
    source("inflow_progr_immigr/functions/create_qs_files.R")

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
    gsub("yr"," yr=",gsub("\n","-",
      attr(df_plot,"meta")$model_labels_short)),
    names(l_all_models))
)