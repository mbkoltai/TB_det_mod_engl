### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# load from multiple model setups

# if (!exists("df_multi_mod_par_sampl")) {# }

param_sample_file <- paste0("output/inflow_progr_immigr/mcmc/",
  "red_foi_exp_decay/summary_plots/df_param_samples_mult_models.csv")

if (file.exists(param_sample_file)) {
  df_multi_mod_par_sampl <- read_csv(param_sample_file)
} else {
  
df_multi_mod_par_sampl <- local({

    base_folder <- "output/inflow_progr_immigr/mcmc/red_foi_exp_decay/"

  # ── 0. Folders / model labels ──────────────────────────────────────────────
  # bare tags
  model_tags <- c(
    "cobtrendzero_uktrendzero_foicobfit_foiukfit",
    "cobtrendzero_2000_uktrendfit_2000_foicobfit_foiukconstant",
    "cobtrendfit_2000_uktrendzero_2000_foicobconstant_foiukfit",
    "cobtrendfit_2000_uktrendfit_2000_foicobconstant_foiukconstant",
    "cobtrendfit_uktrendfit_2005_foicobconst_foiukconst",
    "cobtrendfit_2010_uktrendfit_2010_foicobconstant_foiukconstant"
  )

  # subfolder from the tag's year: no_trend / trend_startyr_YYYY
  subfolder <- vapply(model_tags, function(tag) {
    yr <- stringr::str_extract(tag, "20\\d{2}")
    if (is.na(yr)) "no_trend/" else paste0("trend_startyr_", yr, "/")
  }, character(1), USE.NAMES = FALSE)

  # ── labels ──────────────────────────────────────────────────────────────────
  model_labels_short <- setNames(vapply(model_tags, function(tag) {
    yr      <- stringr::str_extract(tag, "20\\d{2}")
    cob_fit <- grepl("cobtrendfit", tag)
    uk_fit  <- grepl("uktrendfit",  tag)
    if (cob_fit && uk_fit)        paste0("fitted\n", yr)
    else if (!cob_fit && !uk_fit) "constant\nβ-all"
    else if (!cob_fit)            "constant\nβ-CoB"
    else                          "constant\nβ-UK"
  }, character(1), USE.NAMES = FALSE), model_tags)

  model_colours <- setNames(
    c("black", "darkgrey", "grey", "#E69F00", "#56B4E9", "#009E73"),
    model_tags)

  # chain folders: base_folder + subfolder + tag_NONLIN/
  output_folders <- setNames(
    paste0(base_folder, subfolder, model_tags, "_NONLIN/"),
    model_tags)
  stopifnot(all(dir.exists(output_folders)))

  # ── 1. Read all chains ─────────────────────────────────────────────────────

  all_draws_multi <- map2_dfr(
    output_folders, names(output_folders),     # names are bare tags
    function(folder, model_label) {
      files <- list.files(folder, pattern="\\.Rdata$", full.names=T)
      # print(files)
      map2_dfr(files, seq_along(files),
~extract_mcmc_params(.x,.y, burn_in=0, adapt_burn_in=F)) %>%
mutate(model=model_label)                     # model = bare tag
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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# !!!!!!
# WARNING: these are large files, 
# loading them can make the session run out of memory and crash
# !!!!!!

# ── 0. Define models / run simulations ───────────────────────────────────────
# ── 0. Define models / run simulations ───────────────────────────────────────
if (!exists("l_all_models")){

  qs_file_path <- "output/inflow_progr_immigr/mcmc/red_foi_exp_decay/summary_plots/qs_files_summ.Rdata"
  if (file.exists(qs_file_path)) {
    l_all_models <- load(file = qs_file_path)
  } else {
  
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

  # subfolder: cobtrend{yr}_uktrend{yr}/ for year models,
  #            cobtrendzero_uktrendzero/ for the no-trend model
  subfolder <- vapply(model_tags, function(tag) {
    yr <- stringr::str_extract(tag, "20\\d{2}")
    if (is.na(yr)) "cobtrendzero_uktrendzero/"
    else           paste0("cobtrend", yr, "_uktrend", yr, "/")
  }, character(1))

  qs_paths <- setNames(
    paste0(qs_dir, subfolder, model_tags, "_NONLIN.qs"),   # path keeps _NONLIN
    model_tags                                              # names bare — no _NONLIN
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
    print("Will now read QS files...")
    l_all_models <- lapply(qs_paths, slim_qs)

  } else {

    # this creates the QS files
    # source("inflow_progr_immigr/functions/create_qs_files.R")
    message("No .qs files!")
  
    }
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
    unname(attr(df_multi_mod_par_sampl, "meta")$model_colours), #  "#CC79A7",
    names(l_all_models)),
  model_labels_short=setNames(
    gsub("yr"," yr=",gsub("\n","-",
      attr(df_multi_mod_par_sampl,"meta")$model_labels_short)),
    names(l_all_models))
)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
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
