# load libraries
# source("inflow_progr_immigr/functions/inflow_progr_immigr_functions.R")
# load("inflow_progr_immigr/l_params.Rdata")

local({
# panel 1
ETS_timesinceent_ukentyr <- read_csv(
  "data/ETS files/ETS_timesinceent_ukentyr_100226_v2_NEW_TSE.csv")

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
  filter(year %in% 2002:2019) |>
ggplot(aes(x=year,y=value,group=type,color=type)) + # 
  facet_wrap(~ethn,scales="free_y") +
  geom_line(linetype="dashed") + # linewidth=2/3
  geom_point(shape=21,size=2.5) +
  geom_point(data=df_turn_point_case,color="firebrick4",size=2.5) +
  geom_point(data=df_turn_point_imm,color="steelblue",size=2.5) +
  scale_x_continuous(breaks=seq.default(2002,2018,4)) +
  scale_y_continuous(limits=c(0,NA)) +
  scale_color_manual(values=c("grey26","black")) +
  geom_vline(xintercept=c(2006,2018),linetype="dashed") +
  labs(x="",y="Number of arrivals",color="") +
  theme_bw() + l_params$joint$standard_theme +
  theme(legend.position="none") + 
  theme(axis.text.x=element_text(angle=0))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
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
                            "foicob_foiuk_fixed_expdecay_startyr2005/"),
                    full.names=T)[1]
      )
    source("inflow_progr_immigr/functions/load_plot_theme.R")
  }

  # ── unpack metadata ───────────────────────────────────────────────────────
  model_tags <- unname(attr(df_plot, "meta")$model_tags)

  # keep only the first two model versions: constant-CoB, constant-UK
  keep_tags <- model_tags[1:2]

meta <- list(
  base_folder=paste0("output/inflow_progr_immigr/mcmc/",
                               "red_foi_exp_decay/"),
  model_tags=model_tags,
  model_colours=attr(df_plot, "meta")$model_colours,
  model_labels_short=setNames(
    c("constant-FoI-CoB", "constant-FoI-UK",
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
  l_all_models <- l_all_models[names(l_all_models) %in% keep_tags]

  l_data   <- l_params$data$l_ets_plot_multi_cntr
  data_yrs <- unique(l_data$India$df_ets_plot$year)
  y_fixed  <- F

  # ── reconstruct df from list-of-lists ────────────────────────────────────
  df_plot <- map2_dfr(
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
  # only light work left here — no explosion of rows
  group_by(model, eth) |>
  mutate(
    LLH  =mean(LLH),
    model=factor(model, levels=keep_tags)   # restrict factor levels to the 2 kept
  ) |>
  ungroup() |>
    mutate(eth=ifelse(grepl("Africa",eth),"Sub-Saharan Africa",eth))

  df_llh <- df_plot |>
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
  p <- df_plot |>
    ggplot(aes(x=year, colour=model)) + # , fill=model
    facet_wrap(~eth, scales=ifelse(y_fixed, "fixed", "free_y")) +
    geom_line(aes(y=value, group=interaction(n_sim, model)),
              alpha=1/4, linewidth=0.4) +
    # data: thin dashed black connecting line + empty black circles
    geom_line(data=df_data,
              aes(x=year, y=data, group=eth),
              colour="black", linewidth=0.4, linetype="dashed",
              inherit.aes=F) +
    geom_point(data=df_data,
               aes(x=year, y=data),
               shape=21, fill=NA, colour="black",
               size=3, stroke=0.6,
               inherit.aes=F) +
    # highlight turning point year
    geom_point(data=df_turn_point,aes(x=year,y=data),color="firebrick4",size=2.5) +
    geom_point(data=df_turn_point_imm,aes(x=year,y=data),color="steelblue",size=2.5) +
    ##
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
    scale_x_continuous(breaks=seq(min(data_yrs), max(data_yrs), 4)) +
    scale_y_continuous(limits=c(0, NA)) +
    xlab("") + ylab("Number of diagnosed cases") +
    guides(colour=guide_legend(override.aes=list(alpha=1,linewidth=1.5)),
           # fill=guide_legend(override.aes=list(alpha=1, linewidth=1.5))
      ) +
    # ggtitle("All cases per year") + # 
    theme_bw() + l_params$joint$standard_theme +
    theme(legend.position="none") + 
    theme(axis.text.x=element_text(angle=0))

  print(p)
})

# print(p2_imm)

###

# library(patchwork)

# (p2_imm | p3_fits) +
#   plot_annotation(tag_levels="A") &
#   theme(plot.tag=element_text(size=24, face="bold"))

(p2_imm | p3_fits) +
  plot_annotation(tag_levels="A") &
  theme(plot.tag=element_text(size=24, face="bold"),
        plot.margin=margin(5, 12, 5, 12),
        plot.background=element_rect(colour="grey40", linewidth=0.5))

ggsave("repo_output/main_figs/fig1_imm_case_trend.png",
  width=6e3,height=2e3,units="px",dpi=300)

})