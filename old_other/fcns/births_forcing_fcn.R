# births are all into the UK-born population
if (uniform_birth) {
  birth_rate <- tot_pop_size*(1/120)
  # array(unlist(lapply(prop_uk_nonukborn_LT_ST_ons2011, function(x) sum(ethn_demogr*x))))/sum(ethn_demogr) 
} else {
  # read in births data
  births_2011_2060 <- fcn_readin_or_downloadgithub(
    url_path=url_list[grepl("birth",url_list)],
    folder_path="data/demogr_migration_data/IBM/reformat_txt_to_csv/",
    filename="births_2011-2060_L_6c.csv") %>% 
    group_by(Year,Ethnicity) %>% summarise(value=sum(Value)) %>%
    mutate(Ethnicity=gsub("_","-",Ethnicity))

  # interpolation fcn for seas forcing & extern introds
  fcn_interp_births <- approxfun(data.frame(
    t=(births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$Year,
    births=(births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$value ),rule=2)
  # check: plot(2011:2060,births_fcn(v=2011:2060))
  #        points(2011:2060,
  #             (births_2011_2060 %>% filter(grepl(sel_ethn_group,Ethnicity)))$value,col="red",cex=0.4)

}