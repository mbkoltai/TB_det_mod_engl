# load data
if (immigr_scaleup_other_source_cntrs) {
immigr_scaling <- read_csv(
  file="data/demogr_migration_data/immigr_other_cntrs_scaling.csv") %>%
  filter(grepl(sel_ethn_group, Ethnicity))
message("scaling up immigration numbers to account for immigration from other countries.")
} else {
  rm(immigr_scaling)
}