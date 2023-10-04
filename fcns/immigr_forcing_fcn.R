library(httr)
## Forcing function data
# Flux <- matrix(ncol=2,byrow=TRUE,data=...)
# the forcing functions; rule = 2 avoids NaNs in interpolation
# Depo <- approxfun(x = Flux[,1], y = Flux[,2], method = "linear", rule = 2)
## the ODE model
# sediment <- function( t, O2, k) {list(c(Depo(t) - k * O2), depo = Depo(t))}
# solve
# Out <- ode(times = 1:365, func = sediment, y = c(O2 = 63), parms = c(k=0.01))

# "data/demogr_migration_data/V1/migrant_journey_updatedSep21.csv"
migrant_journey_updatedSep21 <- read_csv("data/demogr_migration_data/V1/migrant_journey_updatedSep21.csv")

new_visas <- migrant_journey_updatedSep21 %>% 
  filter(year_issued==year) %>% # 
  group_by(year_issued,nationality) %>%
  summarise(new_visa=sum(value)) 
# plot
new_visas %>% 
ggplot(aes(x=year_issued,y=new_visa)) + geom_line() + 
  facet_wrap(~nationality,scales = "free_y") + theme_bw()

# expiries per year
emigr <- migrant_journey_updatedSep21 %>% filter(grepl("Exp",status_year_end)) %>%
  group_by(nationality,year) %>% summarise(value=sum(value)) %>%
  group_by(nationality) %>%
  mutate(exp_visa=ifelse(year==min(year),value,value-lag(value,order_by=year,n=1) ))

# plot together
left_join(new_visas %>% rename(year=year_issued),
          emigr %>% select(!value)) %>% 
  mutate(`NET IMMIGR`=new_visa-new_exp) %>%
  pivot_longer(!c(nationality,year)) %>% filter(year<2020) %>%
ggplot(aes(x=year,y=ifelse(grepl("exp",name),-value,value),color=name)) + geom_line() + geom_point(shape=21) +
  facet_wrap(~nationality,scales = "free_y") + 
  geom_hline(yintercept = 0,linewidth=2/3,color="grey") + 
  scale_color_manual(values = c("black","darkgreen","red")) +
  ylab("migration") + theme_bw()

# the problem with this is that expiry of visas starts in 2004, so in that year there are very few exprs, 
# but this reflects the start of data recording, there were (most probably) more visas expiring that year
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# input files for IBM
# IBM_url <- "https://github.com/tmp-org-tb/TB-IBM/blob/main/DataFiles/"
immigr_filenames <- c("JointAgeSexDistr_3v6c_ForIBM.txt", "EmmSurvModelParams_3v6c_Const.txt")
l_imm_data <- list()
for (k_imm_file in 1:length(immigr_filenames)) {
url_spec <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",immigr_filenames[k_imm_file])
# Make the GET request to download the file
response <- GET(url=url_spec, add_headers(Authorization = paste("Bearer", Sys.getenv("GITHUB_PAT"))))
writeBin(content(response, "raw"), "datafile.txt")
tab_temp <- read.delim("datafile.txt",nrows=25,header=F,sep="\n",blank.lines.skip=F)
header_rows <- which(unlist(lapply(1:nrow(tab_temp), function(x) grepl("Data:",tab_temp[x,]))))
n_last_line <- length(readLines("datafile.txt"))-header_rows-2
l_imm_data[[k_imm_file]] <- read_tsv("datafile.txt", skip=header_rows,n_max = n_last_line)
unlink("datafile.txt")
if (k_imm_file==length(immigr_filenames)) {names(l_imm_data) <- gsub(".txt","",immigr_filenames)}
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# excel files from ONS website on foreign-born popul 2000 to 2021

ons_urls <- c("populationoftheunitedkingdombycountryofbirthandnationalityunderlyingdatasheets", #  (indiv country data)
"populationoftheunitedkingdombycountryofbirthandnationality")

for (k_ons in 1:length(ons_urls)) {

xls_links <- gsub("^.*<a\ href=\\s*|\\s*\ class.*$", "", 
  (read.delim(paste0("data/demogr_migration_data/ONS_migration_tables/",ons_urls[k_ons],".html"),sep="\n",header=F) %>%
  filter(grepl(".xls",V1) & grepl("<a href",V1)))$V1 )
# save all of them
for (url_val in 1:length(xls_links)) {
if (grepl("underlyingdatasheets",ons_urls[k_ons])) {
  ons_filename <- gsub("^.*underlyingdatasheets/\\s*|\\s*/underlyingdatasheets.*$", "", xls_links[url_val]) } else {
  ons_filename <- gsub("^.*birthandnationality/\\s*|\\s*/populationbycountryofbirth.*$", "", xls_links[url_val])
  }
  test_file_exist <- paste0("data/demogr_migration_data/ONS_migration_tables/",ons_urls[k_ons],"/",ons_filename,".xls")
# download
  if (!file.exists(test_file_exist)) {
    download.file(url=xls_links[url_val], destfile=test_file_exist)
    message(xls_links[url_val]) }
  }
}

