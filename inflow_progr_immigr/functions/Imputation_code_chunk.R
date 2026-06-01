

# Separate the cob = "" from main. 
data_new_blank_cob <- data_new_raw_clean %>%
  filter(cob=="") 

data_new_good_cob <- data_new_raw_clean %>%
  filter(cob!="")

# Need to supply correct ethgrp with the new cobs, so create map of cob -> ethgrp distr. 
cob_eth_map <- data_new_good_cob %>%
  group_by(cob, ethgrp) %>% 
  summarise(Total = n()) %>%
  filter(!is.na(ethgrp))  # get rid of dud eths. 


# blank cob into ukborn = NA or not. 
data_new_cob_blank_UK_NA <- data_new_blank_cob %>%
  filter(is.na(ukborn_YN))

# Here, ukborn_YN should be zero. 
data_new_cob_blank_UK_0 <- data_new_blank_cob %>%
  filter(!is.na(ukborn_YN))

# Calculate distribution among countries with good cob. 
cob_distr <- data_new_good_cob %>%
  group_by(cob) %>%
  summarise(Total = n())

# Generate new cobs for the cob_blank uk-born NA set...
n_uk_born_NA <- nrow(data_new_cob_blank_UK_NA)
new_cob4uk_born_NA <- rmultinom(1, n_uk_born_NA, cob_distr$Total) 

# cobs for each of the records. 
new_cob_by_index <- rep(cob_distr$cob, times = new_cob4uk_born_NA[,1])

# randomised (not really necessary)
new_cobs_by_index <- new_cob_by_index[order(runif(n_uk_born_NA))]

# Replace the blanks. 
data_new_cob_blank_UK_NA$cob <- new_cobs_by_index
#~~~~~~~~~~~~~~~~~~~~~~~~

# Generate new cobs for the cob_blank uk-born 0 set...
cob_distr_no_uk <- cob_distr %>% 
  filter(cob!="united kingdom")

# Generate new cobs for the cob_blank uk-born 0 set...
n_uk_born_0 <- nrow(data_new_cob_blank_UK_0)
new_cob4uk_born_0 <- rmultinom(1, n_uk_born_0, cob_distr_no_uk$Total) 

# cobs for each of the records. 
new_cob_by_index <- rep(cob_distr_no_uk$cob, times = new_cob4uk_born_0[,1])

# randomised (not really necessary)
new_cobs_by_index <- new_cob_by_index[order(runif(n_uk_born_0))]

# Replace the blanks. 
data_new_cob_blank_UK_0$cob <- new_cobs_by_index
#~~~~~~~~~~~~~~~~~~~~~~~

# Recombine... 
data_new_clean_good_cob <- bind_rows(data_new_good_cob, data_new_cob_blank_UK_NA, 
  data_new_cob_blank_UK_0)

#xx <- unique(data_new_cob_blank_UK_0$cob)

# Generate clean ukborn_YN
data_new_clean_good_cob <- data_new_clean_good_cob %>%
  mutate(ukborn_YN = ifelse(cob=="united kingdom", 1, 0)) # Fix the ukborn field with the corrected cob values. 

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Impute missing ethgroups from cob values ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ 
# How many dud ethgrps do we have? 
n_bad_eths <- data_new_clean_good_cob %>%
  group_by(ethgrp) %>% 
  summarise(Total = n())

# Separate NA ethgrps from the rest. 
data_new_eth_good <- data_new_clean_good_cob %>%
  filter(!is.na(ethgrp))

data_new_eth_NA <- data_new_clean_good_cob %>%
  filter(is.na(ethgrp))

# Impute from the distribution of eths for each cob in the subset that need them. 
#i <- 15
for(i in 1:nrow(data_new_eth_NA)) 
{
  current_cob <- data_new_eth_NA$cob[i] 
  #get distr for cob. 
  current_distr <- cob_eth_map %>%
    filter(cob==current_cob)
  
  deviate <- rmultinom(1, 1, current_distr$Total) 
  index <- which(deviate > 0.9)
  
  # Set ethgrp to generated value.
  data_new_eth_NA$ethgrp[i] <- current_distr$ethgrp[index]
}

# Recombine... 
data_new_clean_eth_cob <- bind_rows(data_new_eth_good, data_new_eth_NA)

# Refresh the ethgroup text column. 
data_new_clean_eth_cob <- data_new_clean_eth_cob %>%
  mutate(ethgrp2 = index2ethnicity_2[ethgrp])


# Impute missing TSE values from distributions within age groups from the non-missing data. 

# There are 2 records with TSE < 0. 
# Assign entry year to notification year and TSE to 0. 
indices <- which(data_new_clean_eth_cob$TSE < 0)
for (ii in indices) 
{
  data_new_clean_eth_cob$ukentryyear[ii] <- year(data_new_clean_eth_cob$notificationdate[ii])
  data_new_clean_eth_cob$TSE[ii] <- 0
  data_new_clean_eth_cob$timesinceentry[ii] <- 0 # we don't use this, but set it anyway...
}

check_TSE <- data_new_clean_eth_cob[indices,]

# ---- check-ages ---- 
check_age <- data_new_clean_eth_cob %>%
  group_by(age) %>%
  summarise(Total = n())

ggplot(check_age) + 
  geom_line(aes(x = age, y = Total))

no_age_subset <- data_new_clean_eth_cob %>%
  filter(is.na(age))

# ---- Impute-missing-TSE-values ---- 

# We only need to impute TSEs for records that are non-uk-born and have an NA TSE field. 
# Split into TSE and non-TSE, age and no age. 

# uk-born set to join to the imputed non-uk-born set at the end. 
dncec_uk <- data_new_clean_eth_cob %>%
  filter(ukborn_YN==1)

# both TSE and age are good. 
dncec_nonuk_TSE_age <- data_new_clean_eth_cob %>%
  filter(!is.na(TSE), !is.na(age), ukborn_YN==0)

# both SE and age are NA. 
dncec_nonuk_TSE_NA_age_NA <- data_new_clean_eth_cob %>%
  filter(is.na(TSE), is.na(age), ukborn_YN==0)

# age good, TSE bad.
dncec_nonuk_TSE_NA_age <- data_new_clean_eth_cob %>%
  filter(is.na(TSE), !is.na(age), ukborn_YN==0)

# age bad, TSE good.
dncec_nonuk_TSE_age_NA <- data_new_clean_eth_cob %>%
  filter(!is.na(TSE), is.na(age), ukborn_YN==0)

# Let's create ages for those  without ages or TSEs. 

# get age distribution, P(a) from dncec_nonuk_TSE_age. 
age_distr <- dncec_nonuk_TSE_age %>%
  group_by(ethgrp2, age) %>% 
  summarise(Total = n())

# loop through the dncec_nonuk_TSE_NA_age_NA and provide ages from distr. 
#i <- 2
for(i in 1:nrow(dncec_nonuk_TSE_NA_age_NA))
{
  current_eth <- dncec_nonuk_TSE_NA_age_NA$ethgrp2[i] 
  current_distr <- age_distr %>% 
    filter(ethgrp2==current_eth) 
  
  temp <- rmultinom(1, 1, current_distr$Total)[,1] 
  index <- which(temp==1) 
  current_age <- current_distr$age[index] 
  dncec_nonuk_TSE_NA_age_NA$age[i] <- current_age
}

# Add to records with age but no TSE. 
dncec_nonuk_TSE_NA_age <- bind_rows(dncec_nonuk_TSE_NA_age, dncec_nonuk_TSE_NA_age_NA)

# bin structure. 
age_bins <- c(0,5,10,15,20,30,40,60,110)
#bin_names <- LETTERS[1:(length(age_bins)-1)]
bin_names <- paste0(age_bins[1:8],'-',(age_bins[2:9]-1))

# Because of sparcity of data for some age/ethnicity categories, bin up the ages. 
# Bin up the informative data set. 
TSE_distr_data <- dncec_nonuk_TSE_age %>% 
  mutate(bin = cut(age, breaks=age_bins, labels=bin_names, right=FALSE)) %>%
  group_by(ethgrp2, bin, TSE) %>%
  summarise(total = n())

# Bin up the NA TSE data set. 
dncec_nonuk_TSE_NA_age <- dncec_nonuk_TSE_NA_age %>%
  mutate(bin = cut(age, breaks=age_bins, labels=bin_names, right=FALSE))


# Find a new TSE for each record that doesn't have one. 
#i <- 12
debug_index <- 0  # Count any dud TSEs we generate...
for(i in 1:nrow(dncec_nonuk_TSE_NA_age))
{
  #if(i%%10 == 0)
  #print(i)
  
  current_eth <- dncec_nonuk_TSE_NA_age$ethgrp2[i] 
  current_bin <- dncec_nonuk_TSE_NA_age$bin[i]
  current_caserep_yr <- year(dncec_nonuk_TSE_NA_age$notificationdate[i])
  current_age <- dncec_nonuk_TSE_NA_age$age[i]
  
  # retrieve distribution. 
  current_distr <- TSE_distr_data %>%
    filter(ethgrp2==current_eth, bin==current_bin)
  
  # if the distribution has no entries, replace with a flat one. 
  if(nrow(current_distr)==0)
  {
    current_distr <- data.frame(
      TSE = 0:current_age, 
      total = rep(1.0, (current_age+1))
    )
  }
  
  # Get a realization. 
  # Crudeness of binning means we can get impossible TSEs. 
  current_TSE <- -1
  while((current_TSE < 0) | (current_TSE > current_age)){ # check the TSE value is sensible.
    temp <- rmultinom(1, 1, current_distr$total)[,1]
    TSE_index <- which(temp==1)
    current_TSE <- current_distr$TSE[TSE_index]
    debug_index <- debug_index + 1  # Count the number of attempts to see how crap this is. 
  }
  
  dncec_nonuk_TSE_NA_age$TSE[i] <- current_TSE
}

# How many retries?
nrow(dncec_nonuk_TSE_NA_age)
debug_index

# Remove the bin column from the imputeddncec_nonuk_TSE_NA_age. 
dncec_nonuk_TSE_NA_age <- dncec_nonuk_TSE_NA_age %>%
  select(!bin)


# Now deal with records that have a TSE but no age, dncec_nonuk_TSE_age_NA. 

# Bin up TSE categories in the informative data set. 
age_distr_data <- dncec_nonuk_TSE_age %>% 
  mutate(TSE_bin = cut(TSE, breaks=age_bins, labels=bin_names, right=FALSE)) %>%
  group_by(ethgrp2, TSE_bin, age) %>%
  summarise(total = n())

# Bin up the TSE in the TSE age NA data set.
dncec_nonuk_TSE_age_NA <- dncec_nonuk_TSE_age_NA %>%
  mutate(TSE_bin = cut(TSE, breaks=age_bins, labels=bin_names, right=FALSE))


# Loop through the records and choose an age for each. 
debug_index <- 0
#i <- 5
for(i in 1:nrow(dncec_nonuk_TSE_age_NA))
{
  current_eth <- dncec_nonuk_TSE_age_NA$ethgrp2[i]
  current_TSE_bin <- dncec_nonuk_TSE_age_NA$TSE_bin[i]
  current_TSE <- dncec_nonuk_TSE_age_NA$TSE[i]
  
  # retrieve distribution. 
  current_distr <- age_distr_data %>%
    filter(ethgrp2==current_eth, TSE_bin==current_TSE_bin)

  if(nrow(current_distr)==0)
  {
    print(paste0("zero-length distr: ",i))
  }
  
  # Get age realisation... 
  current_age <- -1
  while(current_age < current_TSE)
  {
    temp <- rmultinom(1, 1, current_distr$total)[,1]
    age_index <- which(temp==1)
    current_age <- current_distr$age[age_index]
    debug_index <- debug_index + 1
  }
  
  dncec_nonuk_TSE_age_NA$age[i] <- current_age
}

# remove the bin column. 
dncec_nonuk_TSE_age_NA <- dncec_nonuk_TSE_age_NA %>%
  select(!TSE_bin)

# row bind the separate subsets: dncec_uk, dncec_nonuk_TSE_age, dncec_nonuk_TSE_NA_age, 
# dncec_nonuk_TSE_age_NA. 
dncec_total <- bind_rows(dncec_uk, dncec_nonuk_TSE_age, dncec_nonuk_TSE_NA_age, dncec_nonuk_TSE_age_NA)

# Refresh ukentryyear for non-uk-born. 
dncec_total <- dncec_total %>% 
  mutate(ukentryyear = ifelse(ukborn_YN==0, year(notificationdate) - TSE, ukentryyear))

# Don't want to output all the columns as they are...
out_data <- dncec_total %>%
  rename(pulm = pulm_YN) %>%
  select(anonid, notificationdate, sex_MF, age, country, cob, ukborn_YN, 
         ukentryyear, timesinceentry, TSE, pulm, extrapulm, ethgrp, ethgrp2)

# Output the cleaned imputed data into a tabbed file. 
out_file_name <- "ETS_2000_2023_clean_imputed.txt"
max_year <- year(max(out_data$notificationdate))
min_year <- year(min(out_data$notificationdate))

pre_amble <- paste0(
  "# ETS case data reported between ", min_year, " and", max_year, "from file: ", file_name, "\n",
  "# Format: tab-delimited. Original data: stata format.\n", 
  "# Generated by R script, New_dataset_processing.R.\n", 
  "# Missing fields imputed from backgroundistributions: cob, ukborn_YN, ethnic group, age and TSE (for non-uk-born).\n", 
  "# Only a selection of fields in the original are retained.\n",
  "# pulm indicates pulmonary infection (independent of extrapulmonary) and extrapulm indicates extrapulmonary \n", 
  "# infection (independent of pulmonary).\n"
)

cat(pre_amble, file = out_file_name) 
write_delim(out_data, file = out_file_name, append = TRUE, delim = "\t", 
            col_names = TRUE)
