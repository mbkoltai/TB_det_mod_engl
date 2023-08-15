# library(curl)
library(httr)

# FROM COMMAND LINE
# curl -H 'Authorization: token INSERTACCESSTOKENHERE' -H 'Accept: application/vnd.github.v3.raw' -O 
# -L https://api.github.com/repos/owner/repo/contents/path
# the main path :
# https://github.com/tmp-org-tb/TB-IBM/blob/main/DataFiles/EmmRates_2011-2060_L_6c.txt
# RAW path: 
# raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/EmmRates_2011-2060_L_6c.txt
# this WORKS (replace PAT with token)
# curl -s https://MY_PAT@raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/EmmRates_2011-2060_L_6c.txt


# pull from my own repo
# curl -s https://MY_PAT@raw.githubusercontent.com/mbkoltai/RSV-resurgence-model/master/repo_data/SARI_watch_all_hosp.csv
  
# this is WRONG: raw.githubusercontent.com/mbkoltai/RSV-resurgence-model/blob/master/repo_data/SARI_watch_all_hosp.csv !!!!
# 'blob' has to be removed
# this is GOOD:
# raw.githubusercontent.com/mbkoltai/RSV-resurgence-model/master/repo_data/SARI_watch_all_hosp.csv

# from R
url <- "https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/EmmRates_2011-2060_L_6c.txt"

# Replace "MY_PAT" with your actual Personal Access Token
# access_token <- "MY_PAT"

# Set up the authentication header with your PAT
auth_header <- paste("Bearer", "bdb9e5bc993a393f50e7d2d93923d991a1cbacb0")

# Make the GET request to download the file
response <- GET(url="https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/EmmRates_2011-2060_L_6c.txt",
                add_headers(Authorization = paste("Bearer", my_PAT)))
writeBin(content(response, "raw"), "datafile.txt")
data <- read_tsv("datafile.txt", skip = 26)
# 
# file_content <- read.table(text = content(response, "text"), header = TRUE, sep = "\n",skip = 18)
