### libraries --------------
l_packs <- list()
l_packs$packages <- c("tidyverse", "zoo", "deSolve", "nleqslv", "rootSolve", "matlib", "Matrix", "limSolve",
              "lhs", "socialmixr", "httr", "tictoc", "wpp2019", "tmvtnorm", "MASS")

# Check and install missing packages
l_packs$installed <- l_packs$packages %in% installed.packages()[, "Package"]
if (any(!l_packs$installed)) {
  install.packages(l_packs$packages[!l_packs$installed])
}

# Load the packages
lapply(l_packs$packages, library, character.only = TRUE)
rm(l_packs)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Function to parse named arguments
# parse_args <- function(args) {
#   parsed_args <- list()
#   for (arg in args) {
#     key_value <- strsplit(arg, "=")[[1]]
#     if (length(key_value) == 2) {
#       parsed_args[[key_value[1]]] <- key_value[2]
#     }
#   }
#   return(parsed_args)
# }

parse_args <- function(args) {
  # Split each argument at '=' and create a named list
  arg_list <- strsplit(args, "=")
  arg_names <- sapply(arg_list, `[`, 1)  # Get argument names
  arg_vals <- sapply(arg_list, `[`, 2)   # Get argument values
  
  # Convert the values to numeric where possible, keeping names intact
  numeric_args <- setNames(as.numeric(arg_vals), arg_names)
  
  return(numeric_args)
}

### get size of objects larger than X Mb (memory) --------------
fcn_objs_mem_use <- function(min_size){
  mem_use_df=round(data.frame(unlist(sapply(ls(envir=.GlobalEnv), 
                                            function(n) object.size(get(n)), simplify = FALSE)))/1e6,1)
  colnames(mem_use_df)[1]<-"size (Mb)"
  mem_use_df[,"objs"]=rownames(mem_use_df)
  mem_use_df <- mem_use_df[order(mem_use_df$size,decreasing=T),]
  rownames(mem_use_df)<-c()
  mem_use_df[mem_use_df$size>min_size,c(2,1)]
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### multiple assignment --------------
# use as: g(a,b,c) %=% c(1,2,3)
'%=%' = function(l, r, ...) UseMethod('%=%')
# Binary Operator
'%=%.lbunch' = function(l, r, ...) {
  Envir = as.environment(-1)
  if (length(r) > length(l))
    warning("RHS has more args than LHS. Only first", length(l), "used.")
  if (length(l) > length(r))  {
    warning("LHS has more args than RHS. RHS will be repeated.")
    r <- extendToMatch(r, l)
  }
  for (II in 1:length(l)) {
    do.call('<-', list(l[[II]], r[[II]]), envir=Envir)
  }
}

extendToMatch <- function(source, destin) {
  s <- length(source)
  d <- length(destin)
  # Assume that destin is a length when it is a single number and source is not
  if(d==1 && s>1 && !is.null(as.numeric(destin)))
    d <- destin
  dif <- d - s
  if (dif > 0) {
    source <- rep(source, ceiling(d/s))[1:d]
  }
  return (source)
}
# Grouping the left hand side
g = function(...) {
  List = as.list(substitute(list(...)))[-1L]
  class(List) = 'lbunch'
  return(List)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### for plots with factors as x-axis, show every nth tick --------------
show_every_nth <- function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }
# for graphs with factors x-axis
# every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
###  standard plotting settings --------------
standard_theme <- theme(plot.title=element_text(hjust=0.5,size=16),
                        axis.text.x=element_text(size=13,angle=90,vjust=1/2),
                        axis.text.y=element_text(size=13),
                        axis.title.x=element_text(size=15),axis.title.y=element_text(size=15),
                        strip.text = element_text(size=17),
                        text=element_text(family="Calibri"),
                        legend.text=element_text(size=12))
# panel.grid=element_line(linetype="dashed",colour="black",size=0.1),
# every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
###  download file from private github repo  --------------
# gh_account <- 'your_account_here'

# This function accepts two arguments — the name of the repo
# and the path to the file of interest from the main
# directory (including the filename)
fetchGHdata <- function(repo, path,gh_account) {
  # First you have to authenticate.
  # Store a personal access token in .Renviron
  # See 
  # https://blog.exploratory.io/extract-data-from-private-github-repository-with-rest-api-db804fa43d84
  auth <- authenticate(Sys.getenv("GITHUB_PAT"), "")
  
  # Seperate the filename from the directory
  match <- regexpr("^(.*[\\/])", path)
  if (match[1] > 0) {
    dir <- path %>% substring(match[1], attr(match, "match.length"))
    file <- path %>% substring(attr(match, "match.length") + 1, nchar(path))
  } else {
    dir <- ""
    file <- path
  }
  
  # To handle files larger than 1MB, use this trick:
  # https://medium.com/@caludio/how-to-download-large-files-from-github-4863a2dbba3b
  get_input <- paste("https://api.github.com/repos", gh_account, repo, "contents", dir, sep="/")
  req_meta <- content(       GET( get_input, auth ) )
  
  print(get_input)
  
  entry <- req_meta %>% list.filter(name == file)
  sha <- entry[1][[1]]$sha
  # Grab contents, using sha as a reference
  req_blob <- GET(
    paste("https://api.github.com/repos", gh_account, repo, "git/blobs", sha, sep="/"), 
    auth
  )
  
  # Need to decode the contents, which are returned in base64
  d <- content(req_blob)$content %>% base64_dec() %>% rawToChar()
  
  return(d)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### get size of objects larger than X Mb (memory) --------------
fcn_objs_mem_use <- function(min_size){
  mem_use_df=round(data.frame(unlist(sapply(ls(envir=.GlobalEnv), 
                      function(n) object.size(get(n)), simplify = FALSE)))/1e6,1)
  colnames(mem_use_df)[1]<-"size (Mb)"
  mem_use_df[,"objs"]=rownames(mem_use_df)
  mem_use_df <- mem_use_df[order(mem_use_df$size,decreasing=T),]
  rownames(mem_use_df)<-c()
  mem_use_df[mem_use_df$size>min_size,c(2,1)]
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### aggregate ONS data --------------

fcn_ons_census_agegr_ethn <- function(ons_custom_data,extra_cols,sel_ethn_grps_ins_code) {
  
eth_name_col <- colnames(ons_custom_data)[grepl("Ethnic",colnames(ons_custom_data)) & 
         !grepl("Code",colnames(ons_custom_data))] # `Ethnic group (20 categories)`
cob_colname <- colnames(ons_custom_data)[grepl("of birth",colnames(ons_custom_data)) & 
                           !grepl("Code",colnames(ons_custom_data))]
agegrps_colname <- colnames(ons_custom_data)[grepl("Age",colnames(ons_custom_data)) & 
                                           !grepl("Code",colnames(ons_custom_data))]
agegrps_code_colname <- colnames(ons_custom_data)[grepl("Age",colnames(ons_custom_data)) & 
                                               grepl("Code",colnames(ons_custom_data))]

orig_age_grps <- unlist(array(unique(ons_custom_data %>% select(!!sym(agegrps_colname)))))
ons2021_age_groups <- gsub( paste0(gsub(
                  pattern="\\D",replacement="", orig_age_grps[1])," and under"),
                            paste0("0-",gsub(pattern = "\\D",replacement = "", orig_age_grps[1])),
                              gsub(" to ","-",
                                  gsub(" years","",
                                     gsub(" years and over","+",
                                        gsub("Aged ","", orig_age_grps ) ) ) ) )

ons_custom_data %>%
  filter(grepl(paste0(sel_ethn_grps_ins_code,collapse="|"),!!sym(eth_name_col)) & 
           !(!!sym(cob_colname) %in% "Does not apply")) %>%
  mutate(ROB=ifelse(grepl("in the UK",!!sym(cob_colname)), "UK-born","foreign-born"),
         agegroup=factor(ons2021_age_groups[!!sym(agegrps_code_colname)],
                         levels=ons2021_age_groups)) %>% 
  rowwise() %>% 
  mutate(ethnicity=sel_ethn_grps_ins_code[unlist(lapply(sel_ethn_grps_ins_code, 
                                                        grepl, !!sym(eth_name_col)))],
         Ethnicity=case_when(grepl("White",ethnicity) ~ "White",
                             grepl("Bangl",ethnicity) ~ "Bangladesh",
                             grepl("Indian",ethnicity) ~ "India",
                             grepl("Chinese",ethnicity) ~ "China",
                             grepl("Pakistani",ethnicity) ~ "Pakistan",
                             grepl("Africa",ethnicity) ~ "Sub-Saharan-Africa",
                             .default = ethnicity ) ) %>% 
  group_by(Ethnicity,ROB,agegroup,!!sym(eth_name_col),!!sym(extra_cols)) %>% 
  summarise(Observation=sum(Observation)) %>%
  group_by(Ethnicity,ROB) %>% mutate(perc_pop=Observation/sum(Observation))

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### IBM input files --------------
url_list <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
                   c("starting_pop_2011_L_6c.txt",
                     "births_2011-2060_L_6c.txt",
                     "mort_2011-2060_L_6c_Ext.txt",
                     "EmmSurvModelParams_3v6c_ForIBM.txt",
                     "JointAgeSexDistr_3v6c_ForIBM.txt",
                     "ImmediateSettlement_6c_forIBM.txt",
                     "immigs_2011-2060_L_6c.txt",
                     "EmmRates_2011-2060_L_6c.txt"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### check if data file exists, if not, download --------------

fcn_readin_or_downloadgithub <- function(folder_path,filename,url_path) {
full_path <- paste0(folder_path,filename)
  if (!file.exists(full_path)) {
  message("File doesnt exist, downloading...")
  response <- GET(url=url_path, 
                  add_headers(Authorization=paste("Bearer", Sys.getenv("GITHUB_PAT"))))
  writeBin(content(response, "raw"), "datafile.txt")
  # Read the entire TSV file as lines + Find the row number containing "Data:"
  all_lines <- read_lines("datafile.txt"); data_row <- grep("Data:", all_lines)
  out_df <- read_tsv("datafile.txt", skip = data_row)
  out_df <- out_df[-nrow(out_df),]
  file.remove("datafile.txt")
  # write
  write_csv(out_df,full_path)
} else {
  message("File exists, reading in...")
  out_df <- read_csv(full_path,show_col_types = F)
  message("loaded IBM input file")
}
out_df
}

### check if data file exists, if not, download --------------

fcn_immigr_age_distrib <- function(source_name,urllist,folderpath,plot_flag,ons_dataframe) {

JointAgeSexDistr_3v6c_ForIBM <- fcn_readin_or_downloadgithub(
  url_path=urllist[grepl(source_name,urllist)],
  folder_path=folderpath,
  filename=paste0(source_name,".csv"))

# probabilities to be understood *within* visa categories (they sum to 1)
if (plot_flag){
  JointAgeSexDistr_3v6c_ForIBM %>% 
    group_by(Country,Visa,AgeGroupIndex) %>%
    summarise(value=sum(Values)) %>%
    mutate(agegrp=factor(
      paste0((0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5,"-",
            (0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5+4)[AgeGroupIndex+1],
            levels=paste0((0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5,"-",
            (0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5+4))) %>%
ggplot(aes(x=agegrp,y=value)) + 
    geom_bar(stat="identity") + facet_grid(Visa~Country,scales="free") +
    xlab("") + ylab("proportion of popul") + 
    scale_y_continuous(expand=expansion(mult=c(0,0.04))) +
    standard_theme + theme_bw() + theme(axis.text.x=element_text(angle=90))
}

# aggregate into our age groups
JointAgeSexDistr <- JointAgeSexDistr_3v6c_ForIBM %>% 
  group_by(Country,Visa,AgeGroupIndex) %>%
  summarise(value=sum(Values)) %>% 
  mutate(agegrp_orig=paste0((0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5,"-",
    (0:max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex))*5+4)[AgeGroupIndex+1],
         agegroup=unique(ons_dataframe$agegroup)[as.numeric(
           cut(AgeGroupIndex,breaks=c(0,2,seq.int(4,14,by=2),
    max(JointAgeSexDistr_3v6c_ForIBM$AgeGroupIndex)),include.lowest=T))]) %>%
  group_by(Country,Visa,agegroup) %>% summarise(value=sum(value))

# add age columns
immigr_flows_agedistrib <- left_join(
  JointAgeSexDistr %>% rename(age_share=value), # filter(Country %in% selected_group) %>% 
  EmmSurvModelParams_3v6c_ForIBM %>% 
    # filter(Country %in% selected_group) %>%
    group_by(Country,EntryYear,Visa) %>% 
    mutate(Value=ifelse(Value==(-1),NA,Value),bad_fit=any(is.na(Value))) %>%
    group_by(Country,EntryYear,Visa) %>% 
    summarise(p=Value[ParamIndex==0],I0=Value[ParamIndex==3],
              longterm_imm=p*I0,shortterm_imm=(1-p)*I0) %>% # select(!I0) %>%
    bind_cols(setNames(rep(list(0),n_age), unique(ons_dataframe$agegroup) ) )  %>% 
    pivot_longer(cols = !!unique(ons_dataframe$agegroup),names_to="agegroup") %>% 
    select(!value) ) %>%
  mutate(longterm_imm=age_share*longterm_imm,shortterm_imm=age_share*shortterm_imm)

immigr_flows_agedistrib
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# funcn create reciprocal matrix  --------------
fun_recipr_contmatr <- function(C_m_full,age_group_sizes){
  
  all_perms <- as.matrix(expand.grid(1:nrow(C_m_full), 1:nrow(C_m_full))) 
  # permutations(n=nrow(C_m_full),r=2,repeats.allowed=T)
  N_tot=sum(age_group_sizes)
  C_m_full_symm=matrix(0,nrow=nrow(C_m_full),ncol=nrow(C_m_full))
  
  for (k in 1:nrow(all_perms)) { 
    i=all_perms[k,1]; j=all_perms[k,2]
    C_m_full_symm[i,j] = (C_m_full[i,j] + 
                            C_m_full[j,i]*(age_group_sizes[j]/age_group_sizes[i]))/2
  }
  colnames(C_m_full_symm)=colnames(C_m_full); rownames(C_m_full_symm)=rownames(C_m_full) 
  C_m_full_symm
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# function to reshape vector of state variables into dataframe demogr x agegroups  --------------
fcn_reshape_vect_age_demogr_df <- function(agegrp_vect,N_age,N_subgrp,input_vector) {

  data.frame(agegroup=agegrp_vect, 
           t(round(do.call(rbind, lapply(lapply((1:N_subgrp)-1, 
            function(x) x*N_age+1:N_age), 
              function(n_r) rowSums(matrix(input_vector,nrow=N_age*N_subgrp)[n_r,]) )))) ) %>% 
  rename(`UK-born`=X1,nonukborn_LT=X2,nonukborn_ST=X3)
}
