# libraries
### libraries --------------
l_packs <- list()
l_packs$packages <- c("tidyverse", "zoo", "tools",
                      "deSolve", "nleqslv", "rootSolve",
                      "matlib", "Matrix", "limSolve",
                      "coda",
                      "lhs", "socialmixr", "httr", "tictoc", "wpp2019", "tmvtnorm", "MASS")

# Check and install missing packages
l_packs$installed <- l_packs$packages %in% installed.packages()[, "Package"]
if (any(!l_packs$installed)) {
  install.packages(l_packs$packages[!l_packs$installed])
}

# Load the packages
lapply(l_packs$packages, library, character.only = TRUE)
rm(l_packs)

# package conflicts
conflicted::conflict_prefer("select", "dplyr")
conflicted::conflict_prefer("filter", "dplyr")
conflicted::conflict_prefer("lag", "dplyr")

if (!exists("parse_args")) { 
  parse_args <- function(args) {
  # Split each argument at '=' and create a named list
  arg_list <- strsplit(args, "=")
  arg_names <- sapply(arg_list, `[`, 1)  # Get argument names
  arg_vals <- sapply(arg_list, `[`, 2)   # Get argument values
  
  # Convert the values to numeric where possible, keeping names intact
  numeric_args <- setNames(as.numeric(arg_vals), arg_names)
  
  return(numeric_args)
}
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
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
### IBM input files --------------
# url_list <- paste0("https://raw.githubusercontent.com/tmp-org-tb/TB-IBM/main/DataFiles/",
#                    c("starting_pop_2011_L_6c.txt",
#                      "births_2011-2060_L_6c.txt",
#                      "mort_2011-2060_L_6c_Ext.txt",
#                      "EmmSurvModelParams_3v6c_ForIBM.txt",
#                      "JointAgeSexDistr_3v6c_ForIBM.txt",
#                      "ImmediateSettlement_6c_forIBM.txt",
#                      "immigs_2011-2060_L_6c.txt",
#                      "EmmRates_2011-2060_L_6c.txt"))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### check if data file exists, if not, download --------------

fcn_readin_or_downloadgithub <- function(folder_path,
                                    filename,
                                    url_path) {
  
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### check if data file exists, if not, download --------------

fcn_immigr_age_distrib <- function(source_name,urllist,
                      folderpath,plot_flag,ons_dataframe) {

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
fun_recipr_contmatr <- function(C_m_full,
                                age_group_sizes){
  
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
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
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### for plots with factors as x-axis, show every nth tick --------------
show_every_nth <- function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
###  standard plotting settings --------------
# if (is.null(joint_CoB_UK_params$standard_theme)) {
#   
# joint_CoB_UK_params$standard_theme <- theme( # for publ plots
#                         plot.title=element_text(hjust=0.5,size=22),
#                         axis.text.x=element_text(size=15,angle=90,vjust=1/2),
#                         axis.text.y=element_text(size=15),
#                         axis.title.x=element_text(size=20),
#                         axis.title.y=element_text(size=20),
#                         strip.text=element_text(size=22),
#                         legend.text=element_text(size=20),
#                         legend.title=element_text(size=22),
#                         text=element_text(family="sans"))
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###



### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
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
assign_multi_var <- function(...) {
  List = as.list(substitute(list(...)))[-1L]
  class(List) = 'lbunch'
  return(List)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# joint_CoB_UK_params
# joint_CoB_UK_params$age_rep_struct=c(6,4,4,4,4,4,4,6)
# joint_CoB_UK_params$exp_series=rep(0,71)
# t_emigr_data_start=29

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### scale vector by nth element --------------------

fcn_scale_vector_nth_elem <- function(x,n) { x/x[n] }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### span an array --------------------

fcn_seq_range <- function(x,n_s=1) {seq(x[1], x[2],by=n_s)}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# split a matrix into equal (size) parts along vertic axis and store as list ---------
# option: stack them with rbind OR sum them

fcn_split_matrix_vert <- function(mat,
                                n_split,
                                stack=F,
                                reduce_sum=F) {
  l_out <- lapply(1:n_split, 
    function(x) mat[,fcn_seq_range(c(x-1,x)*(ncol(mat)/n_split)+c(1,0))] )
  if (stack) {
    l_out <- do.call(rbind,l_out)
  }
  if (reduce_sum) {
    l_out <- Reduce(l_out,f='+')
  }
  l_out
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# Function to convert matrix to long format dataframe

fcn_matrix_to_df <- function(mat) {
  # Create all combinations of row and column indices
  row_indices <- rep(1:nrow(mat), ncol(mat))
  col_indices <- rep(1:ncol(mat), each = nrow(mat))
  
  # Create dataframe
  df <- data.frame(
    row = row_indices,
    col = col_indices,
    value = as.vector(mat)
  )
  
  return(df)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### take matrix, make first n rows increase linearly from 0 to value in (n+1)th row -------
# (this is not appending rows, but rather rewriting the first (n-1) rows)

fcn_linear_interp_matrix <- function(mat, n, type="zero") {
  
  result <- mat
  target_values <- mat[n+1,]
  # Get the nth+1 row (target values)
  if (grepl("grad",type)) {
  # Create a matrix to hold the interpolated rows
  result[1:n, ] <- sapply(seq_along(target_values), function(col) {
    seq(0, target_values[col], length.out = n) # Linearly spaced values for each column
  }) }
  
  # set to zero
  if (grepl("zero",type)) {   result[1:(n-1),] <- 0  }
  # set to same as first available value
  if (grepl("same",type)) { 
    result[1:(n-1),] <- mat[n,]
    }
    
  return(result)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# append years 1950-1974 to inflow matrices

fcn_append_pre1975yrs_to_m_inflow_total_volumes <- function(
    cntr_spec_par, 
    joint_pars,
    assumed_imm_flow=NA) {
  
  if (!is.list(assumed_imm_flow)) { assumed_imm_flow <- joint_pars$assumed_imm_flow }
  
if ( (!identical(lapply(cntr_spec_par, `[[`, "assumed_imm_flow"),
      assumed_imm_flow)) | 
    any(unlist(lapply(lapply(cntr_spec_par, `[[`, "m_inflow_total_volumes"), nrow)) < 
        with(joint_pars,sim_end_yr-imm_flow_sim_start_yr)+1)
  ) {
  
for (cntr_name in names(cntr_spec_par) ) {
  
  mat_inflow <- cntr_spec_par[[cntr_name]]$m_inflow_total_volumes
  if (nrow(mat_inflow) == with(joint_pars,sim_end_yr-imm_flow_sim_start_yr+1)) {
    print(paste0("inflow matrix already has years 1950-1974 imputed ", 
                "but trend not consistent with global settings"))
    # mat_inflow <- mat_inflow[-(1:with(joint_pars,imm_data_start_year-imm_flow_sim_start_yr)),]
  } else {
    
    if (nrow(mat_inflow) == with(joint_pars,sim_end_yr-imm_data_start_year+1)) {
            mat_inflow <- rbind( matrix(NA,
                           nrow=with(joint_pars,imm_data_start_year-imm_flow_sim_start_yr),
                           ncol=ncol(mat_inflow)),
                           mat_inflow)} else { 
                             print("number of rows incorrect, check")  }
      }
  
  print("appending years 1950-1974")
   cntr_spec_par[[cntr_name]]$m_inflow_total_volumes <- fcn_linear_interp_matrix(
      mat=mat_inflow,
      n=with(joint_pars,imm_data_start_year-imm_flow_sim_start_yr+1),
      type=assumed_imm_flow[[cntr_name]] )
   # name
    cntr_spec_par[[cntr_name]]$assumed_imm_flow <- assumed_imm_flow[[cntr_name]]
}

} else {
  print("inflow matrix already has years 1950-1974 imputed, consistent with global setting")
}
  
  cntr_spec_par
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# add extra columns and rows to contact matrix  -----------

fcn_add_extra_cols_cont_matr <- function(cont_matr,n_add) {
# create extra columns (scale, because contactee group is getting smaller)
repl_cols <- replicate(n_add+1,cont_matr[,ncol(cont_matr)+c(1-n_add,0)]/(n_add+1),simplify=F)
# add extra columns (also replacing last col)
dupl_col <- cbind(cont_matr[,-(ncol(cont_matr)+c(1-n_add,0))], do.call(cbind, repl_cols ) )
# create extra rows (no need to scale bc we're splitting the *contactor* group... 
# we'll assume contacts are the same)
repl_rows <- replicate(n_add,dupl_col[(nrow(cont_matr)-1):nrow(cont_matr),],simplify=F)
out_matr <- rbind(dupl_col,do.call(rbind,repl_rows) )
return(out_matr)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # double the resolution of a contact matrix by duplicating and rescaling cells -----------
# 
# fcn_double_resol_cont_matrix <- function(input_matr) {
# cont_matr <- matrix(0,nrow = 2*nrow(input_matr),ncol = 2*nrow(input_matr))
# for (k_row in 1:nrow(input_matr)) {
#   for (k_col in 1:ncol(input_matr)) {
#     cont_matr[(1:2)+(k_row-1)*2,(1:2)+(k_col-1)*2] <- rep(input_matr[k_row,k_col],4)/2
#   }
# }
# return(cont_matr)
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# increase the resolution of a contact matrix by duplicating and rescaling cells -----------

fcn_incr_resol_cont_matrix <- function(input_matr,
                                      n_x=2) {
cont_matr <- matrix(0,nrow = n_x*nrow(input_matr),ncol = n_x*nrow(input_matr))
for (k_row in 1:nrow(input_matr)) {
  for (k_col in 1:ncol(input_matr)) {
    cont_matr[(1:n_x)+(k_row-1)*n_x,(1:n_x)+(k_col-1)*n_x] <- rep(input_matr[k_row,k_col],n_x^2)/n_x
  }
}
return(cont_matr)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# decrease resolutoin of contact matrix by merging cells ------------------

fcn_decr_resol_cont_matr <- function(mm, n_merge) {
# mm <- fcn_incr_resol_cont_matrix(contact_all$GBR,n_x = 5)
mm_red <- matrix(NA,nrow=nrow(mm)/n_merge,ncol=nrow(mm)/n_merge)
for (r_inds in  1:(nrow(mm)/n_merge)) {
for (col_inds in  1:(nrow(mm)/n_merge)) {  
  mm_red[r_inds,col_inds] <- mean(rowSums(mm[
    lapply(seq.default(1,nrow(mm),n_merge), function(x) c(x,x+1))[[r_inds]],
    lapply(seq.default(1,nrow(mm),n_merge), function(x) c(x,x+1))[[col_inds]]]))
}
}
mm_red
}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# input a named numeric array, print names and values as string name=val... ------------------

fcn_print_name_vals <- function(x,btwn_name_val="=",btwn_vars=", ") {
  paste0(names(x),btwn_name_val,x,collapse=btwn_vars)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# print hierarchical list as one string ------------------
# single elements as name=val, multi-element elems as list..

fcn_print_hier_list <- function(hier_list,n_signif=2) {
  
  paste0(
    unlist(lapply(names(hier_list),
                  function(x) if (length(hier_list[[x]])==1) {
                    paste0(names(hier_list[x]),"=",
                           ifelse(hier_list[[x]]<1, 
                                  signif(hier_list[[x]],n_signif),
                                  round(hier_list[[x]],n_signif) ) )
                  } else {
                    fcn_shorten_geogr_names(paste0("\n",x,": ",
                        paste0(paste0(names(hier_list[[x]]),"=",
                          ifelse(as.numeric(hier_list[[x]])<1, 
                                  as.numeric(signif(hier_list[[x]],n_signif)),
                                  round(as.numeric(hier_list[[x]]),n_signif) )
                          ),
                          collapse = ",")))
                  })), collapse=",")
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# from multi-var dataframe, create one with all pairs of variables ------------------

fcn_create_all_variable_pairs <- function(df, index_cols) {
  # Verify index columns exist
  if (!all(index_cols %in% names(df))) {
    stop("Some specified index columns don't exist in the dataframe")
  }
  
  # Get variable names (excluding index columns)
  var_names <- names(df)[!names(df) %in% index_cols]
  
  # Create all possible pairs
  result <- NULL
  for (i in 1:(length(var_names)-1)) {
    for (j in (i+1):length(var_names)) {
      temp_df <- df %>%
        select(all_of(index_cols), !!var_names[i], !!var_names[j]) %>%
        rename(
          var1 = !!var_names[i],
          var2 = !!var_names[j]
        )
      
      # Add variable names as identifiers
      temp_df$var1_name <- var_names[i]
      temp_df$var2_name <- var_names[j]
      
      result <- bind_rows(result, temp_df)
    }
  }
  
  return(result %>%
  mutate(var_pair=paste0(var1_name,"-",var2_name)) )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### aggregate ONS data --------------

fcn_ons_census_agegr_ethn <- function(ons_custom_data,
                                  extra_cols,
                                  sel_ethn_grps_ins_code) {
  
  eth_name_col <- colnames(ons_custom_data)[grepl("Ethnic",colnames(ons_custom_data)) & 
                                              !grepl("Code",colnames(ons_custom_data))] 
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

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# per capita annual mortality for foreign-born indian pop (2021)
# file_path_age_sex_pyramid <- "data/mortality/custom-filtered-2024-02-09T18 50 54Z.csv"
# folder_path_surv_rates="data/mortality/"

fcn_load_mort_rates <- function(file_path_age_sex_pyramid,
                                folder_path_surv_rates,
                                start_age=1950,
                                sel_eth) {
  
  # age-sex structure
  age_sex_pyramid <- read_csv(file_path_age_sex_pyramid) %>% 
    select(!contains("Code")) %>%
    filter(grepl(
      ifelse(grepl("Afric",sel_eth),"African: African",sel_eth),
      `Ethnic group (20 categories)`) & 
        grepl("outside",`Country of birth (UK) (3 categories)`)) %>%
    mutate(age=as.numeric(str_extract(`Age (91 categories)`, "\\d+"))+
             ifelse(grepl("under",`Age (91 categories)`),-1,0),
           sex=`Sex (2 categories)`) %>%
    group_by(age,sex) %>%
    summarise(value=unique(Observation))
  
  # survival rates (annual per capita deaths) (this is data for EW)
  survival_rates <- bind_rows(
    read_csv(paste0(folder_path_surv_rates,
                    list.files(folder_path_surv_rates,pattern="_male")), skip=6) %>%
      pivot_longer(!`Exact age (years)`) %>% mutate(sex="Male"),
    read_csv(paste0(folder_path_surv_rates,
                    list.files(folder_path_surv_rates,pattern="_female")),skip=6) %>%
      pivot_longer(!`Exact age (years)`) %>% mutate(sex="Female")) %>%
    rename(age=`Exact age (years)`,year=name) %>% 
    mutate(year=as.numeric(year)) %>%
    group_by(sex,year) %>%
    mutate(perc_change=(value-lead(value,n=1))/value) # 
  
  return(  left_join(
    survival_rates %>% 
      filter(year>=start_age & !is.na(perc_change)) %>% 
      select(!value), 
    age_sex_pyramid %>% 
      group_by(age) %>% 
      mutate(prop=value/sum(value),n=value) %>% 
      select(!value) ) %>%
      group_by(year,age) %>%
      summarise(rate_per_yr=sum(perc_change*prop),
                n=sum(n)) %>%
      filter(!is.na(rate_per_yr))     )
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# convert solution of SEIR ODE system to dataframe

if (F) {
fcn_odesol_to_df <- function(ode_sol,n_age,varname) {
# c("S","Ls","Lf","I","R")
data.frame(ode_sol) %>% 
    pivot_longer(!time) %>%
    ungroup() %>%
  mutate(vartype=varname[ceiling(as.numeric(gsub("X","",name))/n_age)],
    age=as.numeric(gsub("X","",name))-
      (ceiling(as.numeric(gsub("X","",name))/n_age)-1
      )*n_age) %>% rename(x_name=name) %>%
  relocate(value,.after=last_col()) %>%
  group_by(time,age) %>%
  mutate(pop_size_agegr=sum(value)) %>% # ,prop_pop=value/pop_size_agegr
  pivot_longer(cols=c(pop_size_agegr,value)) %>%
  mutate(vartype=ifelse(name %in% "pop_size_agegr",name,vartype)) %>%
  select(!c(x_name,name)) %>% unique() %>%
  mutate(vartype=factor(vartype,levels=c(varname,"pop_size_agegr"))) %>%
  group_by(time,age) %>% 
  mutate(prop_pop=value/value[grepl("pop_size",vartype)]) 
  }
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### create the progression vector (sigma_F/sigma_S and matrices from scalars

fcn_create_progr_vect_matr <- function(l_params,
                                      default_params) {
  
  l_params$sigma_S_vals <- with(l_params,
                                slowprogr_baseval*exp(slow_progr_expdep*(0:(default_params$n_age-1))))
  l_params$K_progr_slow <- matrix(0,nrow=default_params$n_dim,
                                  ncol=default_params$n_dim)
  l_params$K_progr_fast <- l_params$K_progr_slow
  diag(l_params$K_progr_slow) <- with(l_params,-rep(sigma_S_vals,
                                      default_params$max_t/default_params$d_age))
  diag(l_params$K_progr_fast) <- with(l_params,
                                     -rep(sigma_F,default_params$n_dim))
  
  l_params
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### plot trend of total immigr -----------------------------------

if (F) {
fcn_plot_immigr_totals <- function(joint_pars,
                                   l_cntr_spec_pars,
                                   min_plot_year=NA,
                                   flag_plot_return=F) {
  
  imm_data_start_year <- min(joint_pars$all_immigr_sources$year)
  x_imm_plot = with(joint_pars, 
                    bind_rows(lapply(names(l_cntr_spec_pars), function(x)
                      data.frame(year=imm_data_start_year:sim_end_yr,
                                 CoB=x, n_imm=rowSums(
                                   l_cntr_spec_pars[[x]]$m_inflow_total_volumes
                                 )[1:((sim_end_yr-imm_data_start_year)+1)]))) )
  
  max_y_vals = x_imm_plot %>% group_by(CoB) %>% 
    summarise(max_val=0.9*max(n_imm)/1e3,
              max_year=imm_data_start_year+which.max(n_imm)-1)
  
  if (!is.na(min_plot_year)) {
    x_imm_plot <- x_imm_plot %>% filter(year>=min_plot_year)
  }
  
  # message(paste0(round(max_y_vals),collapse = ","))
  
  if (flag_plot_return) {
    x_imm_plot %>%
      ggplot(aes(x=year,y=n_imm/1e3)) + facet_wrap(~CoB,scales = "free_y") +
      geom_line() + geom_point() + 
      geom_vline(data=data.frame(CoB=names(l_cntr_spec_pars),
                                 max_year=(imm_data_start_year-1)+unlist(
                                   lapply(names(l_cntr_spec_pars), function(x) 
                                     which.max(rowSums(l_cntr_spec_pars[[x]]$m_inflow_total_volumes)) ))),
                 aes(xintercept = max_year),color="red") +
      geom_text(data=max_y_vals,aes(label = max_year,x=max_year-2,y=max_val),color="red") +
      scale_y_continuous(limits = c(0,NA)) + xlab("") + ylab("thousand immigrants") +
      theme_bw() 
  } else {
    return(x_imm_plot)  
  }
  
}
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # SEIR ODE model for CoB ------------------
# # this with changing birth/death rate and optionally changing FoI
# 
# if (F) {
# deriv_seir_CoB_ODE <- function(time, state_vars, parms) {
#   with(parms,{
#     # state variable indices stacked: [S;Ls;Lf;I]
#     first_n_inds <- 1:n_age
#     S_vect <- state_vars[first_n_inds]
#     Ls_vect <- state_vars[first_n_inds+n_age]
#     Lf_vect <- state_vars[first_n_inds+2*n_age]
#     I_vect <- state_vars[first_n_inds+3*n_age]
#     R_vect <- state_vars[first_n_inds+4*n_age]
#     # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
#     pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
#     # discretised time value
#     t_round=ceiling(time)
#     # FoI time trend
#     if (exists("vect_foi")) {
#       if (length(vect_foi)>1) {
#         foi_t = vect_foi[ifelse(t_round<=n_switch_yr,
#                                 1, min(t_round-n_switch_yr,length(vect_foi)))] 
#       } else { foi_t=1 }
#     } else { foi_t=1 }
#     # message(paste0("FOI value: ",foi_t))
#     # vector of new infections
#     new_infects <- foi_cob*foi_t*S_vect*(C_M %*% (vect_infness*I_vect/pop_vect))
#     # vector of ages-spec death rates
#     death_rate=m_death_rates[t_round,]
#     
#     # derivatives
#     dS_dt <- c(birth_rate[t_round],rep(0,n_age-1)) - new_infects + 
#       (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/d_age + death_rate)*S_vect
#     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#       (sigma_S + (1/d_age) + death_rate)*Ls_vect
#     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#       (sigma_F + (1/d_age) + death_rate)*Lf_vect
#     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#       (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
#     dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - 
#             (1/d_age + death_rate)*R_vect
#     # message(c(ann_births_before_1950[t_round]))
#     # output
#     list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))
#   })
# }
# 
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# nonlinear SEIR ODE model for CoB ------------------
# CONSTANT birth/death rate

# ODE with constant birth/death rate
deriv_seir_CoB_static_pop <- function(time, 
                              state_vars, 
                              parms) {
  with(parms,{
    if (!exists("vect_infness")) {vect_infness <- rep(1,n_age)}
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
    # vector of new infections
    if (nonlin_flag) {
      new_infects <- foi_cob*S_vect*(cont_matr %*% (vect_infness*I_vect/pop_vect))
    } else {
      new_infects <- foi_cob*S_vect*(cont_matr %*% (vect_infness*rep(1,n_age)))
    }
    
    # derivatives
    dS_dt <- c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) -
      (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) -
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) -
      (k_recov + (1/d_age) + death_rate)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # output
    list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))   })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# solve for steady state algebraically (nonlin SEIR model) ------------------
# this function needs to have the *stationary* population as an input,
# ie. the population you *would* get with birth and death rates at (eg) t=150, IF
# it was allowed to converge with those birth and death rates
# (ie. NOT simply the empirical population at t)

solve_algebr_CoB <- function(state_vars, parms) {
  
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I;R]
    first_n_inds <- 1:n_age
    S_vect <- as.numeric(state_vars[first_n_inds])
    Ls_vect <- as.numeric(state_vars[first_n_inds+n_age])
    Lf_vect <- as.numeric(state_vars[first_n_inds+2*n_age])
    I_vect <- as.numeric(state_vars[first_n_inds+3*n_age])
    R_vect <- as.numeric(state_vars[first_n_inds+4*n_age])
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- as.numeric(S_vect + Ls_vect + Lf_vect + I_vect + R_vect )
    # vector of new infections
    if (nonlin_flag) {
        new_infects <- as.numeric( foi_cob*S_vect*as.numeric(cont_matr %*% (vect_infness*I_vect/pop_vect)) )
    } else {
      new_infects <- as.numeric(foi_cob*S_vect*as.numeric(cont_matr %*% (vect_infness*rep(1,n_age))) )
    }
    # derivatives
    dS_dt <- as.numeric( c(birth_rate,rep(0,n_age-1)) - new_infects + (1/d_age)*c(0,S_vect[1:(n_age-1)]) - 
      (1/d_age + death_rate)*S_vect )
    dLs_dt <- as.numeric( (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect )
    dLf_dt <- as.numeric(p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect )
    dI_dt <- as.numeric( sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate)*I_vect )
    dR_dt <- as.numeric( k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - 
                    (1/d_age + death_rate)*R_vect )
    # output
    as.numeric( c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt) )
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# nonlinear SEIR discrete model for CoB ------------------

dde_seir_CoB <- function(t_round, 
                         state_vars, 
                         parms,
                         nonlin_mod_flag) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- as.numeric(state_vars[first_n_inds] )
    Ls_vect <- as.numeric(state_vars[first_n_inds+n_age] )
    Lf_vect <- as.numeric(state_vars[first_n_inds+2*n_age] )
    I_vect <- as.numeric(state_vars[first_n_inds+3*n_age] )
    R_vect <- as.numeric(state_vars[first_n_inds+4*n_age] )
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- as.numeric(S_vect + Ls_vect + Lf_vect + I_vect + R_vect )
    
    # vector of new infections
    if (nonlin_mod_flag) {
    new_infects <- as.numeric( foi_cob*S_vect*(C_M %*% (vect_infness*I_vect/pop_vect)) )
    } else {
      new_infects <- as.numeric(foi_cob*S_vect*(C_M %*% (rep(1,n_age)*vect_infness) ) )
    }
    # vector of ages-spec death rates
    death_rate <- as.numeric(m_death_rates[t_round,])
    
    # derivatives
    dS_dt <- as.numeric( c(birth_rate[t_round],rep(0,n_age-1)) - new_infects + 
      (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/d_age + death_rate)*S_vect )
    dLs_dt <- as.numeric((1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect )
    dLf_dt <- as.numeric(p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect )
    dI_dt <- as.numeric(sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect )
    dR_dt <- as.numeric(k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect )
    # message(c(ann_births_before_1950[t_round]))
    # output
    as.numeric(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# ODE for CoB, linear

ode_seir_CoB <- function(time, state_vars, parms) {
  with(parms,{
    # state variable indices stacked: [S;Ls;Lf;I]
    first_n_inds <- 1:n_age
    S_vect <- state_vars[first_n_inds]
    Ls_vect <- state_vars[first_n_inds+n_age]
    Lf_vect <- state_vars[first_n_inds+2*n_age]
    I_vect <- state_vars[first_n_inds+3*n_age]
    R_vect <- state_vars[first_n_inds+4*n_age]
    # Force of infection: FoI_vect <- C_M %*% (I_vect/pop_vect)
    pop_vect <- S_vect + Ls_vect + Lf_vect + I_vect + R_vect
    # discretised time value
    t_round=min(ceiling(time),t_max)
    
    # # FoI time trend
    # if (exists("vect_foi")) {
    #   if (length(vect_foi)>1) {
    #     foi_t = vect_foi[ifelse(t_round<=n_switch_yr,
    #                             1, min(t_round-n_switch_yr,length(vect_foi)))] 
    #   } else { foi_t=1 }
    # } else { foi_t=1 }

    # vector of new infections
    if (nonlin_flag) {
      new_infects <- c(foi_cob*S_vect*(C_M %*% (vect_infness*I_vect/pop_vect)))
    } else {
      new_infects <- c(foi_cob*S_vect*(C_M %*% (rep(1,n_age)*vect_infness) ))
    }
    birth_vector <- c(birth_rate[t_round],rep(0,n_age-1))
    # vector of ages-spec death rates
    death_rate=m_death_rates[t_round,]
    # print(t_round) 
    
    # derivatives
    dS_dt <- birth_vector - new_infects + 
      (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/d_age + death_rate)*S_vect
    dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
      (sigma_S + (1/d_age) + death_rate)*Ls_vect
    dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
      (sigma_F + (1/d_age) + death_rate)*Lf_vect
    dI_dt <- sigma_S*Ls_vect + sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
      (k_recov + (1/d_age) + death_rate + k_TB_death)*I_vect
    dR_dt <- k_recov*I_vect + (1/d_age)*c(0,R_vect[1:(n_age-1)]) - (1/d_age + death_rate)*R_vect
    # message(c(ann_births_before_1950[t_round]))
    # output
    list(c(dS_dt,dLs_dt,dLf_dt,dI_dt,dR_dt))
  })
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# generate mcmc arguments list from last accepted param set of last mcmc --------------

fcn_lmcmc_from_last_acc_param_df_mcmc <- function(list_mcmc=NULL,
                                                  fit_param_names,
                                                  df_mcmc,
                                                  cntr_names) {
  
  l_mcmc_sel <- list(); l_mcmc_sel$df <- tail(df_mcmc,1)
  l_mcmc_sel$parnam <- setdiff(fit_param_names,c("foi_cob","foi_uk") )
  list_mcmc <- list() # 
  list_mcmc$priors$means[l_mcmc_sel$parnam] <- l_mcmc_sel$df[l_mcmc_sel$parnam]
  list_mcmc$priors$means$foi_cob <- as.list(l_mcmc_sel$df %>% select(contains("foi_cob")))
  list_mcmc$priors$means$foi_uk <- as.list(l_mcmc_sel$df %>% select(contains("foi_uk")))
  names(list_mcmc$priors$means$foi_cob) <- cntr_names # names(l_cntr_spec_params)
  names(list_mcmc$priors$means$foi_uk) <- cntr_names # names(l_cntr_spec_params)
  
  return(list_mcmc)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# create mcmc arguments list --------------

fcn_create_l_mcmc <- function(fit_param_names,
                              folder_path, 
                              foi_sel_opt,
                              CoB_model_type,
                              cntr_names,
                              list_prior_means) {
  
  list_mcmc <- list()
  list_mcmc$folder_path <- folder_path  # paste0(folder_path,"foi_",foi_sel_opt,"/") 
  # "output/inflow_progr_immigr/mcmc/joint_fits/"
  list_mcmc$foi_sel_opt <- foi_sel_opt # "const"
  list_mcmc$CoB_model_type <- CoB_model_type # joint_params$CoB_model_type
  if (any(grepl("foi",fit_param_names))) {
  list_mcmc$fit_col_names <- c(setdiff(fit_param_names,c("foi_uk","foi_cob")),
                               paste0("foi_uk.",cntr_names),
                               paste0("foi_cob.",cntr_names) )
  }
  # assign priors for the fitting params manually
  list_mcmc$priors$means <- list_prior_means
  
  return(list_mcmc)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# add params to mcmc re covar matrix, step size --------------
fcn_set_l_mcmc_covar_params <- function(list_mcmc,
                                        rel_step_size, # SD_per_param,
                                        covar_use_flag,
                                        covar_start,
                                        # covar_range,
                                        covar_def_weight,
                                        # scaling_fact,
                                        use_trunc_distrib) {
  # list_mcmc <- list()
  list_mcmc$rel_step_size <- rel_step_size # 0.0001/5 # 5e-06
  if (length(rel_step_size)==1) {
    list_mcmc$priors$SD <- with(list_mcmc, lapply( priors$means, function(x) if (length(x)>1) { 
      lapply(x, function(x_l) x_l*rel_step_size)} else { x*rel_step_size } ))
  } else {
    list_mcmc$priors$SD <- create_named_fit_param_list(rel_step_size)
  }
  
  # covariance matrix: shld it be used?
  list_mcmc$covar_use_flag <- covar_use_flag # T
  # params
  list_mcmc$covar_start <- covar_start # 10
  # list_mcmc$covar_range <- covar_range # 10
  list_mcmc$covar_def_weight <- covar_def_weight # 0.05
  # list_mcmc$scaling_fact <- scaling_fact # 0.65
  if (length(list_mcmc$priors$SD)>1) {
  list_mcmc$covar_matr_def <- diag(as.numeric( unlist(list_mcmc$priors$SD )) ) 
  # for log-normal
  # log(1 + (unlist(list_mcmc$priors$SD)^2)/(unlist(list_mcmc$priors$means)^2) )
  } else {
  list_mcmc$covar_matr_def <-  as.numeric( unlist(list_mcmc$priors$SD) )
  }
  
  # list_mcmc$covar_matr_mcmc <- matrix(0,ncol=length(list_mcmc$fit_col_names),
  #                                     nrow=length(list_mcmc$fit_col_names))
  # use truncated distrib?
  list_mcmc$use_trunc_distrib <- use_trunc_distrib # T
  
  return(list_mcmc)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### calc SD or single stepsize from mcmc results ------------------------

fcn_calc_mcmc_sd <- function(df_mcmc,
                              fit_param_names,
                              step_opt,
                              step_size,
                              sd_scale=1) {
if (grepl("man",step_opt)) {
          out_step_size <- step_size   # # 1/3.5e6 # 1/6e8
      } else { 
          out_step_size <- apply(df_mcmc,2,sd)*sd_scale
      }
  return(out_step_size)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### set all mcmc params ------------------------

fcn_set_l_mcmc_all_param <- function(niter,
                                type,
                                df_mcmc=NA,
                                prior_means=NA, 
                                joint_params,
                                folder_path,
                                foi_sel_opt="const",
                                CoB_model_type="dde",
                                cntr_names=NA,
                                l_step_size, 
                                l_covar,
                                l_adapt, # use_trunc_distrib,
                                upper_lim_pars,
                                lower_lim_pars,
                                unif_distr_max) {
  
  if (grepl("last|mcmc",type) & is.data.frame(df_mcmc)) {
      l_prior_means <- fcn_lmcmc_from_last_acc_param_df_mcmc(
      fit_param_names = joint_params$fit_param_names, 
      cntr_names=cntr_names,
      df_mcmc=df_mcmc)$priors$means
  } else {
    
    if (grepl("last|mcmc",type)) { 
      type <- "manual"
      print("last mcmc option selected, but no output dataframe exists; switching to manual assignment") }
    
    if (is.null(names(prior_means))) {
      prior_means <- c( setNames(prior_means,
                          unlist(lapply(joint_params$fit_param_names, 
                            function(x) if (grepl("foi_cob|foi_uk",x)) { 
                              rep(x,length(cntr_names)) } else {x}) ) ))
    }
    
    l_prior_means <- create_named_fit_param_list(par_vals = prior_means )
  }
  
  # list_mcmc_loop <- list()
  # create basic struct of list
  list_mcmc_loop <- fcn_create_l_mcmc(fit_param_names=joint_params$fit_param_names, 
                                      folder_path=folder_path,
                                      foi_sel_opt=foi_sel_opt,
                                      CoB_model_type = CoB_model_type,
                                      cntr_names = cntr_names, # names(l_cntr_spec_params),
                                      list_prior_means = l_prior_means )
  
  
  list_mcmc_loop <- fcn_set_par_lims(list_mcmc=list_mcmc_loop,
                                     upper_lim_pars = upper_lim_pars,
                                     lower_lim_pars = lower_lim_pars )
  
  df_mcmc_input_for_stepsize <- if (grepl("man",type) | !is.data.frame(df_mcmc)) {
                                    NA } else { 
                                      df_mcmc %>% select(contains(joint_params$fit_param_names)) 
                                              }
  
  step_size_val <- fcn_calc_mcmc_sd(step_opt=type,
                      sd_scale=l_step_size$sd_scale,
                      step_size=l_step_size$rel_step_size_scalar,
                      df_mcmc=df_mcmc_input_for_stepsize )
  
  list_mcmc_loop <- fcn_set_l_mcmc_covar_params(list_mcmc = list_mcmc_loop,
                                                rel_step_size=step_size_val,
                                                covar_use_flag=l_covar$covar_use_flag,
                                                covar_start=l_covar$covar_start,
                                                # covar_range=l_covar$covar_range,
                                                covar_def_weight=l_covar$covar_def_weight,
                                                use_trunc_distrib=l_covar$use_trunc_distrib)
  
  if (grepl("last|mcmc",type))  {
          list_mcmc_loop$covar_matr_def <- cov((df_mcmc %>% # log
            select(contains(joint_params$fit_param_names))))
    }
  
  if (!any(grepl("foi_cob",joint_params$fit_param_names))) {
  list_mcmc_loop$fit_col_names <- joint_params$fit_param_names 
  } else {
  list_mcmc_loop$fit_col_names <- c(
    grep("foi_cob|foi_uk",joint_params$fit_param_names,value=T,invert=T),
    paste0(grep("foi_uk",joint_params$fit_param_names,value=T),".",cntr_names),
    paste0(grep("foi_cob",joint_params$fit_param_names,value=T),".",cntr_names)
    )
  }
  list_mcmc_loop$fixed_param_vals <- joint_params$fixed_param_vals
  list_mcmc_loop$min_eig_val <- l_covar$min_eig_val
  
  covar_names <- c("covar_use_flag","covar_start","covar_def_weight", 
                "covar_matr_def","use_trunc_distrib","min_eig_val") # ,"covar_range"
  
  list_mcmc_loop$l_covar <- list_mcmc_loop[covar_names]
  list_mcmc_loop[covar_names] <- NULL
  
  if (any(grepl("block_covar",names(l_covar)))) {
    list_mcmc_loop$l_covar$block_covar <- l_covar$block_covar
  }

  list_mcmc_loop$niter <- niter
  list_mcmc_loop$l_adapt <- l_adapt
  # upper limits for FOI_CoB
  if (sum(grepl("foi_cob",names(unif_distr_max)))==1) {
    unif_distr_max_foi_cob <- rep(unif_distr_max["foi_cob"],length(cntr_names))  
    names(unif_distr_max_foi_cob) <- paste0("foi_cob.",cntr_names)
    unif_distr_max <- c(unif_distr_max_foi_cob, 
    unif_distr_max[grep("foi_cob",names(unif_distr_max),invert = T)])
  }
  # upper limits for FOI_UK
  if (sum(grepl("foi_uk",names(unif_distr_max)))==1) {
    unif_distr_max_foi_uk <- rep(unif_distr_max["foi_uk"],length(cntr_names))  
    names(unif_distr_max_foi_uk) <- paste0("foi_uk.",cntr_names)
    unif_distr_max <- c(unif_distr_max_foi_uk, 
    unif_distr_max[grep("foi_uk",names(unif_distr_max),invert = T)])
  }
  
  list_mcmc_loop$unif_distr_max <- unif_distr_max
  
  return(list_mcmc_loop)

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# generate proposal distrib, using multivariate normal distr --------------

fcn_prop_distrib_covar <- function(use_calc_cov,
                                   def_weight_scale,
                                   list_mcmc_loop,
                                   list_int_mcmc,
                                   rtmv_alg_type) {
  
  if (list_mcmc_loop$l_covar$use_trunc_distrib) {
    # truncated distrib
    # if covariance matrix hasnt been calc yet (bc it's too early in the chain)
    if ( !use_calc_cov ) {
      # not using covar matrix yet
      if (any(c(list_int_mcmc$covar_matr_mcmc)<0)) { message("negat values in covar matr") }
      
      prop_distr <- with(list_mcmc_loop, # exp
                       rtmvnorm(n=1,
                                mean=(as.numeric(list_int_mcmc$currentx)), # log
                                sigma=l_adapt$scaling_fact*l_covar$covar_matr_def,
                                lower=priors$param_lower_lims, # log(
                                upper=priors$param_upper_lims,
                                algorithm=rtmv_alg_type) ) # 
      
    } else {
      # using covar matrix
      cov_baseline <- list_mcmc_loop$l_covar$covar_def_weight*def_weight_scale
      
      # check if covar matrix posit definite
        if ( min(eigen(list_int_mcmc$covar_matr_mcmc)$values) <= 
            list_mcmc_loop$l_covar$min_eig_val ) {
      list_int_mcmc$covar_matr_mcmc <- nearPD(list_int_mcmc$covar_matr_mcmc)$mat
            }
      
      prop_distr <- with(list_mcmc_loop,
                       cov_baseline*(rtmvnorm(n=1, # exp
                              mean=as.numeric(list_int_mcmc$currentx), # log(
                              sigma=l_adapt$scaling_fact*l_covar$covar_matr_def,
                              lower=priors$param_lower_lims, # log(priors$param_lower_lims),
                              upper=priors$param_upper_lims,
                              algorithm=rtmv_alg_type) ) + # ,algorithm="gibbs"
                         (1-cov_baseline)*(rtmvnorm(n=1, # exp
                           mean=as.numeric(list_int_mcmc$currentx), # log()
                           sigma=l_adapt$scaling_fact*list_int_mcmc$covar_matr_mcmc,
                           lower=priors$param_lower_lims, # log(
                           upper=priors$param_upper_lims,
                           algorithm=rtmv_alg_type)) ) # ,algorithm="gibbs"
      
    }
    
    
    
    
  } else {
    prop_distr <- with(list_mcmc_loop,
                       covar_def_weight*(mvrnorm(1, # exp
                                mu=(as.numeric(list_int_mcmc$currentx)), # log(
                                Sigma=l_adapt$scaling_fact*l_covar$covar_matr_def )) +
                         (1-covar_def_weight)*(mvrnorm(1, # exp
                                mu=(as.numeric(list_int_mcmc$currentx)), # log
                                Sigma=l_adapt$scaling_fact*list_int_mcmc$covar_matr_mcmc))
                      )
  }
  prop_distr <- as.numeric(prop_distr)
  names(prop_distr)=list_mcmc_loop$fit_col_names
  return(prop_distr)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# set limits for params
fcn_set_par_lims <- function(list_mcmc,
                             upper_lim_pars,
                             lower_lim_pars) {
  # list_mcmc <- list()
  if (any(grepl("foi",names(lower_lim_pars)))) {
    foi_lowerlim_vals <- lower_lim_pars[grepl("foi_cob",lower_lim_pars)]
    lower_lim_pars <- lower_lim_pars[!grepl("foi_cob",lower_lim_pars)]
  }
  
  if (any(grepl("foi_cob",names(upper_lim_pars)))) {
    foi_upperlim_vals <- upper_lim_pars[grepl("foi_cob",names(upper_lim_pars))]
    upper_lim_pars <- upper_lim_pars[!grepl("foi_cob",names(upper_lim_pars))]
  } 
  
  # print(foi_upperlim_vals)
  
  if (length(lower_lim_pars)>0 & !any(is.na(lower_lim_pars)) ) {  
    search_pars_low <- paste0(names(lower_lim_pars),collapse="|") 
    list_mcmc$priors$param_lower_lims <- c(rep(0,length(unlist(list_mcmc$priors$means))))
    names(list_mcmc$priors$param_lower_lims) <- names(unlist(list_mcmc$priors$means))
    list_mcmc$priors$param_lower_lims[
    grepl(search_pars_low,names(unlist(list_mcmc$priors$means)))] <- lower_lim_pars
  } else {
    # search_pars_low <- names(lower_lim_pars)
    list_mcmc$priors$param_lower_lims <- c(rep(0,length(unlist(list_mcmc$priors$means))))
    names(list_mcmc$priors$param_lower_lims) <- names(unlist(list_mcmc$priors$means))
  }
  
  
  
  # upper limits for (some) parameters
  list_mcmc$priors$param_upper_lims = c(rep(Inf,length(unlist(list_mcmc$priors$means))))
  names(list_mcmc$priors$param_upper_lims)=names(unlist(list_mcmc$priors$means))
  if (length(upper_lim_pars)>1) {
    search_pars_up <- paste0(names(upper_lim_pars),collapse="|") 
    } else {
      search_pars_up <- names(upper_lim_pars)
    }
  list_mcmc$priors$param_upper_lims[grepl(search_pars_up,
                                          names(unlist(list_mcmc$priors$means)))] <- upper_lim_pars
  # FOI limits
  # if (foi_upperlim_vals)
  if (exists("foi_upperlim_vals")) {
  list_mcmc$priors$param_upper_lims[grepl("foi_cob",names(unlist(list_mcmc$priors$means)))] <- foi_upperlim_vals
  } else {
  list_mcmc$priors$param_upper_lims[grepl("foi_cob",names(unlist(list_mcmc$priors$means)))] <- Inf  
  }
  if (exists("foi_lowerlim_vals")) {
  list_mcmc$priors$param_lower_lims[grepl("foi_cob",names(unlist(list_mcmc$priors$means)))] <- foi_lowerlim_vals 
  } else {
    list_mcmc$priors$param_lower_lims[grepl("foi_cob",names(unlist(list_mcmc$priors$means)))] <- 0
  }
  
  return(list_mcmc)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# create dataframe for mcmc results

fcn_create_df_mcmc <- function(list_mcmc_loop,niter,cntr_names) {
  
  df_mcmc_out <- data.frame(matrix(NA,nrow=niter,
                                   ncol=length(c(names(unlist(list_mcmc_loop$priors$means)),
                                     paste0("LLH.",cntr_names), 
                                           "prior_LLH","LLH_sum", "post_LLH","ACCEPT")) ) )

  colnames(df_mcmc_out) <- c(names(unlist(list_mcmc_loop$priors$means)),
                                paste0("LLH.",cntr_names), 
                                "prior_LLH","LLH_sum", "post_LLH","ACCEPT")
  # initial condition for parameters
  df_mcmc_out[1,names(unlist(list_mcmc_loop$priors$means))] <- c(unlist(list_mcmc_loop$priors$means))
  class(df_mcmc_out$ACCEPT) <- "logical"
  
  df_mcmc_out

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# run JOINT ALGEBR+DISCRETE MODEL for a selected ethnic group ------ 
# (no need to specify list explicitly)

fcn_single_run_joint_alg_dde_model <- function(sel_eth,
                                               joint_pars,
                                               fit_params,
                                               list_cntr_spec_pars,
                                               l_vect_foi,
                                               nonlin_flag=NA) {
  
  if (all(is.na(unlist(nonlin_flag)))) {nonlin_flag <- joint_pars$nonlin_flag}
  
  fit_params$sigma_S_vals <- fit_params$slowprogr_baseval*exp(
                  fit_params$slow_progr_expdep*(0:(joint_pars$n_age-1)))
  
  # create param list
  ll_pop_params <- list(
    eth_name=sel_eth,
    # universal params
    t_step_uk=joint_pars$t_step_uk,
    t_step_CoB=joint_pars$t_step_CoB,
    t_max_ODE=joint_pars$t_max_ODE,
    CoB_model_type=joint_pars$CoB_model_type,
    n_dim=joint_pars$n_dim,
    d_age=joint_pars$d_age,
    n_age=joint_pars$n_age,
    K_age_CoB=joint_pars$K_age_CoB,
    CoB_pop_start_year=joint_pars$CoB_pop_start_year,
    sim_end_yr=joint_pars$sim_end_yr,
    agestr_data_start_yr=joint_pars$agestr_data_start_yr,
    imm_flow_sim_start_yr=joint_pars$imm_flow_sim_start_yr,
    vect_infness=joint_pars$vect_infness,
    # emigration scaling params - PRE-2004
    migr_journ_data_start_yr=joint_pars$migr_journ_data_start_yr,
    # fast_emigr_pre2004_manual=joint_pars$fast_emigr_pre2004_manual,
    # fast_emigr_pre2004_scalefact=joint_pars$fast_emigr_pre2004_scalefact,
    # background emigration # backgr_emig=joint_pars$backgr_emig,
    # scaling immigration flows
    flag_imm_scaling=joint_pars$flag_imm_scaling,
    # country-INDEPENDENT fitting params
    p_F=fit_params$p_F,
    sigma_S=fit_params$sigma_S_vals,
    sigma_F=fit_params$sigma_F,
    vect_Ls_progr=rep(fit_params$sigma_S_vals,with(joint_pars,n_dim/n_age) ),
    # diag_K_progr_fast=rep(fit_params$sigma_F,joint_pars$n_dim),
    k_recov=fit_params$k_recov,
    k_recov_uk_scale=ifelse(is.null(fit_params$k_recov_uk_scale),1,fit_params$k_recov_uk_scale),
    k_TB_death=fit_params$k_TB_death,
    # country-SPECIFIC fitting (FOI) params
    foi_cob=fit_params$foi_cob[[sel_eth]], # vect_foi=l_vect_foi,
    foi_uk=fit_params$foi_uk[[sel_eth]],
    # country-specific demogr/FOI params
    scaling_fact_initguess=joint_pars$scaling_fact_initguess,
    pop_struct_CoB_sim_start=list_cntr_spec_pars[[sel_eth]]$pop_struct_CoB_sim_start,
    # CoB_pop_dyn[with(joint_pars,imm_flow_sim_start_yr-CoB_pop_start_year)+1,]
    cont_matr=list_cntr_spec_pars[[sel_eth]]$cont_matr,
    cont_matr_uk=list_cntr_spec_pars[[sel_eth]]$cont_matr_uk, 
    m_CoB_deaths_by_age=list_cntr_spec_pars[[sel_eth]]$m_CoB_deaths_by_age,
    ann_births_from1950=list_cntr_spec_pars[[sel_eth]]$ann_births_from_1950,
    K_emigr_coeffs=list_cntr_spec_pars[[sel_eth]]$K_emigr$all,
    K_emigr_backgr=list_cntr_spec_pars[[sel_eth]]$backgr_emig,
    immigr_scaling_const_val=list_cntr_spec_pars[[sel_eth]]$immigr_scaling,
    K_death_rates_uk=list_cntr_spec_pars[[sel_eth]]$K_death,
    # parameters for domestic (UK) pop
    m_inflow_total_volumes=list_cntr_spec_pars[[sel_eth]]$m_inflow_total_volumes,
    # use an initial value for 1975 in the UK?
    flag_init_cond=joint_pars$flag_init_cond,
    init_cond=list_cntr_spec_pars[[sel_eth]]$init_cond_1975,
    # solve linear or nonlinear version of model
    nonlin_flag=nonlin_flag,
    # background addition to Latents
    eps_latent=ifelse(is.null(joint_pars$eps_latent),0,joint_pars$eps_latent),
    var_types=joint_pars$var_types,
    n_init_infect=joint_pars$n_init_infect,
    LLH_age_struct=joint_pars$LLH_age_struct,
    census_years=joint_pars$census_years,
    # foi exp decay in CoBs
    foi_cob_exp_truthval=ifelse(is.null(joint_pars$foi_trend$cob),F,T),
    foi_cob_exp_pars=joint_pars$foi_trend$cob,
    # foi exp decay in UK
    foi_uk_exp_truthval=ifelse(is.null(joint_pars$foi_trend$uk),F,T),
    foi_uk_exp_pars=joint_pars$foi_trend$uk
    )
  # sparse matrices
  # ll_pop_params$K_age_sparse <- as.numeric(with(joint_pars, 
  #                                 c(rep(0,n_age+1),rep(1/d_age,n_dim-n_age))))
    # Matrix(joint_pars$K_age,sparse=T)
  
  # RUN
    run_joint_alg_dde_model(
                    l_pop_params=ll_pop_params,
                    model_type=joint_pars$CoB_model_type)
  
}

fcn_single_run_joint_alg_dde_model2 <- function(sel_eth,
                                               joint_pars,
                                               fit_params,
                                               list_cntr_spec_pars,
                                               l_vect_foi,
                                               nonlin_flag=NA) {
  
  if (all(is.na(unlist(nonlin_flag)))) {nonlin_flag <- joint_pars$nonlin_flag}
  
  fit_params$sigma_S_vals <- fit_params$slowprogr_baseval*exp(
    fit_params$slow_progr_expdep*(0:(joint_pars$n_age-1)))
  
  # create param list
  ll_pop_params <- list(
    eth_name=sel_eth,
    # universal params
    t_step_uk=joint_pars$t_step_uk,
    t_step_CoB=joint_pars$t_step_CoB,
    t_max_ODE=joint_pars$t_max_ODE,
    CoB_model_type=joint_pars$CoB_model_type,
    n_dim=joint_pars$n_dim,
    d_age=joint_pars$d_age,
    n_age=joint_pars$n_age,
    K_age_CoB=joint_pars$K_age_CoB,
    CoB_pop_start_year=joint_pars$CoB_pop_start_year,
    sim_end_yr=joint_pars$sim_end_yr,
    agestr_data_start_yr=joint_pars$agestr_data_start_yr,
    imm_flow_sim_start_yr=joint_pars$imm_flow_sim_start_yr,
    vect_infness=joint_pars$vect_infness,
    # emigration scaling params - PRE-2004
    migr_journ_data_start_yr=joint_pars$migr_journ_data_start_yr,
    # fast_emigr_pre2004_manual=joint_pars$fast_emigr_pre2004_manual,
    # fast_emigr_pre2004_scalefact=joint_pars$fast_emigr_pre2004_scalefact,
    # background emigration # backgr_emig=joint_pars$backgr_emig,
    # scaling immigration flows
    flag_imm_scaling=joint_pars$flag_imm_scaling,
    # country-INDEPENDENT fitting params
    p_F=fit_params$p_F,
    sigma_S=fit_params$sigma_S_vals,
    sigma_F=fit_params$sigma_F,
    vect_Ls_progr=rep(fit_params$sigma_S_vals,with(joint_pars,n_dim/n_age) ),
    # diag_K_progr_fast=rep(fit_params$sigma_F,joint_pars$n_dim),
    k_recov=fit_params$k_recov,
    k_recov_uk_scale=ifelse(is.null(fit_params$k_recov_uk_scale),1,fit_params$k_recov_uk_scale),
    k_TB_death=fit_params$k_TB_death,
    # country-SPECIFIC fitting (FOI) params
    foi_cob=fit_params$foi_cob[[sel_eth]], # vect_foi=l_vect_foi,
    foi_uk=fit_params$foi_uk[[sel_eth]],
    # country-specific demogr/FOI params
    scaling_fact_initguess=joint_pars$scaling_fact_initguess,
    pop_struct_CoB_sim_start=list_cntr_spec_pars[[sel_eth]]$pop_struct_CoB_sim_start,
    # CoB_pop_dyn[with(joint_pars,imm_flow_sim_start_yr-CoB_pop_start_year)+1,]
    cont_matr=list_cntr_spec_pars[[sel_eth]]$cont_matr,
    cont_matr_uk=list_cntr_spec_pars[[sel_eth]]$cont_matr_uk, 
    m_CoB_deaths_by_age=list_cntr_spec_pars[[sel_eth]]$m_CoB_deaths_by_age,
    ann_births_from1950=list_cntr_spec_pars[[sel_eth]]$ann_births_from_1950,
    K_emigr_coeffs=list_cntr_spec_pars[[sel_eth]]$K_emigr$all,
    K_emigr_backgr=list_cntr_spec_pars[[sel_eth]]$backgr_emig,
    immigr_scaling_const_val=list_cntr_spec_pars[[sel_eth]]$immigr_scaling,
    K_death_rates_uk=list_cntr_spec_pars[[sel_eth]]$K_death,
    # parameters for domestic (UK) pop
    m_inflow_total_volumes=list_cntr_spec_pars[[sel_eth]]$m_inflow_total_volumes,
    # use an initial value for 1975 in the UK?
    flag_init_cond=joint_pars$flag_init_cond,
    init_cond=list_cntr_spec_pars[[sel_eth]]$init_cond_1975,
    # solve linear or nonlinear version of model
    nonlin_flag=nonlin_flag,
    # background addition to Latents
    eps_latent=ifelse(is.null(joint_pars$eps_latent),0,joint_pars$eps_latent),
    var_types=joint_pars$var_types,
    n_init_infect=joint_pars$n_init_infect,
    LLH_age_struct=joint_pars$LLH_age_struct,
    census_years=joint_pars$census_years,
    # foi exp decay in CoBs
    foi_cob_exp_truthval=ifelse(is.null(joint_pars$foi_trend$cob),F,T),
    foi_cob_exp_pars=joint_pars$foi_trend$cob,
    # foi exp decay in UK
    foi_uk_exp_truthval=ifelse(is.null(joint_pars$foi_trend$uk),F,T),
    foi_uk_exp_pars=joint_pars$foi_trend$uk
  )
  # sparse matrices
  # ll_pop_params$K_age_sparse <- as.numeric(with(joint_pars, 
  #                                 c(rep(0,n_age+1),rep(1/d_age,n_dim-n_age))))
  # Matrix(joint_pars$K_age,sparse=T)
  
  # RUN
  run_joint_alg_dde_model2(
    l_pop_params=ll_pop_params,
    model_type=joint_pars$CoB_model_type)
  
}

# fit_params$K_progr_fast + 
  #  joint_pars$K_age, # + 
  #            list_cntr_spec_pars[[sel_eth]]$K_emigr + 
  # list_cntr_spec_pars[[sel_eth]]$K_death, 
  # sparse=T)
  
  # ll_pop_params$K_sum_slow <- Matrix(  fit_params$K_progr_slow + 
  #                                      joint_pars$K_age, # + 
  #                           #          list_cntr_spec_pars[[sel_eth]]$K_emigr + 
  #                                      # list_cntr_spec_pars[[sel_eth]]$K_death, 
  #                           sparse=T)
  
  # ll_pop_params$K_emigr <- Matrix(list_cntr_spec_pars[[sel_eth]]$K_emigr,sparse=T)
  
 
  # if (is.null(fit_params$K_progr_slow)) {
  #   fit_params$K_progr_slow <- fcn_create_progr_vect_matr(
  #                                 l_params = fit_params,
  #                                 default_params=joint_pars)$K_progr_slow
  # }
  # 
  # if (is.null(fit_params$K_progr_fast)) {
  #   fit_params$K_progr_fast <- fcn_create_progr_vect_matr(
  #                                    l_params = fit_params,
  #                                    default_params=joint_pars)$K_progr_fast
  # }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# create an initial guess (for stationary solution) from a given force of infection

fcn_init_guess_from_FoI <- function(joint_pars,
                                    foi_cob_val=NA) {
  
  if (is.null(joint_pars$foi_cob)) {
    joint_pars$foi_cob <- c(joint_pars,foi_cob=foi_cob_val)
  } 
  
  # if (joint_pars$nonlin_flag) { joint_pars$scaling_fact_initguess <- joint_pars$scaling_fact_initguess*6 }
  
  init_guess_exp <- with(joint_pars, {   
          age_seq_tx_cob <- (0:(n_age-1))*foi_cob
          list(S=exp(-scaling_fact_initguess[1]*age_seq_tx_cob),    # S
               Ls=rep(scaling_fact_initguess[2],n_age), # Ls
               Lf=rep(scaling_fact_initguess[3],n_age),            # Lf
               I=rep(scaling_fact_initguess[4],n_age),             # I
               R=1-exp(-age_seq_tx_cob*scaling_fact_initguess[5]))} # R
          # list(S=scaling_fact_initguess[1]*exp(-(0:(n_age-1))),    # S
          #      Ls=1-exp(-age_seq_tx_cob*scaling_fact_initguess[2]), # Ls
          #      Lf=scaling_fact_initguess[3]*exp(-age_seq_tx_cob),            # Lf
          #      I=scaling_fact_initguess[4]*(1-exp(-age_seq_tx_cob)),             # I
          #      R=1-exp(-age_seq_tx_cob*scaling_fact_initguess[5]))} # R
  )
  # proportions should sum to 1 for all age groups
  k_pop_norm <- unlist(lapply(1:joint_pars$n_age, 
                              function(k) sum(unlist(lapply(init_guess_exp, 
                                                            function(x) x[k])) )))
  # print(unlist(lapply(1:n_age, function(k) sum(unlist(lapply(init_guess_exp, function(x) x[k]))))))
  init_guess_exp <- lapply(init_guess_exp, function(x) x/k_pop_norm)
  
  init_guess_exp
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# calculate age-specific prevalence for each compartment for age-struct multi-comp model --------


fcn_calc_agespec_prev_comp_model <- function(df_input,row_inds=NULL,n_comp,n_age) {
  
  if (is.null(row_inds)) {
    row_inds <- 1:nrow(df_input) # seq(1, nrow(df_input), by=4)
  }
  
  df_input[row_inds, ] / 
    do.call(cbind, replicate(n_comp, sapply(1:n_age, function(x) 
      rowSums(df_input[row_inds, x+(0:(n_comp-1))*n_age])), simplify=F))
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN SIMUL for all groups, with and w/o UK force of inf ---------------------

fcn_simul_comp_uk_foi <- function(joint_pars, 
                              list_cntr_spec,
                              list_single_run,
                              nonlin_flag=NA) {

  if (all(is.na(unlist(nonlin_flag)) )) { nonlin_flag <- joint_pars$nonlin_flag }
  
  l_comp <- list()
for (k_nm in c("uk_foi","no_uk_foi")) {
  
  if (grepl("no",k_nm)) {
    ll <- list_single_run; ll$foi_uk <- lapply(list_single_run$foi_uk, "*", 0)
    } else { ll <- list_single_run }
  
  print(k_nm)
  
  l_comp[[k_nm]] <- fcn_calc_joint_params_all_groups(
    joint_params=joint_pars,
    fit_params=ll,
    list_cntr_spec_params=list_cntr_spec,
    list_data=l_params$data, 
    flag_reshape=T) # joint_pars$nonlin_flag
  
}

l_comp
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# RUN JOINT ALGEBR+DDE MODEL for ONE ETHN GROUP ---------------------
# CoB solved algebraically at t=0 (which can be 1950 or 1975), then as DDE
# Domestic (England) dynamics as DDE

run_joint_alg_dde_model <- function(l_pop_params, 
                                    model_type="dde") {
  
  # initial guess
  init_guess_exp <- fcn_init_guess_from_FoI(joint_pars=l_pop_params)
  
  # CoB dynamics
  with(l_pop_params,{
    # order of variables: S_vect, Ls_vect, Lf_vect, I_vect, R_vect
    
    # solve for steady state algebraically
    # list for algebr solver
    l_alg_sol <- l_pop_params[c("n_age",
                                "d_age",
                                "cont_matr",
                                "foi_cob",
                                "foi_uk",
                                "vect_infness",
                                "K_age_CoB",
                                "k_recov",
                                "sigma_F",
                                "sigma_S",
                                "p_F",
                                "var_types",
                                "n_init_infect")]
    l_alg_sol$nonlin_flag <- l_pop_params$nonlin_flag$CoB
    l_alg_sol$birth_rate <- ann_births_from1950[imm_flow_sim_start_yr-agestr_data_start_yr+1]
    # print(dim(m_CoB_deaths_by_age))
    l_alg_sol$death_rate  <- c(m_CoB_deaths_by_age[imm_flow_sim_start_yr-agestr_data_start_yr+1,])
    # solve algebraically
    stat_pop_init <- c( solve(l_alg_sol$K_age_CoB - diag(l_alg_sol$death_rate)) %*% c(
                        -l_alg_sol$birth_rate, rep(0,n_age-1)) )
    
    init_guess <- unlist( lapply(1:length(init_guess_exp), 
                                 function(x) stat_pop_init*init_guess_exp[[x]]) )
    # print((init_guess_exp))
    
    # this is the solution for stationary pop struct; we need to apply it as %s to 1975 age structure
    # rounding values bc some solutions can contain v small negative values (-10e-10 etc, so effectively 0s)
    alg_sol <- round( as.numeric(nleqslv(x=init_guess, fn=solve_algebr_CoB, jac=NULL, l_alg_sol)$x))
    
    # if there are negative values in algebr sol we need to solve as an ODE
    if (any(alg_sol<0) | all(alg_sol[(n_age+1):length(alg_sol)]==0) ) {
      # print("solve as ODE instead")
      alg_sol <- runsteady(
                      y=c(stat_pop_init,rep(n_init_infect,(length(var_types)-1)*n_age)),
                      func=deriv_seir_CoB_static_pop,
                      time=c(0,t_max_ODE),
                      parms=l_alg_sol)$y
    }
    # print(colSums(matrix(alg_sol,ncol=5))/1e6)
    
    if (any(alg_sol[(n_age+1):length(alg_sol)]>0)) {

      if (imm_flow_sim_start_yr>agestr_data_start_yr) {
        inds_to_rem <- 1:((imm_flow_sim_start_yr-agestr_data_start_yr)+1)
        m_cob_death_subset <- m_CoB_deaths_by_age[-inds_to_rem,]
        ann_births_subset <- ann_births_from1950[-inds_to_rem]
      } else {
        m_cob_death_subset <- m_CoB_deaths_by_age
        ann_births_subset <- ann_births_from1950
      }
      
      # RUN DDE
      if (model_type %in% "dde") {
      dde_sol <- matrix(0,nrow=(1/t_step_CoB)*length(imm_flow_sim_start_yr:sim_end_yr),
                          ncol=n_age*5)
      dde_sol[1,] <- sum(pop_struct_CoB_sim_start)*alg_sol/sum(alg_sol)
      # print(round(dde_sol[1,]/1e6,3))
      
      for (t_k in 2:nrow(dde_sol) ) {
        
        if (foi_cob_exp_truthval) {
          if (imm_flow_sim_start_yr+t_k*t_step_CoB<foi_cob_exp_pars$start_yr) {
            foi_coeff <- 1
          } else {
            foi_coeff <- exp(-foi_cob_exp_pars$exp_coeff*(
                          (imm_flow_sim_start_yr+t_k*t_step_CoB)-foi_cob_exp_pars$start_yr))
          }
        } else {
            foi_coeff <- 1
        }
        
        # print(eth_name)
        # print(foi_coeff)
        
        deriv_dde <- as.numeric(dde_seir_CoB(
              nonlin_mod_flag=nonlin_flag$CoB,
              t_round = ceiling(t_k*t_step_CoB),
              state_vars = dde_sol[t_k-1,],
              parms = list(
              n_age=n_age, 
              d_age=d_age,
              foi_cob=foi_cob*foi_coeff,
              vect_infness=vect_infness,
              # fitting
              p_F=p_F, 
              sigma_F=sigma_F, 
              sigma_S=sigma_S,
              k_recov=k_recov,
              # TB deaths
              k_TB_death=k_TB_death,
              m_death_rates=m_cob_death_subset,
              birth_rate=ann_births_subset,
              C_M=cont_matr) ) )
        
        dde_sol[t_k,] <- as.numeric(dde_sol[t_k-1,] + t_step_CoB*deriv_dde)
      }
      
      CoB_dyn_sol <- dde_sol[seq.default(1,nrow(dde_sol),1/t_step_CoB),]
      } else {
        ode_sol <- ode(
          y=sum(pop_struct_CoB_sim_start)*alg_sol/sum(alg_sol),
          times=seq(1,length(imm_flow_sim_start_yr:sim_end_yr),t_step_CoB),
          func=ode_seir_CoB,
          parms=list(
                # t_step_CoB=t_step_CoB,
                t_max=nrow(m_cob_death_subset),
                n_age=n_age,
                d_age=d_age,
                foi_cob=foi_cob,
                vect_infness=vect_infness,
                # fitting pars
                sigma_F=sigma_F,
                sigma_S=sigma_S,
                p_F=p_F,
                k_recov=k_recov,
                # biol constants
                k_TB_death=k_TB_death,
                m_death_rates=m_cob_death_subset,
                birth_rate=ann_births_subset,
                C_M=cont_matr,
                nonlin_flag=nonlin_flag$CoB) )[,-1]
        
        CoB_dyn_sol = ode_sol[seq.default(1,nrow(ode_sol),1/t_step_CoB),] # t_step_uk/
      }
      
      # order of variables: 1) S_vect, 2) Ls_vect, 3) Lf_vect, I_vect, R_vect
      m_cob_pop_age_struct <- matrix(
                    unlist(lapply(1:n_age, function(x) 
                    rowSums(CoB_dyn_sol[,x+(0:4)*n_age]))),
                    nrow=nrow(CoB_dyn_sol))
    
    # print(matrix(tail(round(CoB_dyn_sol/1e6,1),1),ncol=5))
    
    # cont matr in the UK
    # C_M_inf_vect_rep <-  rep(c(cont_matr_uk %*% (rep(1,n_age)*vect_infness)),n_dim/n_age)
    # print(round(matrix(C_M_inf_vect_rep,ncol=45)))
    
    # prevalence matrices
    # susceptibles
    S_preval = CoB_dyn_sol[,1:n_age]/m_cob_pop_age_struct
    # latents
    Ls_preval = CoB_dyn_sol[,n_age+(1:n_age)]/m_cob_pop_age_struct
    Lf_preval = CoB_dyn_sol[,2*n_age+(1:n_age)]/m_cob_pop_age_struct
    # I (no I inflow) # I_preval = CoB_dyn_sol[,3*n_age+(1:n_age)]/m_cob_pop_age_struct
    # R prevalence
    R_preval = CoB_dyn_sol[,4*n_age+(1:n_age)]/m_cob_pop_age_struct
    # scale up to 100% given that I preval is 0
    preval_scaling_matr <- 1/(S_preval + Ls_preval + Lf_preval + R_preval)
    # print(class(preval_scaling_matr))
    
    # discrete time-step model for England (Cntr of immigration/arrival)
    df_dom <- matrix(0, 
                     nrow=length(seq.default(imm_flow_sim_start_yr,sim_end_yr,by=t_step_uk)),
                     ncol=2*n_dim )
    # vector of initial values by compartments
    Sdom_vect=Idom_vect=Rdom_vect=Lsdom_vect=Lfdom_vect <- rep(0,n_dim)

    if (flag_init_cond) {
      # Ls, Lf
      df_dom[1,1:n_age] <- Ls_preval[1,]*init_cond
    }
    
    # print(dim(K_age_sparse %*% Idom_vect))
    # print(round(rowSums(m_inflow_total_volumes)))
    if (LLH_age_struct$calc) {
      df_tot_pop <- matrix(0,ncol=n_age,nrow=2) # length(census_years)/t_step_uk
      census_t_steps <- c( (census_years[1]-imm_flow_sim_start_yr)/t_step_uk-1, 
                          nrow(df_dom))
      # print(paste0("census_t_steps: ",census_t_steps))
    t_pop_cnt <- 0 } else {
      df_tot_pop <- NA
    }
    
    # preallocate arrays
    # latent_vect <- rep(0,2*n_dim)
    inflow_S_volume=inflow_Ls_volume=inflow_Lf_volume=inflow_R_volume <- rep(0,n_dim)
    # dLsdom_dt <- c(); dLfdom_dt <- c(); dSdom_dt <- c(); dIdom_dt <- c(); dRdom_dt <- c()
    # Sdom_vect <- c(); Lsdom_vect <- c(); Lfdom_vect <- c(); Idom_vect <- c(); Rdom_vect <- c()
    n_tse <- n_dim/n_age
    rep_cont_matr <- rep(c(cont_matr_uk %*% rep(1,n_age)),n_tse)
    # yrs with backgr emigr
    backgr_emigr_range <- (K_emigr_backgr$start_yr:K_emigr_backgr$stop_yr)
    # ageing indices
    rep_zeros_age <- as.numeric(rep(0,n_age+1))
    age_inds_uk <- as.numeric(1:(n_dim-(n_age+1)))
      
    # RUN
    for (t_k in 2:nrow(df_dom) ) {
      # year (rounded)
      t_round <- ceiling(t_k*t_step_uk)
      
      
      ### ### ### ### 
      # INFLOWS
      
      # scaling up immigr flows
      if (flag_imm_scaling$truthval) {
        if ( (imm_flow_sim_start_yr+t_round-1) >= flag_imm_scaling$start_yr) {
          immigr_scaling_vect <- immigr_scaling_const_val
          
        } else {
          immigr_scaling_vect <- 1
        }
      } else {
        immigr_scaling_vect <- 1
      }
      
      m_inflow_yr <- as.numeric(m_inflow_total_volumes[t_round,])
      preval_scaling_matr_yr <- as.numeric(preval_scaling_matr[t_round,])
      rep_zeros <- as.numeric(rep(0,n_dim-n_age))
      
      # S
      inflow_S_volume <- as.numeric(c(
        m_inflow_yr*S_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
      # Ls
      inflow_Ls_volume <- as.numeric(c(
        m_inflow_yr*Ls_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
      # Lf
      inflow_Lf_volume <- as.numeric(c( 
        m_inflow_yr*Lf_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
      
      if (nonlin_flag$UK) {
      # R inflow (I inflow cannot enter bc of symptoms)
      inflow_R_volume <- as.numeric(c( 
        m_inflow_yr*R_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros) )
      }
      
      # background emigration
        if ( (imm_flow_sim_start_yr + t_round-1) %in% backgr_emigr_range ) {
        backgr_emig_rate <- as.numeric(K_emigr_backgr$rate)
        } else {
        backgr_emig_rate <- 0 }
      
      # exp decay of UK FOI
      if (foi_uk_exp_truthval) {
	      if (imm_flow_sim_start_yr+t_k*t_step_uk<foi_uk_exp_pars$start_yr) {
            foi_coeff_uk <- 1  } else {
            foi_coeff_uk <- exp(-foi_uk_exp_pars$exp_coeff*(
                          (imm_flow_sim_start_yr+t_k*t_step_uk)-foi_uk_exp_pars$start_yr))
          }
        } else {
            foi_coeff_uk <- 1
        }
      
      # use sparse matrices!
      if (nonlin_flag$UK) {
      N_dom <- as.numeric(rowSums(matrix(Sdom_vect+Lsdom_vect+Lfdom_vect+Idom_vect+Rdom_vect,
                              nrow=n_age)))

      if (sum(N_dom,na.rm=T)==0) {
          I_dom_prev <- rep(0,n_age) 
          } else {
          I_dom_prev <- as.numeric(rowSums(matrix(Idom_vect,nrow=n_age))/N_dom)
          }
        new_inf_vector <- as.numeric(foi_coeff_uk*foi_uk*Sdom_vect*rep(c(cont_matr_uk %*% I_dom_prev),n_tse))
      } else {
        new_inf_vector <- as.numeric(foi_coeff_uk*foi_uk*Sdom_vect*rep_cont_matr )
      }
      
      # store total popul
      if (LLH_age_struct$calc) {
        # 2011 2nd quarter, 2020 last quarter
       if (t_k %in% census_t_steps ) {
         # print(paste0("t_k: ",t_k)); print(paste0("t_round: ",t_round))
         t_pop_cnt <- t_pop_cnt+1
         df_tot_pop[t_pop_cnt,] <- as.numeric(N_dom)
       }
      }
      
      # if (t_k<=10) {
      #   print("S"); print(round(sum(Sdom_vect)))
      #   print("Ls"); print(round(sum(Lsdom_vect)))
      #   print("Lf"); print(round(sum(Lfdom_vect)))
      #   print("I"); print(round(sum(Idom_vect)))
      #   print("R"); print(round(sum(Rdom_vect)))
      #   # print(paste0("t_k: ",t_k,", sum: ",sum(round(Rdom_vect,1)))) # ; print()
      #   }
      
      rep_K_death <- as.numeric(rep(K_death_rates_uk[t_round,], n_tse))
      K_emigr_yr <- as.numeric(K_emigr_coeffs[t_round,])
      vect_demogr_terms <- as.numeric(backgr_emig_rate + K_emigr_yr + rep_K_death + 1/d_age)
      
      # time derivs
      dLsdom_dt <- as.numeric( inflow_Ls_volume + 
                          as.numeric( (1/d_age)*c(rep_zeros_age, Lsdom_vect[age_inds_uk] ) ) -
                          ( vect_demogr_terms + vect_Ls_progr )*Lsdom_vect + 
                    (1-p_F)*( new_inf_vector + eps_latent) )
      dLfdom_dt <- as.numeric( inflow_Lf_volume + 
          as.numeric( (1/d_age)*c(rep_zeros_age, Lfdom_vect[age_inds_uk] ) ) -
          # as.numeric(K_age_sparse %*% Lfdom_vect) 
          ( vect_demogr_terms + sigma_F )*Lfdom_vect + 
                    p_F*(new_inf_vector + eps_latent) )
      # print("dLfdom_dt")
      # print(class(dLfdom_dt))

      # S compartment
      dSdom_dt <- as.numeric( inflow_S_volume + 
                  as.numeric( (1/d_age)*c(rep_zeros_age, Sdom_vect[age_inds_uk] ) ) -
                  # as.numeric(K_age_sparse %*% Sdom_vect) - 
                          vect_demogr_terms*Sdom_vect - new_inf_vector )

      if (nonlin_flag$UK) {
      # I compartment
      dIdom_dt <- as.numeric( 
                    # as.numeric(K_age_sparse %*% Idom_vect) - 
                    as.numeric( (1/d_age)*c(rep_zeros_age, Idom_vect[age_inds_uk] ) ) -
                    vect_demogr_terms*Idom_vect +
                    (sigma_F*Lfdom_vect + vect_Ls_progr*Lsdom_vect) -
                    k_recov_uk_scale*k_recov*Idom_vect )
      # R compartment
      dRdom_dt <- as.numeric( inflow_R_volume + 
                    # as.numeric(K_age_sparse %*% Rdom_vect) -
                  as.numeric( (1/d_age)*c(rep_zeros_age, Rdom_vect[age_inds_uk] ) ) -
                    vect_demogr_terms*Rdom_vect + k_recov_uk_scale*k_recov*Idom_vect )
      }
      
      # increment
      Sdom_vect <- as.numeric( Sdom_vect + t_step_uk*dSdom_dt )
      Lsdom_vect <- as.numeric(Lsdom_vect + t_step_uk*dLsdom_dt )
      Lfdom_vect <- as.numeric(Lfdom_vect + t_step_uk*dLfdom_dt )
      # assign
      df_dom[t_k,] <- as.numeric(df_dom[t_k-1,]) + as.numeric(t_step_uk*c(dLsdom_dt,dLfdom_dt)) # as.numeric()
      # print(class(dLfdom_dt))
      
      if (nonlin_flag$UK) {
      Idom_vect <- as.numeric(Idom_vect + t_step_uk*c(dIdom_dt) )
      Rdom_vect <- as.numeric(Rdom_vect + t_step_uk*c(dRdom_dt) )
      }
    }
    
    # print(colSums(df_dom[seq.default(1,nrow(df_dom),1/t_step_uk),]))
    # print(dim(CoB_dyn_sol))
    
    # OUTPUT
    list("CoB_dyn_sol"=CoB_dyn_sol,
         "df_dom"=df_dom[seq.default(1,nrow(df_dom),1/t_step_uk),],
         "df_tot_pop"=df_tot_pop)
    } else {
      list("CoB_dyn_sol"=NA, "df_dom"=NA )
    } # R0>1
    
  })
}

run_joint_alg_dde_model2 <- function(l_pop_params, 
                                    model_type="dde") {
  
  # initial guess
  init_guess_exp <- fcn_init_guess_from_FoI(joint_pars=l_pop_params)
  
  # CoB dynamics
  with(l_pop_params,{
    # order of variables: S_vect, Ls_vect, Lf_vect, I_vect, R_vect
    
    # solve for steady state algebraically
    # list for algebr solver
    l_alg_sol <- l_pop_params[c("n_age",
                                "d_age",
                                "cont_matr",
                                "foi_cob",
                                "foi_uk",
                                "vect_infness",
                                "K_age_CoB",
                                "k_recov",
                                "sigma_F",
                                "sigma_S",
                                "p_F",
                                "var_types",
                                "n_init_infect")]
    l_alg_sol$nonlin_flag <- l_pop_params$nonlin_flag$CoB
    l_alg_sol$birth_rate <- ann_births_from1950[imm_flow_sim_start_yr-agestr_data_start_yr+1]
    # print(dim(m_CoB_deaths_by_age))
    l_alg_sol$death_rate  <- c(m_CoB_deaths_by_age[imm_flow_sim_start_yr-agestr_data_start_yr+1,])
    # solve algebraically
    stat_pop_init <- c( solve(l_alg_sol$K_age_CoB - diag(l_alg_sol$death_rate)) %*% c(
      -l_alg_sol$birth_rate, rep(0,n_age-1)) )
    
    init_guess <- unlist( lapply(1:length(init_guess_exp), 
                                 function(x) stat_pop_init*init_guess_exp[[x]]) )
    # print((init_guess_exp))
    
    # this is the solution for stationary pop struct; we need to apply it as %s to 1975 age structure
    # rounding values bc some solutions can contain v small negative values (-10e-10 etc, so effectively 0s)
    alg_sol <- round( as.numeric(nleqslv(x=init_guess, fn=solve_algebr_CoB, jac=NULL, l_alg_sol)$x))
    
    # if there are negative values in algebr sol we need to solve as an ODE
    if (any(alg_sol<0) | all(alg_sol[(n_age+1):length(alg_sol)]==0) ) {
      # print("solve as ODE instead")
      alg_sol <- runsteady(
        y=c(stat_pop_init,rep(n_init_infect,(length(var_types)-1)*n_age)),
        func=deriv_seir_CoB_static_pop,
        time=c(0,t_max_ODE),
        parms=l_alg_sol)$y
    }
    # print(colSums(matrix(alg_sol,ncol=5))/1e6)
    
    if (any(alg_sol[(n_age+1):length(alg_sol)]>0)) {
      
      if (imm_flow_sim_start_yr>agestr_data_start_yr) {
        inds_to_rem <- 1:((imm_flow_sim_start_yr-agestr_data_start_yr)+1)
        m_cob_death_subset <- m_CoB_deaths_by_age[-inds_to_rem,]
        ann_births_subset <- ann_births_from1950[-inds_to_rem]
      } else {
        m_cob_death_subset <- m_CoB_deaths_by_age
        ann_births_subset <- ann_births_from1950
      }
      
      # RUN DDE
      if (model_type %in% "dde") {
        dde_sol <- matrix(0,nrow=(1/t_step_CoB)*length(imm_flow_sim_start_yr:sim_end_yr),
                          ncol=n_age*5)
        dde_sol[1,] <- sum(pop_struct_CoB_sim_start)*alg_sol/sum(alg_sol)
        # print(round(dde_sol[1,]/1e6,3))
        
        for (t_k in 2:nrow(dde_sol) ) {
          
          if (foi_cob_exp_truthval) {
            if (imm_flow_sim_start_yr+t_k*t_step_CoB<foi_cob_exp_pars$start_yr) {
              foi_coeff <- 1
            } else {
              foi_coeff <- exp(-foi_cob_exp_pars$exp_coeff*(
                (imm_flow_sim_start_yr+t_k*t_step_CoB)-foi_cob_exp_pars$start_yr))
            }
          } else {
            foi_coeff <- 1
          }
          
          # print(eth_name)
          # print(foi_coeff)
          
          deriv_dde <- as.numeric(dde_seir_CoB(
            nonlin_mod_flag=nonlin_flag$CoB,
            t_round = ceiling(t_k*t_step_CoB),
            state_vars = dde_sol[t_k-1,],
            parms = list(
              n_age=n_age, 
              d_age=d_age,
              foi_cob=foi_cob*foi_coeff,
              vect_infness=vect_infness,
              # fitting
              p_F=p_F, 
              sigma_F=sigma_F, 
              sigma_S=sigma_S,
              k_recov=k_recov,
              # TB deaths
              k_TB_death=k_TB_death,
              m_death_rates=m_cob_death_subset,
              birth_rate=ann_births_subset,
              C_M=cont_matr) ) )
          
          dde_sol[t_k,] <- as.numeric(dde_sol[t_k-1,] + t_step_CoB*deriv_dde)
        }
        
        CoB_dyn_sol <- dde_sol[seq.default(1,nrow(dde_sol),1/t_step_CoB),]
      } else {
        ode_sol <- ode(
          y=sum(pop_struct_CoB_sim_start)*alg_sol/sum(alg_sol),
          times=seq(1,length(imm_flow_sim_start_yr:sim_end_yr),t_step_CoB),
          func=ode_seir_CoB,
          parms=list(
            # t_step_CoB=t_step_CoB,
            t_max=nrow(m_cob_death_subset),
            n_age=n_age,
            d_age=d_age,
            foi_cob=foi_cob,
            vect_infness=vect_infness,
            # fitting pars
            sigma_F=sigma_F,
            sigma_S=sigma_S,
            p_F=p_F,
            k_recov=k_recov,
            # biol constants
            k_TB_death=k_TB_death,
            m_death_rates=m_cob_death_subset,
            birth_rate=ann_births_subset,
            C_M=cont_matr,
            nonlin_flag=nonlin_flag$CoB) )[,-1]
        
        CoB_dyn_sol = ode_sol[seq.default(1,nrow(ode_sol),1/t_step_CoB),] # t_step_uk/
      }
      
      # order of variables: 1) S_vect, 2) Ls_vect, 3) Lf_vect, I_vect, R_vect
      m_cob_pop_age_struct <- matrix(
        unlist(lapply(1:n_age, function(x) 
          rowSums(CoB_dyn_sol[,x+(0:4)*n_age]))),
        nrow=nrow(CoB_dyn_sol))
      
      # print(matrix(tail(round(CoB_dyn_sol/1e6,1),1),ncol=5))
      
      # cont matr in the UK
      # C_M_inf_vect_rep <-  rep(c(cont_matr_uk %*% (rep(1,n_age)*vect_infness)),n_dim/n_age)
      # print(round(matrix(C_M_inf_vect_rep,ncol=45)))
      
      # prevalence matrices
      # susceptibles
      S_preval = CoB_dyn_sol[,1:n_age]/m_cob_pop_age_struct
      # latents
      Ls_preval = CoB_dyn_sol[,n_age+(1:n_age)]/m_cob_pop_age_struct
      Lf_preval = CoB_dyn_sol[,2*n_age+(1:n_age)]/m_cob_pop_age_struct
      # I (no I inflow) # I_preval = CoB_dyn_sol[,3*n_age+(1:n_age)]/m_cob_pop_age_struct
      # R prevalence
      R_preval = CoB_dyn_sol[,4*n_age+(1:n_age)]/m_cob_pop_age_struct
      # scale up to 100% given that I preval is 0
      preval_scaling_matr <- 1/(S_preval + Ls_preval + Lf_preval + R_preval)
      # print(class(preval_scaling_matr))
      
      # discrete time-step model for England (Cntr of immigration/arrival)
      df_dom <- matrix(0, 
                       nrow=length(seq.default(imm_flow_sim_start_yr,sim_end_yr,by=t_step_uk)),
                       ncol=2*n_dim )
      # vector of initial values by compartments
      Sdom_vect=Idom_vect=Rdom_vect=Lsdom_vect=Lfdom_vect <- rep(0,n_dim)
      
      if (flag_init_cond) {
        # Ls, Lf
        df_dom[1,1:n_age] <- Ls_preval[1,]*init_cond
      }
      
      # print(dim(K_age_sparse %*% Idom_vect))
      # print(round(rowSums(m_inflow_total_volumes)))
      if (LLH_age_struct$calc) {
        df_tot_pop <- matrix(0,ncol=n_age,nrow=2) # length(census_years)/t_step_uk
        census_t_steps <- c( (census_years[1]-imm_flow_sim_start_yr)/t_step_uk-1, 
                             nrow(df_dom))
        # print(paste0("census_t_steps: ",census_t_steps))
        t_pop_cnt <- 0 } else {
          df_tot_pop <- NA
        }
      
      # preallocate arrays
      # latent_vect <- rep(0,2*n_dim)
      inflow_S_volume=inflow_Ls_volume=inflow_Lf_volume=inflow_R_volume <- rep(0,n_dim)
      # dLsdom_dt <- c(); dLfdom_dt <- c(); dSdom_dt <- c(); dIdom_dt <- c(); dRdom_dt <- c()
      # Sdom_vect <- c(); Lsdom_vect <- c(); Lfdom_vect <- c(); Idom_vect <- c(); Rdom_vect <- c()
      n_tse <- n_dim/n_age
      rep_cont_matr <- rep(c(cont_matr_uk %*% rep(1,n_age)),n_tse)
      # yrs with backgr emigr
      backgr_emigr_range <- (K_emigr_backgr$start_yr:K_emigr_backgr$stop_yr)
      # ageing indices
      rep_zeros_age <- as.numeric(rep(0,n_age+1))
      age_inds_uk <- as.numeric(1:(n_dim-(n_age+1)))
      
      # RUN
      for (t_k in 2:nrow(df_dom) ) {
        # year (rounded)
        t_round <- ceiling(t_k*t_step_uk)
        
        
        ### ### ### ### 
        # INFLOWS
        
        # scaling up immigr flows
        if (flag_imm_scaling$truthval) {
          if ( (imm_flow_sim_start_yr+t_round-1) >= flag_imm_scaling$start_yr) {
            immigr_scaling_vect <- immigr_scaling_const_val
            
          } else {
            immigr_scaling_vect <- 1
          }
        } else {
          immigr_scaling_vect <- 1
        }
        
        m_inflow_yr <- as.numeric(m_inflow_total_volumes[t_round,])
        preval_scaling_matr_yr <- as.numeric(preval_scaling_matr[t_round,])
        rep_zeros <- as.numeric(rep(0,n_dim-n_age))
        
        # S
        inflow_S_volume <- as.numeric(c(
          m_inflow_yr*S_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
        # Ls
        inflow_Ls_volume <- as.numeric(c(
          m_inflow_yr*Ls_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
        # Lf
        inflow_Lf_volume <- as.numeric(c( 
          m_inflow_yr*Lf_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros))
        
        if (nonlin_flag$UK) {
          # R inflow (I inflow cannot enter bc of symptoms)
          inflow_R_volume <- as.numeric(c( 
            m_inflow_yr*R_preval[t_round,]*immigr_scaling_vect*preval_scaling_matr_yr, rep_zeros) )
        }
        
        # background emigration
        if ( (imm_flow_sim_start_yr + t_round-1) %in% backgr_emigr_range ) {
          backgr_emig_rate <- as.numeric(K_emigr_backgr$rate)
        } else {
          backgr_emig_rate <- 0 }
        
        # exp decay of UK FOI
        if (foi_uk_exp_truthval) {
          if (imm_flow_sim_start_yr+t_k*t_step_uk<foi_uk_exp_pars$start_yr) {
            foi_coeff_uk <- 1  } else {
              foi_coeff_uk <- exp(-foi_uk_exp_pars$exp_coeff*(
                (imm_flow_sim_start_yr+t_k*t_step_uk)-foi_uk_exp_pars$start_yr))
            }
        } else {
          foi_coeff_uk <- 1
        }
        
        # use sparse matrices!
        if (nonlin_flag$UK) {
          N_dom <- as.numeric(rowSums(matrix(Sdom_vect+Lsdom_vect+Lfdom_vect+Idom_vect+Rdom_vect,
                                             nrow=n_age)))
          
          if (sum(N_dom,na.rm=T)==0) {
            I_dom_prev <- rep(0,n_age) 
          } else {
            I_dom_prev <- as.numeric(rowSums(matrix(Idom_vect,nrow=n_age))/N_dom)
          }
          new_inf_vector <- as.numeric(foi_coeff_uk*foi_uk*Sdom_vect*rep(c(cont_matr_uk %*% I_dom_prev),n_tse))
        } else {
          new_inf_vector <- as.numeric(foi_coeff_uk*foi_uk*Sdom_vect*rep_cont_matr )
        }
        
        # store total popul
        if (LLH_age_struct$calc) {
          # 2011 2nd quarter, 2020 last quarter
          if (t_k %in% census_t_steps ) {
            # print(paste0("t_k: ",t_k)); print(paste0("t_round: ",t_round))
            t_pop_cnt <- t_pop_cnt+1
            df_tot_pop[t_pop_cnt,] <- as.numeric(N_dom)
          }
        }
        
        # if (t_k<=10) {
        #   print("S"); print(round(sum(Sdom_vect)))
        #   print("Ls"); print(round(sum(Lsdom_vect)))
        #   print("Lf"); print(round(sum(Lfdom_vect)))
        #   print("I"); print(round(sum(Idom_vect)))
        #   print("R"); print(round(sum(Rdom_vect)))
        #   # print(paste0("t_k: ",t_k,", sum: ",sum(round(Rdom_vect,1)))) # ; print()
        #   }
        
        rep_K_death <- as.numeric(rep(K_death_rates_uk[t_round,], n_tse))
        K_emigr_yr <- as.numeric(K_emigr_coeffs[t_round,])
        vect_demogr_terms <- as.numeric(backgr_emig_rate + K_emigr_yr + rep_K_death + 1/d_age)
        
        # time derivs
        dLsdom_dt <- as.numeric( inflow_Ls_volume + 
                                   as.numeric( (1/d_age)*c(rep_zeros_age, Lsdom_vect[age_inds_uk] ) ) -
                                   ( vect_demogr_terms + vect_Ls_progr )*Lsdom_vect + 
                                   (1-p_F)*( new_inf_vector + eps_latent) )
        dLfdom_dt <- as.numeric( inflow_Lf_volume + 
                                   as.numeric( (1/d_age)*c(rep_zeros_age, Lfdom_vect[age_inds_uk] ) ) -
                                   # as.numeric(K_age_sparse %*% Lfdom_vect) 
                                   ( vect_demogr_terms + sigma_F )*Lfdom_vect + 
                                   p_F*(new_inf_vector + eps_latent) )
        # print("dLfdom_dt")
        # print(class(dLfdom_dt))
        
        # S compartment
        dSdom_dt <- as.numeric( inflow_S_volume + 
                                  as.numeric( (1/d_age)*c(rep_zeros_age, Sdom_vect[age_inds_uk] ) ) -
                                  # as.numeric(K_age_sparse %*% Sdom_vect) - 
                                  vect_demogr_terms*Sdom_vect - new_inf_vector )
        
        if (nonlin_flag$UK) {
          # I compartment
          dIdom_dt <- as.numeric( 
            # as.numeric(K_age_sparse %*% Idom_vect) - 
            as.numeric( (1/d_age)*c(rep_zeros_age, Idom_vect[age_inds_uk] ) ) -
              vect_demogr_terms*Idom_vect +
              (sigma_F*Lfdom_vect + vect_Ls_progr*Lsdom_vect) -
              k_recov_uk_scale*k_recov*Idom_vect )
          # R compartment
          dRdom_dt <- as.numeric( inflow_R_volume + 
                                    # as.numeric(K_age_sparse %*% Rdom_vect) -
                                    as.numeric( (1/d_age)*c(rep_zeros_age, Rdom_vect[age_inds_uk] ) ) -
                                    vect_demogr_terms*Rdom_vect + k_recov_uk_scale*k_recov*Idom_vect )
        }
        
        # increment
        Sdom_vect <- as.numeric( Sdom_vect + t_step_uk*dSdom_dt )
        Lsdom_vect <- as.numeric(Lsdom_vect + t_step_uk*dLsdom_dt )
        Lfdom_vect <- as.numeric(Lfdom_vect + t_step_uk*dLfdom_dt )
        # assign
        df_dom <- update_df_dom(df_dom, t_k, t_step_uk, c(dLsdom_dt,dLfdom_dt))
        # print(class(dLfdom_dt))
        
        if (nonlin_flag$UK) {
          Idom_vect <- as.numeric(Idom_vect + t_step_uk*c(dIdom_dt) )
          Rdom_vect <- as.numeric(Rdom_vect + t_step_uk*c(dRdom_dt) )
        }
      }
      
      # print(colSums(df_dom[seq.default(1,nrow(df_dom),1/t_step_uk),]))
      # print(dim(CoB_dyn_sol))
      
      # OUTPUT
      list("CoB_dyn_sol"=CoB_dyn_sol,
           "df_dom"=df_dom[seq.default(1,nrow(df_dom),1/t_step_uk),],
           "df_tot_pop"=df_tot_pop)
    } else {
      list("CoB_dyn_sol"=NA, "df_dom"=NA )
    } # R0>1
    
  })
}


# init_guess_exp <- list(
#   exp(-(0:(n_age-1))*foi_cob*scaling_fact_initguess[1]),     # S
#   1 - exp(-(0:(n_age-1))*foi_cob*scaling_fact_initguess[2]), # Ls
#   rep(foi_cob*scaling_fact_initguess[3],n_age),              # Lf
#   rep(foi_cob*scaling_fact_initguess[4],n_age),              # I
#   1 - exp(-(0:(n_age-1))*foi_cob*scaling_fact_initguess[5])) # R
# # proportions should sum to 1 for all age groups
# k_pop_norm <- unlist(lapply(1:n_age, 
#         function(k) sum(unlist(lapply(init_guess_exp, function(x) x[k])) )))
# # print(unlist(lapply(1:n_age, function(k) sum(unlist(lapply(init_guess_exp, function(x) x[k]))))))
# init_guess_exp <- lapply(init_guess_exp, function(x) x/k_pop_norm)
#
#
# matrix(NA,nrow = (1/t_step_CoB)*length(imm_flow_sim_start_yr:sim_end_yr), ncol=n_age*5)
      # matrix(NA,ncol=2*n_dim,nrow=length(seq.default(imm_flow_sim_start_yr,sim_end_yr,by=t_step_uk)))
      # message(paste0("R0<1 (initial state) for ",eth_name))

#   if (CoB_model_type %in% "ode") {
    # CoB_dyn_sol <- ode(y=sum(pop_struct_CoB_sim_start)*alg_sol/sum(alg_sol),
    #       times=1:length(imm_flow_sim_start_yr:sim_end_yr),
    #       func=deriv_seir_CoB_ODE,
    #  parms=list(n_age=n_age,
    #             d_age=d_age,
    #             foi_cob=foi_cob,
    #             vect_infness=vect_infness,
    #             # fitting pars
    #             sigma_F=sigma_F,
    #             sigma_S=sigma_S,
    #             p_F=p_F,
    #             k_recov=k_recov,
    #             # biol constants
    #             k_TB_death=k_TB_death,
    #             m_death_rates=m_cob_death_subset,
    #             birth_rate=ann_births_subset,
    #             C_M=cont_matr) )[,-1]
# } else {
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# run JOINT MODEL for a selected ethnic group ------ 
# (no need to specify list explicitly)

# if (F) {
# fcn_single_run_joint_ode_dde_model <- function(fit_params,sel_eth,joint_pars,
#                                                list_cntr_spec_pars,l_vect_foi) {
#   
#   run_joint_ode_dde_model(l_pop_params=list(
#     # universal params
#     t_step_uk=1,
#     n_dim=joint_pars$n_dim,
#     d_age=joint_pars$d_age,
#     n_age=joint_pars$n_age,
#     k_TB_death=joint_pars$k_TB_death,
#     CoB_pop_start_year=joint_pars$CoB_pop_start_year,
#     sim_end_yr=joint_pars$sim_end_yr,
#     imm_flow_sim_start_yr=joint_pars$imm_flow_sim_start_yr,
#     n_switch_yr=joint_pars$n_switch_yr,
#     n_init_infect=1e3,
#     K_age=joint_pars$K_age,
#     # country-INDEPENDENT fitting params
#     p_F=fit_params$p_F,
#     sigma_S=fcn_create_progr_vect_matr(l_params=fit_params,
#                                        default_params=joint_pars)$sigma_S_vals,
#     sigma_F=fit_params$sigma_F,
#     k_recov=fit_params$k_recov,
#     k_recov_uk_scale=fit_params$k_recov_uk_scale,
#     # country-SPECIFIC fitting (FOI) params
#     foi_cob=fit_params$foi_cob[[sel_eth]],
#     vect_foi=l_vect_foi,
#     # country-specific demogr/FOI params
#     cont_matr=list_cntr_spec_pars[[sel_eth]]$cont_matr, 
#     death_rate_1950=list_cntr_spec_pars[[sel_eth]]$death_rate_1950,
#     K_death=list_cntr_spec_pars[[sel_eth]]$K_death,
#     m_CoB_deaths_by_age=list_cntr_spec_pars[[sel_eth]]$m_CoB_deaths_by_age,
#     ann_births_before_1950=list_cntr_spec_pars[[sel_eth]]$ann_births_before_1950,
#     ann_births_from_1950=list_cntr_spec_pars[[sel_eth]]$ann_births_from_1950,
#     m_inflow_total_volumes=list_cntr_spec_pars[[sel_eth]]$m_inflow_total_volumes,
#     CoB_pop_dyn=list_cntr_spec_pars[[sel_eth]]$CoB_pop_dyn,
#     K_emigr=list_cntr_spec_pars[[sel_eth]]$K_emigr,
#     # functions of fitting params
#     K_progr_slow=fcn_create_progr_vect_matr(l_params = fit_params,
#                                 default_params=joint_pars)$K_progr_slow,
#     K_progr_fast=fcn_create_progr_vect_matr(l_params = fit_params,
#                                 default_params = joint_pars)$K_progr_fast,
#     # use an initial value for 1975 in the UK?
#     flag_init_cond=joint_pars$init_cond,
#     init_cond=list_cntr_spec_pars[[sel_eth]]$init_cond_1975)  )
#   
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### convert output matrix (domestic prevalence of Ls/Lf) to dataframe ----

fcn_matrix_to_df_incid_age_tfrom_imm <- function(model_output,
                                                 default_params,
                                                 age_levels,
                                                 new_params)  {
  
  # if (is.null(default_params$epsilon)) {default_params$epsilon <- 0}
    
  with(default_params, lapply(1:2, function(n)
matrix(c(t(model_output[,seq_len(ncol(model_output)/2)*c(1,-1)[n] ])),
      ncol=default_params$n_age,byrow=T) %>%
  data.frame() %>%
  mutate(n_tse=rep(1:(n_dim/n_age),max_t_fromimmigr+1),
         L_type=grep("L",var_types,value=T)[n],
         time=rep(0:(max_t_fromimmigr),each=n_dim/n_age),
         year=time+imm_flow_sim_start_yr) ) %>% 
      bind_rows() ) %>%
  pivot_longer(!c(n_tse,L_type,time,year),names_to = "age_br") %>%
  mutate(age_br=as.numeric(gsub("X","",age_br))) %>%
  rename(preval=value) %>%
  mutate(age_br=as.numeric(gsub("X","",age_br)),
        age=factor(age_levels[age_br],levels=age_levels),
        value=ifelse(grepl("Ls",L_type),
                        preval*new_params$sigma_S[age_br], # 
                        preval*new_params$sigma_F) ) #  + default_params$epsilon/2
  
}


  # age_upp_lim <- default_params$max_agelim
  # age_res <- default_params$d_age
  # model_output %>% data.frame() %>% 
  #   mutate(time=row_number(), # *joint_params$t_step_uk,
  #          year=time+default_params$imm_flow_sim_start_yr-1) %>%
  #   pivot_longer(!c(time,year)) %>% # 
  #   mutate(var_num=as.numeric(gsub("X","",name)) - 
  #            ifelse(as.numeric(gsub("X","",name)) <= default_params$n_dim,0,1)*default_params$n_dim,
  #          n_t_imm=ceiling(var_num/(default_params$n_age))*age_res,
  #          agegroup=var_num %% (age_upp_lim/age_res),
  #          agegroup=ifelse(agegroup==0,age_upp_lim/age_res,agegroup),
  #          age_val=agegroup*age_res,
  #          n_tse=ceiling(n_t_imm/age_res)*age_res,
  #          age_br=ceiling(age_val/age_res),
  #          L_type=ifelse(as.numeric(
  #            gsub("X","",name))<=default_params$n_dim,"L_s","L_f"),
  #          # convert prevalence to incidence - consider time steps too!!
  #          value=ifelse(as.numeric(gsub("X","",name))<=default_params$n_dim,
  #                       value*new_params$sigma_S[agegroup],
  #                       value*new_params$sigma_F)) %>%
  #   relocate(value,.after=last_col() ) %>%
  #   group_by(time,year,n_tse,age_br,L_type) %>%
  #   summarise(value=sum(value)) %>%
  #   mutate(age=paste0("[",(age_br-1)*age_res,",",age_br*age_res,")"),
  #          age_br=ifelse(age_br>(age_upp_lim/age_res-1),age_upp_lim/age_res,age_br),
  #          age=ifelse(age_br>=age_upp_lim/age_res,paste0(age_upp_lim-age_res,"+"),age),
  #          age=factor(age,levels=unique(age)))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# check if fast emigr duration in joint_params and 
# emigration matrices in l_cntr.. are consistent

# fcn_check_set_fast_emigr_matr <- function(joint_pars,l_cntr_spec) {
#   
#   
#   if ( with(joint_pars,fast_emigr_dur/d_age !=
#             (min(which(diag(l_cntr_spec$India$K_emigr)==0))-1)/n_age) ) {
#     
#     print("current: ")
#     print(with(joint_pars, c(fast_emigr_dur/d_age,
#                (min(which(diag(l_cntr_spec$India$K_emigr)==0))-1)/n_age)*d_age))
#     
#     for (k_ct in names(l_cntr_spec)) {
#       k_em_vals <- with(joint_pars, unlist(lapply(1:length(age_rep_struct), function(x) 
#                         rep(-(1-l_cntr_spec[[k_ct]]$immigr_agedistrib_aggr$lt_prop^(
#                           1/fast_emigr_dur))[x], age_rep_struct[x]) )))
#       # ST emigration rates
#       #  # diag(l_cntr_spec[[k_ct]]$K_emigr)[1:n_age],
#       diag(l_cntr_spec[[k_ct]]$K_emigr)[
#         with(joint_pars,
#              seq_len(n_age*fast_emigr_dur/d_age))] <- with(joint_pars,
#                rep(k_em_vals, fast_emigr_dur/d_age) ) 
#       # 0s for years after
#       diag(l_cntr_spec[[k_ct]]$K_emigr)[
#         with(joint_pars,setdiff(seq_len(n_dim),
#                                 seq_len(n_age*fast_emigr_dur/d_age)) )] <- 0
#     }
#     
#     print("new: ")
#     print(with(joint_pars, c(fast_emigr_dur/d_age,
#                (min(which(diag(l_cntr_spec$India$K_emigr)==0))-1)/n_age)*d_age))
#     
#   } else {
#     print("duration settings consistent:")
#     
#     for (k_ct in names(l_cntr_spec)) {
#       k_em_vals <- with(joint_pars, unlist(lapply(1:length(age_rep_struct), function(x) 
#     rep(-(1-l_cntr_spec[[k_ct]]$immigr_agedistrib_aggr$lt_prop^(1/fast_emigr_dur))[x], 
#       age_rep_struct[x]) )) )
#       if (!identical(with(joint_pars,
#                rep(k_em_vals, fast_emigr_dur/d_age) ) , 
#                   diag(l_cntr_spec[[k_ct]]$K_emigr)[
#         with(joint_pars,
#              seq_len(n_age*fast_emigr_dur/d_age))])) {
#     print("rates not consistent w/ ST emigr duration - adjusting...")
#       diag(l_cntr_spec[[k_ct]]$K_emigr)[
#         with(joint_pars,
#              seq_len(n_age*fast_emigr_dur/d_age))] <- with(joint_pars,
#                rep(k_em_vals, fast_emigr_dur/d_age) ) 
#       } else { 
#         print("rates consistent w/ ST emigr duration") }
#     }
#     
#     print(with(joint_pars, c(fast_emigr_dur/d_age,
#                (min(which(diag(l_cntr_spec$India$K_emigr)==0))-1)/n_age)*d_age))
#   }
#   l_cntr_spec
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign values and create named fitting param vector -----------------

fcn_named_param_vect <- function(vals,fit_param_names) {

  setNames( vals, unlist(lapply(fit_param_names,
                  function(x) if (grepl("foi_cob|foi_uk",x)) {
                    rep(x,4)} else {x}) ) )
  
  
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# RUN simuls for all ethnic groups ---------------------
# with joint params + cntr specific params

fcn_calc_joint_params_all_groups <- function(joint_params,
                                             fit_params,
                                             model_type=NA,
                                             list_foi_estimates=NA,
                                             list_cntr_spec_params,
                                             list_data,
                                             flag_reshape,
                                             nonlin_flag=NA,
                                             LLH_age_struct=NA) {
  
  if (all(is.na(unlist(nonlin_flag)) )) { nonlin_flag <- joint_params$nonlin_flag }
  if (all(is.na(unlist(LLH_age_struct)) )) { LLH_age_struct <- joint_params$LLH_age_struct }
  
  if (is.na(model_type)) { model_type=joint_params$CoB_model_type }
  list_ets_all_cntrs <- list_data$l_ets_plot_multi_cntr
  ethn_names <- names(list_ets_all_cntrs)
  
  if (any(names(joint_params$fixed_param_vals) %in% names(fit_params))) {
    common_pars <- intersect(names(fit_params),
                             names(joint_params$fixed_param_vals) )
    joint_params$fixed_param_vals[common_pars] <- fit_params[common_pars]
  }
    
  fit_params <- c(fit_params[joint_params$fit_param_names],
                  joint_params$fixed_param_vals) 
  # RUN
  list_incid_age_tfrom_imm <- list()
  
  for (x in ethn_names) {
    sel_eth_group=x
    # message(x)
    
    # reassign force of infection scaling
    if (!is.na(list_foi_estimates)) {
    if (length(list_foi_estimates[[sel_eth_group]])>1)  {
      # this is just the trend, so normalise by first element
    vect_foi = list_foi_estimates[[sel_eth_group]]/
      list_foi_estimates[[sel_eth_group]][1]
    if ( any(grepl("foi_exp",names(fit_params))) & 
         !any(is.na(fit_params$foi_exp_last_yrs)) & 
         !any(unlist(lapply(fit_params$foi_exp_last_yrs,is.null)))) {
      vect_foi[with(fit_params,(length(vect_foi)-5):length(vect_foi))]=
        with(fit_params, tail(vect_foi,6)*(foi_exp_last_yrs[[x]]^(1:6)))
    }
    } else {
      vect_foi = list_foi_estimates[[sel_eth_group]]
    }
    }
        
      list_sols <- fcn_single_run_joint_alg_dde_model(fit_params = fit_params,
                                                      sel_eth = sel_eth_group,
                                                      joint_pars = joint_params,
                                                      list_cntr_spec_pars = list_cntr_spec_params,
                                                      l_vect_foi = NA,
                                                      nonlin_flag=nonlin_flag)
    
    ##########################
    # create dataframe of incident cases
    if (!is.null(list_sols) & !is.null(dim(list_sols$df_dom))) {
      
    if (flag_reshape) {
    list_incid_age_tfrom_imm[[sel_eth_group]][["result"]] <- fcn_matrix_to_df_incid_age_tfrom_imm(
      model_output=list_sols$df_dom,
      default_params = joint_params,
      age_levels=levels(list_ets_all_cntrs[[sel_eth_group]]$df_ets_plot$age),
      new_params = with(fit_params,list(sigma_S=slowprogr_baseval*exp(
                            slow_progr_expdep*(0:(joint_params$n_age-1)) ),
                          sigma_F=sigma_F)) )
    } else {
      list_incid_age_tfrom_imm[[sel_eth_group]][["result"]]=list_sols$df_dom
            }
    
    ### ### ### ### ### ### ### ### ###
    
    # CALCULATE LIKELIHOOD
    list_incid_age_tfrom_imm[[sel_eth_group]][["LLH"]] <- fcn_calc_log_llh(
      list_sol = list_sols,
      list_ets = list_ets_all_cntrs[[sel_eth_group]],
      list_data = list_data, # l_prev_data # TB_predict
      joint_pars=joint_params,
      new_params = with(fit_params,list(sigma_S=slowprogr_baseval*exp(
                            slow_progr_expdep*(0:(joint_params$n_age-1))),
                        sigma_F=sigma_F,
                        sel_eth_group=sel_eth_group )),
      LLH_age_struct=LLH_age_struct)
    
    } else {
      # if initial state was 0 infections
      list_incid_age_tfrom_imm[[sel_eth_group]][["result"]]=NA
      list_incid_age_tfrom_imm[[sel_eth_group]][["LLH"]]=NA
      
    }
    
    }   # END of LOOP
  
  # list_incid_age_tfrom_imm$nonlin_flag <- nonlin_flag
  
  list_incid_age_tfrom_imm
  
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# calculate log-likelihood vs ETS data --------------------------

fcn_calc_log_llh <- function(list_sol,
                             list_ets,
                             list_data,
                             joint_pars, # ,
                             new_params,
                             LLH_age_struct=NA) {
  # print(new_params$sigma_S)
  n_age <- joint_pars$n_age
  
  l_prev_data <- list_data$TB_predict
  ets_data_yrs <- unique(list_ets$df_ets_plot$year)
  tb_predict_data_yrs <- l_prev_data$TB_predict$test_years
  prev_data_yrs <- unique(l_prev_data$positivity$yearoftest) - joint_pars$agestr_data_start_yr
  # sim_sel_yrs <- ets_data_yrs 
  
  # prevalence data
  prev_data <- l_prev_data[[grep("(?=.*yr)(?=.*df)",names(l_prev_data),perl=T)]] %>% 
    filter(ethnicity %in% new_params$sel_eth_group)
  
  # simulated preval
  m_cob_pop_age_struct <- matrix(unlist(lapply(1:n_age, function(x) 
                    		rowSums(list_sol$CoB_dyn_sol[,x+(0:4)*n_age]))),
								          nrow=nrow(list_sol$CoB_dyn_sol))
  
  Ls_preval <- (list_sol$CoB_dyn_sol[,n_age+(1:n_age)]/m_cob_pop_age_struct)[
                      prev_data_yrs,prev_data$age_bracket]
  Lf_preval <- (list_sol$CoB_dyn_sol[,2*n_age+(1:n_age)]/m_cob_pop_age_struct)[
                      prev_data_yrs,prev_data$age_bracket]
  sim_preval <- Ls_preval + Lf_preval
  
  # LLHs
  LLH_preval_dbinom <- sum(unlist(lapply(1:nrow(sim_preval), function(x)
      sum(dbinom(x=round(prev_data$n_pos),
                size=round(prev_data$n_test), 
                prob=sim_preval[x,],log=T)) )))
  
  if (any(is.nan(LLH_preval_dbinom))) {
    # print(sim_preval[x,is.nan(LLH_preval_dbinom)])
    print("NaN in binom LLH for prevalence")
  }

  # if (is.null(joint_pars$epsilon)) {joint_pars$epsilon <- 0}
  matrix_model <- fcn_reshape_modeloutput_matrix(
    model_output=list_sol$df_dom, 
    param_list=list( n_dim=joint_pars$n_dim, 
                     n_age=joint_pars$n_age,
                     sigma_S=new_params$sigma_S,
                     sigma_F=new_params$sigma_F),
    row_inds=list_ets$ets_row_inds)
  # ,epsilon=joint_pars$epsilon
  
  # print(dim(matrix_model))
  if (!is.null(dim(matrix_model))) {
  # LIKELIHOOD CALCULATION
  ets_array <- c(as.matrix(
    ( list_ets$matr_ets %>% 
        filter(n_tse <= joint_pars$max_t_fromimmigr/joint_pars$d_age))[,-(1:2)] ) )
  # some cells in the data are NA, these shld be removed
  valid_inds <- !is.na(ets_array) & c(matrix_model)!=0
  if (sum(valid_inds,na.rm = T)>0) {
  LOG_LLH_VAL = dpois(x=ets_array[valid_inds], 
                      lambda=c(matrix_model)[valid_inds], log=T)
  } else {LOG_LLH_VAL = NA}
  } else {
    LOG_LLH_VAL = NA 
  }
  
  if (with(LLH_age_struct,LLH & calc)) {
    LLH_pop_age_struct <- dpois(
          x=round( (list_data$l_ONS_data$ons_2011_2021_eth_age %>% 
                  filter(ethn %in% new_params$sel_eth_group) )$value),
          lambda=c(t(list_sol$df_tot_pop)),log=T)
  } else { LLH_pop_age_struct <- 0 }
  
  # print(sum(LOG_LLH_VAL)) #  print(LLH_preval_dbinom)
  return( sum(LOG_LLH_VAL) + LLH_preval_dbinom + sum(LLH_pop_age_struct) )

}


# sum(LOG_LLH_VAL[!is.infinite(LOG_LLH_VAL)],na.rm=T)
# print( which(!valid_inds) )
#
# return(list("ets_array"=ets_array[!is.na(ets_array)],
#             "model_array"=c(matrix_model)[!is.na(ets_array)],
#             "LOG_LLH_VAL"=LOG_LLH_VAL))

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# Generate Latin Hypercube Samples + scale and integer-only options

fcn_LHS_datafr <- function(n_samples,
                        param_ranges,
                        param_int) {
# Rescale continuous variables
lhs_scaled <- randomLHS(n_samples, length(param_ranges))
colnames(lhs_scaled) <- names(param_ranges)
for (k_par in 1:length(param_ranges)) {
  lhs_scaled[,names(param_ranges)[k_par]] <- lhs_scaled[,names(param_ranges)[k_par]]*(
                   param_ranges[[k_par]][2]-param_ranges[[k_par]][1])+param_ranges[[k_par]][1]
  if (names(param_ranges)[k_par] %in% param_int) {
    lhs_scaled[,names(param_ranges)[k_par]] <- round(
      lhs_scaled[,names(param_ranges)[k_par]])
  }
}

# Convert to data frame with proper column names
df_lhs <- as.data.frame(lhs_scaled)
df_lhs
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# function to use metrop algorithm to get posterior probabilities

# if (F) {
# fcn_calc_joint_all_groups_LLH <- function(joint_params,
#                                           list_cntr_spec_params,
#                                           list_ets_all_cntrs,
#                                           fit_params_array,
#                                           names_fit_params_array,
#                                           flag_reshape=F) {
#   
#   names(fit_params_array) <- names_fit_params_array
#   ll = c( fit_params_array[setdiff(names_fit_params_array,names(list_cntr_spec_params))],
#           foi_cob=list(fit_params_array[names(list_cntr_spec_params)]) )
#   ll$foi_cob = as.list(ll$foi_cob)
#   
#   # CALC
#   xx = fcn_calc_joint_params_all_groups(
#     joint_params=joint_params,
#     fit_params=ll,
#     list_cntr_spec_params=list_cntr_spec_params,
#     list_ets_all_cntrs=list_ets_all_cntrs,
#     flag_reshape=F)
#   
#   sum(unlist(lapply(names(xx), function(x_n) xx[[x_n]]$LLH)))
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### CAP some params to avoid nonsensical values ------------------

if (F) {
fcn_cap_fit_pars <- function(joint_params,list_mcmc_loop,list_int_mcmc,slowprogr_max) {
  
  # p_F (cannot be <0 or >1)
  if (list_int_mcmc$proposedx[names(list_int_mcmc$currentx) %in% "p_F"]>1) {
    message("p_F exceeds 1, scale down")
    list_int_mcmc$proposedx[names(list_int_mcmc$currentx) %in% "p_F"]=
      list_mcmc_loop$priors$param_upper_lims["p_F"] 
  }
  
  # slow_progr_expdep
  if (list_int_mcmc$proposedx[names(list_int_mcmc$currentx) %in% "slow_progr_expdep"] >
      list_mcmc_loop$priors$param_upper_lims["slow_progr_expdep"] ) {
    message("slow_progr_expdep too high")
    list_int_mcmc$proposedx[names(list_int_mcmc$currentx) %in% "slow_progr_expdep"] = 
      list_mcmc_loop$priors$param_upper_lims["slow_progr_expdep"]
  }
  
  # foi_cob
  foi_crit_T <- list_int_mcmc$proposedx[grepl("foi_cob",names(list_int_mcmc$currentx))] > 
    list_mcmc_loop$priors$param_upper_lims[
      grepl("foi_cob",names(list_mcmc_loop$priors$param_upper_lims))]
  if ( any( foi_crit_T ) ) {
    
    message(paste0("FOI too high: ",
             paste0(gsub("foi_cob.","",
               grep("foi", list_mcmc_loop$fit_col_names, value = TRUE)),
                    collapse=",") )  )
    
    list_int_mcmc$proposedx[grep("foi_cob", names(list_int_mcmc$proposedx))][
      list_int_mcmc$proposedx[grep("foi_cob", names(list_int_mcmc$proposedx))] > 
        list_mcmc_loop$priors$param_upper_lims[
          grepl("foi_cob",names(list_mcmc_loop$priors$param_upper_lims))] ] = 
      list_mcmc_loop$priors$param_upper_lims[
        grepl("foi_cob",names(list_mcmc_loop$priors$param_upper_lims))]
  }
  
  # foi_exp_last_yrs
  if ( any(list_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(list_int_mcmc$currentx))] > 
           list_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"]) ) {
    list_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(list_int_mcmc$currentx))][
      list_int_mcmc$proposedx[grepl("foi_exp_last_yrs",names(list_int_mcmc$currentx))] > 
        list_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"]] = 
      list_mcmc_loop$priors$param_upper_lims["foi_exp_last_yrs"]
  }
  
  # max of slow progression should not be larger than ...
  if ( max(list_int_mcmc$proposedx["slowprogr_baseval"]*exp(
    with(joint_params,(1:n_age)-1)*list_int_mcmc$proposedx["slow_progr_expdep"]) ) > slowprogr_max) {
    
    message(paste0("scale down baseline sigma_S (",list_int_mcmc$k_iter,")"))
    ### 
    list_int_mcmc$proposedx["slowprogr_baseval"] = list_int_mcmc$proposedx["slowprogr_baseval"]*(
      0.5/max(list_int_mcmc$proposedx["slowprogr_baseval"]*exp(
        with(joint_params,(1:n_age)-1)*list_int_mcmc$proposedx["slow_progr_expdep"]) ) )
  }
  
  # no parameter shld be <0
  # list_int_mcmc$proposedx[list_int_mcmc$proposedx<0] = 1/1e5
  
  return(list_int_mcmc)
  
}

}
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# name for file to store mcmc results --------------------------

fcn_mcmc_filename <- function(foldername=NA,
                                 list_mcmc_loop,
                                 list_pars,
                                 list_foi_estimates=NA,
                                 filetype) {
  
  if (is.na(foldername)) {foldername <- list_mcmc_loop$folder_path}
  geogr_name_map <- c("India"="IND",
                   "Pakistan"="PAK",
                   "Bangladesh"="BGD",
                   "Sub_Saharan_Africa"="SSAfr")
  
  # foi_uk_names <- paste0(names(list_mcmc_loop$priors$means$foi_uk),"_uk")
  all_par_names <- with(list_mcmc_loop,c(names(priors$means)[!grepl("foi",names(priors$means))],
                names(priors$means$foi_cob),  
                names(list_mcmc_loop$priors$means$foi_uk)))
  # print(all_par_names)
  joint_pars <- list_pars$joint
  
  full_filename <- gsub(":|\\[|\\]","",
    gsub("\\[yr,rate,age,tse\\]|,{2,}", ",",with(list_mcmc_loop,
    paste0( foldername, # foldername,"foi_",foi_sel_opt,
         paste0(
    # fitting parameters
           c(paste0(gsub("_|_progr|progr|val|dep","", 
             unlist(lapply(all_par_names, 
                function(x) ifelse(grepl("India|Pakis|Bangl|Afric",x),
                 geogr_name_map[x],x) )) ),
                        signif(unlist(priors$means),digits=2))), collapse="_" ), "_",
    # other parameters
    paste0(
      paste0(
      gsub("_|r_baseval","",names(joint_pars$fixed_param_vals)),
    unlist(joint_pars$fixed_param_vals)),collapse=","),
         ifelse(joint_pars$flag_imm_scaling$truthval,
                paste0("inflowscale",joint_pars$flag_imm_scaling$start_yr),
                ""), "_",
    # ifelse(list_mcmc_loop$l_covar$block_covar,
    #   "noFOIcovar","FOIcovar"),"_",
                 # paste0("pre1975imm",unique(unlist(joint_pars$assumed_imm_flow))),
                ifelse(any(unlist(lapply(list_pars$cntr_spec, 
                  function(x) {  any(x$backgr_emig$rate>0) }))),
                        gsub("[- ]", "_",
                          fcn_backgr_emig_string(list_par=list_pars) ) ,""),
                with(joint_pars,ifelse(flag_imm_scaling$truthval,
                  paste0("_imm.scale",flag_imm_scaling$start_yr), "")), 
            ".",filetype)) ) )
          # with(joint_pars,ifelse(fast_emigr_pre2004_manual,
          # paste0(",pre2004em",fast_emigr_pre2004_scalefact),"")),"_",
  full_filename <- gsub(",\\.",".",gsub(",_","",full_filename) )
  
  return(full_filename)
}

# ifelse(length(unique(joint_pars$vect_infness))==1,
#   "infUnif",",infAgedep"),"_",
# paste0("tSTem",joint_pars$fast_emigr_dur),

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot ESS for MCMC

fcn_plot_ess <- function(df_mcmc,
                    list_mcmc,
                    joint_params,
                    ylab_text="ESS (prop of chain length)",
                    n_step_val=10,
                    y_int_val=0.1,
                    max_prop=0.9) {

with(list(n_step=n_step_val,
          n_r=nrow(df_mcmc)-list_mcmc$n_burn_in), 
lapply(0:(max_prop*n_r/n_step), function(x)
effectiveSize(as.mcmc(
  df_mcmc[-(1:((x+1)*n_step+list_mcmc$n_burn_in)),
                  list_mcmc$fit_col_names])) ) %>%
  bind_rows() %>% 
  mutate(n_it=row_number()*n_step) %>%
  pivot_longer(!n_it) %>%
  mutate(value_prop=value/(nrow(df_mcmc)-list_mcmc$n_burn_in),
        name=fcn_shorten_geogr_names(your_string = name)) %>%
ggplot(aes(x=n_it,y=value_prop)) + facet_wrap(~name,scales="free_y") +
  geom_line() + ylab(ylab_text) + 
  geom_hline(yintercept=y_int_val,linetype="dashed",color="red") +
  scale_y_continuous(limits=c(0,NA)) +
  ggtitle(paste0(nrow(df_mcmc)," iters")) +
  theme_bw() + joint_params$standard_theme )
  
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# autocorrel plot

fcn_plot_autocorr_mcmc <- function(l_mcmc,
  joint_params,  
  color_vals=c("joint"="black",
      "India"="red",
      "Pakistan"="darkorange",
      "Bangladesh"="violet",
      "Sub_Saharan_Africa"="blue")) {
  # df_mcmc_params
lapply(l_mcmc$fit_col_names, function(x)
          as.numeric((acf(
            l_mcmc$df_mcmc_params[-(1:l_mcmc$n_burn_in),x],plot=F))$acf)) %>%
  bind_cols() %>% setNames(l_mcmc$fit_col_names) %>%
  mutate(n_lag=row_number()) %>%
  pivot_longer(!n_lag) %>%
  mutate(categ=case_when(
                  grepl("foi_uk",name) ~ "foi_uk",
                  grepl("foi_cob",name) ~ "foi_cob",
                  .default=name),
        type=ifelse(grepl("foi",name),
              gsub("foi_uk.|foi_cob.","",name),"joint")) %>%
ggplot(aes(x=n_lag,y=value,color=type)) + 
  facet_wrap(~categ) +
  geom_line() + 
  geom_hline(yintercept=0,linewidth=1/2,linetype="dashed") +
  scale_color_manual(values = color_vals) +
  labs(color="",caption=gsub("(foi_(cob|uk)\\.IND)", "\n\\1", 
                      l_mcmc$param_caption,perl=T)) +
  theme_bw() + joint_params$standard_theme + 
    theme(legend.position = "top")
  
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT
fcn_caterpillar_plot <- function(datafr_mcmc,
                          list_mcmc,
                          joint_params,
                          cntr_names,
                          plot_opts) {
  
  filter_vars <- c(grep("foi_cob|foi_uk",joint_params$fit_param_names,value=T,invert=T), 
                  paste0(grep("foi_cob",joint_params$fit_param_names,value=T),".",cntr_names),
                  paste0(grep("foi_uk",joint_params$fit_param_names,value=T),".",cntr_names),
                  paste0("LLH.",cntr_names))
  # print(filter_vars)
  
df_caterpillar <- datafr_mcmc[-(1:list_mcmc$n_burn_in),] %>%
    select(!contains("LLH_sum")) %>% 
    select(!contains("prior")) %>%
    mutate(n_it=row_number()) %>%
    pivot_longer(!c(n_it,post_LLH)) %>% # post_LLH,
    filter(name %in% filter_vars) %>%
    mutate(type=ifelse(grepl("LLH|foi_cob|foi_uk",name),gsub("\\..*$", "",name),name),
           ethn=factor(ifelse(grepl("foi_cob|foi_uk|LLH",type),
                                gsub(".*\\.", "", name),"JOINT"), # 
                       levels=c("JOINT",cntr_names )) ) 
    
  # print(df_caterpillar[,c("name","type","ethn")] %>% unique())
  # print(unique(df_caterpillar$ethn))
  
      # type=ifelse(grepl("foi_cob",name),"foi_cob",name),
      # type=factor(type,levels=type), 
      # [!grepl("foi_cob",list_mcmc$fit_col_names)]
      # c("LLH", joint_params$fit_param_names) 

  if (!plot_opts$show_LLH) {
    df_caterpillar <- df_caterpillar %>%
      filter(!type %in% "LLH") }

if (plot_opts$mean_norm) {
    df_caterpillar <- df_caterpillar %>%
  group_by(name) %>%
  mutate(mean_val=mean(value),
         value=value/ifelse(grepl("LLH",type),1,mean_val) )
    
    df_caterpillar_means <- df_caterpillar %>%
                group_by(name) %>%
                summarise(
                  type=unique(type),
                  mean_vals=unique(mean_val),
                  y_min=1) %>%
      rowwise() %>%
      mutate(y_min=y_min + 
          case_when(grepl("foi_cob",name) ~ (grep(gsub("foi_cob\\.","",name),cntr_names )-2)/10,
                    grepl("foi_uk",name) ~ (grep(gsub("foi_uk\\.","",name),cntr_names )-2)/10,
            .default = 0) )
      # print(df_caterpillar_means)
  }

# print(df_caterpillar[1:13,])

p <- df_caterpillar %>%
ggplot(aes(x=n_it,y=value,group=name,color=ethn)) + 
    facet_wrap(~type,scales="free_y") +
    geom_line(linewidth=1/3,alpha=1/2) + 
    xlab("") + 
    labs(caption=gsub(
            "foi_cob.IND","\nfoi_cob.IND",
            gsub("foi_uk.IND","\nfoi_uk.IND",
            gsub("foi_exp_last_yrs.India","\nfoi_exp_last_yrs.India",
            list_mcmc$param_caption))),color="") +
    scale_color_manual(values=c("JOINT"="black",
      "India"="red",
      "Pakistan"="darkorange",
      "Bangladesh"="violet",
      "Sub_Saharan_Africa"="blue")) +
    scale_size_manual(values=c(0,1)) + 
    ylab("") + theme_bw() + 
    joint_params$standard_theme + theme(legend.position="top")

if (plot_opts$geom_point) {
  p <- p + geom_point( # aes(x=n_it,y=value,group=name,color=ethn),
                  alpha=1/2,shape=21,show.legend=F)
}

if (plot_opts$mean_norm) {
p <- p + 
  geom_text(data=df_caterpillar_means,
      aes(x=nrow(df_caterpillar)/50,
          y=y_min,group=1,
         label=paste0("μ=",signif(mean_vals,3))), color="black",size=5) # 
}

if (plot_opts$log) {
  p <- p + scale_y_log10()
}

p

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot posterior param distribs -----------------

fcn_plot_mcmc_posterior_histogr <- function(datafr_mcmc,
                                            list_mcmc,
                                            joint_params,
                                            x_log=F) {
  
  df_vline_post <- datafr_mcmc[
    -(1:list_mcmc$n_burn_in),c(list_mcmc$fit_col_names,"n_it")] %>%
    select(!contains("LLH")) %>% 
    pivot_longer(!n_it) %>% 
    mutate(# value=ifelse(grepl("slowprogr_baseval|sigma_F",name),1/value,value), 
           name=ifelse(grepl("slowprogr_baseval",name),"σ_S",name),
           name=ifelse(grepl("sigma_F",name),"σ_F",name)) %>%
    # select(!c(slowprogr_baseval,sigma_F)) %>%
    group_by(name) %>% 
    summarise(mean=mean(value),
              median=median(value)) %>%
    mutate(name=fcn_shorten_geogr_names(name),
           name=factor(name,levels=unique(name)))
# c("1/σ_F","1/σ_S",
#   setdiff(list_mcmc$fit_col_names,"slowprogr_baseval")

# df for PLOT
df_plot <- datafr_mcmc[-(1:list_mcmc$n_burn_in),] %>%
    select(!contains("LLH")) %>% # select(!c(LLH_sum,post_LLH)) %>%
    pivot_longer(!n_it) %>%
    mutate( # value=ifelse(grepl("slowprogr_baseval|sigma_F",name),1/value,value), 
           name=ifelse(grepl("slowprogr_baseval",name),"σ_S",name),
           name=ifelse(grepl("sigma_F",name),"σ_F",name)) %>%
    filter(name %in% c("σ_F","σ_S",
                  setdiff(list_mcmc$fit_col_names,"slowprogr_baseval"))) %>%
    mutate(name=fcn_shorten_geogr_names(name),
           name=factor(name,levels=unique(name)))

# c("1/σ_F","1/σ_S",
#  setdiff(list_mcmc$fit_col_names,"slowprogr_baseval")

# PRIOR VALS
  df_vline_prior <- left_join(
          left_join(
    datafr_mcmc[1,list_mcmc$fit_col_names] %>% mutate(n=1) %>%
    # mutate(n=1,`1/σ_S`=1/slowprogr_baseval,`1/σ_F`=1/sigma_F) %>% 
    # select(!c(slowprogr_baseval,sigma_F)) %>% # select(!contains("sigma")) %>% 
    pivot_longer(!n,values_to="prior_val") %>%
    mutate(# prior_val=ifelse(grepl("slowprogr_baseval|sigma_F",name),1/prior_val,prior_val), 
           name=ifelse(grepl("slowprogr_baseval",name),"σ_S",name),
           name=ifelse(grepl("sigma_F",name),"σ_F",name)) %>%
    mutate(prior_val=signif(prior_val,3),
           name=fcn_shorten_geogr_names(your_string = name),
           name=factor(name,levels=unique(name))),
    df_vline_post), 
    df_plot %>% group_by(name) %>% 
      summarise(min_val=min(value),
        med_val=median(value),
      n_samples=n()))
  
  # c("1/σ_F","1/σ_S",
  #  setdiff(list_mcmc$fit_col_names,"slowprogr_baseval"))
  
# PLOT
  joint_params$standard_theme$axis.text.x$size=11
  joint_params$standard_theme$axis.text.x$angle=0
  list_mcmc$param_caption = gsub("foi_cob.IND","\nfoi_cob.IND",
                                 gsub("foi_uk.IND","\nfoi_uk.IND",
                                 list_mcmc$param_caption))
  
p <- df_plot %>% 
  ggplot() + 
  facet_wrap(~name,scales="free_x",ncol=4) +
  geom_histogram(aes(x=value),fill="lightgrey",color="black",linewidth=1/6) + # log
  geom_text(data=df_vline_prior,
            aes(x=(med_val+min_val)/2.01,
                y=n_samples/10,label=paste0("prior: ",prior_val),color="prior"),
                size=3,show.legend=F) +
  geom_vline(data=df_vline_post,aes(xintercept=mean,color="mean of \nposterior")) +
  scale_y_continuous(expand=expansion(mult=c(1/100,1/20))) +
  scale_color_manual(values=c("prior"="blue","mean of \nposterior"="red")) + 
  labs(color="",caption=list_mcmc$param_caption ) + # strsplit(, "\n")[[1]][2]
  xlab("") + ylab("n_samples") + 
  theme_bw() + joint_params$standard_theme + theme(legend.position="none")
  
  if (x_log) { p <- p + scale_x_log10() }

  p
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT JOINT FIT dynamics of total case number -------------------

fcn_plot_time_trend_allcases <- function(
                                list_par,
                                list_singlerun,
                                save_flag=F) {

  data_years <- unique(list_par$data$l_ets_plot_multi_cntr$India$df_ets_plot$year)
  
p <-  left_join(
  lapply(names(list_par$data$l_ets_plot_multi_cntr), 
    function(x) list_singlerun$l_incid_age_tfrom_imm[[x]]$result %>% 
      group_by(year) %>% 
      summarise(eth=x,value=sum(value,na.rm=T)) %>% 
      filter(year %in% data_years)) %>% 
      bind_rows() %>% rename(simulated=value), 
  lapply(names(list_par$data$l_ets_plot_multi_cntr), 
    function(x) list_par$data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>% 
    group_by(year) %>% 
    summarise(eth=x,value=sum(value,na.rm=T))) %>% 
    bind_rows() %>% rename(data=value)  
    ) %>% # left_join end
  # mutate(ratio_modelist_par=simulated/data) %>%
ggplot(aes(x=year)) + 
  facet_wrap(~eth,scale="free_y") + 
  geom_line(aes(y=simulated)) + 
  geom_point(aes(y=data),color="red",alpha=1/2,size=3) + 
  geom_line(aes(y=data),color="red",linewidth=1/2,alpha=1/2,linetype="dashed") + 
  xlab("") + ylab("case number") + 
  labs(caption = list_singlerun$fit_par_caption ) +
  ggtitle(label=paste0("LLH=",
    sum(round(unlist(lapply(list_singlerun$l_incid_age_tfrom_imm,`[[`,"LLH")) )) ), 
          subtitle=fcn_shorten_geogr_names(
                    fcn_print_hier_list(hier_list=lapply(
                      list_singlerun$l_incid_age_tfrom_imm,`[[`,"LLH"),
                      n_signif=5)) ) +
  scale_x_continuous(breaks=seq.default(2006,2018,2)) +
  scale_y_continuous(limits=c(0,NA)) +
  theme_bw() + list_par$joint$standard_theme
  
  print(p)
  
  if (save_flag) {
    paste0(list_singlerun$full_path,"n_case_all_sim_ETS.pdf") %>%
      ggsave(width=33,height=22,units="cm",device = cairo_pdf)
  }
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# plot prevalence dynamics --------------

fcn_plot_cob_preval_dyn <- function(x_sel=NA,
                                list_par,
                                list_single_run, # l_singlerun_params[list_par$joint$all_adj_params]
                                sel_years=c(1950,1970,1990,2010,2020),
                                nonlin_flag=NA,
                                y_uplim_val=0.1,
                                save_flag=F) {
 
  fit_params <- list_single_run[list_par$joint$all_adj_params]
  if (all(unlist(lapply(nonlin_flag, is.na)))) { nonlin_flag <- list_par$joint$nonlin_flag }
  if (is.na(x_sel)) {x_sel <- list_par$joint$cntr_names }

xx <- list()
for (k_sel in x_sel) {
tic()
xx[[k_sel]] <- fcn_single_run_joint_alg_dde_model(
        sel_eth = k_sel,
        fit_params = fit_params,
        joint_pars = list_par$joint,
        list_cntr_spec_pars = list_par$cntr_spec,
        nonlin_flag=nonlin_flag)$CoB_dyn_sol
toc()
}

color_palette <- colorRampPalette(colors=c("blue", "red"))(length(sel_years))

df_plot <- lapply(names(xx), function(matr_sel) lapply(1:5, function(x) {
  splits <- fcn_split_matrix_vert(mat=xx[[matr_sel]],
                                  n_split=length(list_par$joint$var_types))
  (splits[[x]]/Reduce("+", splits)) %>% data.frame() %>%
    mutate(varname=list_par$joint$var_types[[x]],
          year=list_par$joint$imm_flow_sim_start_yr:list_par$joint$sim_end_yr,
          eth=matr_sel)} ) ) %>%
  bind_rows() %>%
  filter(year %in% sel_years) %>% # sel_years
  pivot_longer(!c(year,varname,eth),names_to="age") %>%
  mutate(age=as.numeric(gsub("X","",age))*list_par$joint$d_age,
         varname=factor(varname,
                    levels=list_par$joint$var_types),
    eth=fcn_shorten_geogr_names(your_string = eth))

df_dummy_ylims <- df_plot %>% 
  group_by(varname,eth,year) %>%
  summarise(value=y_uplim_val,
            age=10)

p <- df_plot %>%
ggplot(aes(x=age,y=value*100,color=factor(year),group=year)) + 
  facet_grid(varname~eth,scales="free_y") + # 
  geom_line() +
  geom_point(data=df_dummy_ylims, color=NA) +
  ggtitle("preval. in CoBs") + 
  labs(caption=list_single_run$fit_par_caption,color="year") +
  scale_color_manual(values=color_palette) +
  scale_y_continuous(limits=c(0,NA)) +
  ylab("% popul.") +
  theme_bw() + list_par$joint$standard_theme

print(p)

if (save_flag) {
paste0(list_single_run$full_path,"preval_CoB.pdf") %>% 
  ggsave(width=33,height=22,units="cm")
}


}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT JOINT FIT dynamics by year, panels are AGE or TSE -------------------

fcn_plot_dyn_panels_age_tse_years <- function(
    sel_var,
    sel_yrs=NA,
    panels_by_yr=F,
    list_single_run,
    list_params,
    sel_var_plot_max=NA, y_log=F, save_flag=F) {
  
  if (all(is.na(sel_yrs))) { sel_yrs <- unique(list_params$data$l_ets_plot_multi_cntr$India$df_ets_plot$year) }
  if (is.na(sel_var_plot_max)) {
    sel_var_plot_max <- max(as.numeric(
      list_single_run$l_incid_age_tfrom_imm$India$result[[sel_var]])) }
  
  ets_yrs <- unique(list_params$data$l_ets_plot_multi_cntr$India$df_ets_plot$year)
  
df_plot <- left_join(
lapply(names(list_params$data$l_ets_plot_multi_cntr), 
  function(x) list_single_run$l_incid_age_tfrom_imm[[x]]$result %>% 
    filter(year %in% ets_yrs) %>% 
    mutate(eth=x) ) %>%
    bind_rows() %>% 
    group_by(year,eth,age,n_tse) %>%
    summarise(simulated=sum(value,na.rm = T)), 
lapply(names(list_params$data$l_ets_plot_multi_cntr), 
  function(x) list_params$data$l_ets_plot_multi_cntr[[x]]$df_ets_plot %>%
  mutate(eth=x)  ) %>% 
  bind_rows() %>% 
  rename(data=value)  )
  
if (panels_by_yr) {

p <- df_plot %>%
  group_by(year,!!sym(sel_var),eth) %>% 
  summarise(simulated=sum(simulated,na.rm=T),
            data=sum(data,na.rm=T) ) %>% 
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
  filter(year %in% sel_yrs) %>%
ggplot(aes(x=get(sel_var))) + 
  facet_grid(eth~year,scale="free_y") + 
  geom_line(aes(y=simulated,group=1)) + # ,color=get(sel_var),group=get(sel_var)
  geom_point(aes(y=data),color="red",alpha=1/2,size=1.5) +
  geom_line(aes(y=data,group=1),color="red",linewidth=1/2,alpha=1/2,linetype="dashed") + 
  xlab("") + ylab("case number") + 
  labs(caption = list_single_run$fit_par_caption )  +
  ggtitle(label=ifelse(grepl("age",sel_var),sel_var,
                  paste0("TSE (",list_params$joint$d_age,"-yr brackets)")),
          subtitle=with(list(llh_vals=unlist(
                lapply(list_single_run$l_incid_age_tfrom_imm, `[[`, "LLH"))), 
                paste0(fcn_shorten_geogr_names(
                      fcn_print_name_vals(x=round(llh_vals))),
                      ", Σ=", round(sum(llh_vals))) ) ) +
  # scale_x_continuous(breaks=seq.default(min(ets_yrs),max(ets_yrs),4)) +
  theme_bw() + list_params$joint$standard_theme
  
if (grepl("age",sel_var)) {
  p <- p + scale_x_discrete(breaks=show_every_nth(n=10)) + 
    theme(axis.text.x = element_text(size=13))
}
    
} else {
  if (grepl("age",sel_var)) {
  df_plot <- df_plot %>%
    mutate(age=ifelse(age_br<=9,"<18",as.character(age)),
          age=ifelse(age_br>=35,"70+",age),
          age=factor(age,levels=unique(age))) } else {
  # df_plot <- df_plot %>% mutate(n_tse=ifelse(n_tse>30,30,n_tse))
  }

  
  p <- df_plot %>%
  group_by(year,!!sym(sel_var),eth) %>% 
  summarise(simulated=sum(simulated,na.rm=T),
            data=sum(data,na.rm=T) ) %>% 
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
  mutate(n_sel_var=as.numeric(!!sym(sel_var)) ) %>%
  #n_panel=ceiling(as.numeric(!!sym(sel_var))/5),
  filter(n_sel_var<=sel_var_plot_max) %>%
ggplot(aes(x=year)) + 
  facet_grid(eth~get(sel_var),scale="free_y") + 
  geom_line(aes(y=simulated )) + # ,color=get(sel_var),group=get(sel_var)
  geom_point(aes(y=data),color="red",alpha=1/2,size=1.5) +
  geom_line(aes(y=data),color="red",linewidth=1/2,alpha=1/2,linetype="dashed") + 
  xlab("") + ylab("case number") + 
  labs(caption = list_single_run$fit_par_caption )  +
  ggtitle(label=ifelse(grepl("age",sel_var),sel_var,
                  paste0("TSE (",list_params$joint$d_age,"-yr brackets)")),
          subtitle=with(list(llh_vals=unlist(
                lapply(list_single_run$l_incid_age_tfrom_imm, `[[`, "LLH"))), 
                paste0(fcn_shorten_geogr_names(
                      fcn_print_name_vals(x=round(llh_vals))),
                      ", Σ=", round(sum(llh_vals))) ) ) +
  scale_x_continuous(breaks=seq.default(min(ets_yrs),max(ets_yrs),4)) +
  theme_bw() + list_params$joint$standard_theme
}

if (y_log) {p <- p + scale_y_log10()} else {
    p <- p + scale_y_continuous(limits=c(0,NA)) }

if (save_flag) {
  paste0(list_single_run$full_path,"n_case_by_",sel_var,
          "_panelsby_",ifelse(panels_by_yr,"year",sel_var),
          "_sim_ETS",ifelse(y_log,"_log",""),".pdf") %>% 
      ggsave(width=48,height=20,units="cm",device=cairo_pdf)
}
 p 
# })

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT JOINT FIT dynamics by TSE and AGE and YEAR - for ONE ethnicity -------------------

fcn_plot_tse_age_year_sel_eth <- function(list_par,
                                          sel_eth,
                                          list_singlerun,
                                          sel_yrs=NA,
                                          x_n_show_discr=6,
                                          y_axes_up_lim=NA,
                                          line_w_val=1/2,
                                          y_scale_val="free_y",
                                          save_flag=F) {
  
  if (all(is.na(sel_yrs))) { 
    sel_yrs <- unique(list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot$year) }
  
  tse_brackets <- c("0-6","6-10","10-20","20-30","30-40","40+")
  
  df_tse_brackets <- list_singlerun$l_incid_age_tfrom_imm[[sel_eth]]$result %>%
    filter(year %in% unique(list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot$year)) %>%
    mutate(tse_val=n_tse*list_par$joint$d_age,
           tse_bracket=factor(
             case_when(tse_val>0 & tse_val<=6 ~ tse_brackets[1],
                       tse_val>6 & tse_val<=10 ~ tse_brackets[2],
                       tse_val>10 & tse_val<=20 ~ tse_brackets[3],
                       tse_val>20 & tse_val<=30 ~ tse_brackets[4],
                       tse_val>30 & tse_val<=40 ~ tse_brackets[5],
                       tse_val>40 ~ tse_brackets[6]), levels=tse_brackets))
  
  
  sim_by_type <- df_tse_brackets %>%
    group_by(year,tse_bracket,age,L_type) %>%
    summarise(value=sum(value,na.rm = T)) %>%
    filter(year %in% sel_yrs)
  
  df_plot <- bind_rows(
     df_tse_brackets %>%
              group_by(year,tse_bracket,age) %>%
              summarise(value=sum(value),type="simul"),
     list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>%
       mutate(tse_val=n_tse*list_par$joint$d_age,
              tse_bracket=factor(
                case_when(tse_val>0 & tse_val<=6 ~ tse_brackets[1],
                          tse_val>6 & tse_val<=10 ~ tse_brackets[2],
                          tse_val>10 & tse_val<=20 ~ tse_brackets[3],
                          tse_val>20 & tse_val<=30 ~ tse_brackets[4],
                          tse_val>30 & tse_val<=40 ~ tse_brackets[5],
                          tse_val>40 ~ tse_brackets[6]), levels=tse_brackets) ) %>%
              group_by(year,tse_bracket,age) %>%
              summarise(value=sum(value,na.rm=T),type="data")) %>%
    filter(year %in% sel_yrs)
  
  df_llh <- bind_rows(
    list_singlerun$l_incid_age_tfrom_imm[[sel_eth]]$result %>%
      filter(year %in% unique(list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot$year)) %>% 
      group_by(year,n_tse,age) %>%
      summarise(value=sum(value,na.rm = T),type="simul"),
    list_par$data$l_ets_plot_multi_cntr[[sel_eth]]$df_ets_plot %>% 
      mutate(type="data") ) %>%
    filter(year %in% sel_yrs) %>%
    group_by(n_tse,year,age) %>%
    summarise(llh=dpois(x=value[grepl("data",type)],
                        lambda=value[grepl("sim",type)],log=T),
              val_data=value[grepl("data",type)],
              val_sim=value[grepl("sim",type)]) %>%
    mutate(tse_val=n_tse*list_par$joint$d_age,
           tse_bracket=factor(
             case_when(tse_val>0 & tse_val<=6 ~ tse_brackets[1],
                       tse_val>6 & tse_val<=10 ~ tse_brackets[2],
                       tse_val>10 & tse_val<=20 ~ tse_brackets[3],
                       tse_val>20 & tse_val<=30 ~ tse_brackets[4],
                       tse_val>30 & tse_val<=40 ~ tse_brackets[5],
                       tse_val>40 ~ tse_brackets[6]), levels=tse_brackets)) %>%
    group_by(tse_bracket,year,age) %>%
    summarise(llh=sum(llh[!is.infinite(llh)],na.rm=T),
              val_data=sum(val_data,na.rm=T),
              val_sim=sum(val_sim,na.rm=T)  ) %>%
    group_by(tse_bracket,year) %>%
    summarise(llh=sum(llh,na.rm=T),
              x_pos=first(age),
              val_data=max(val_data,na.rm=T),
              val_sim=max(val_sim,na.rm=T),
              y_pos=max(c(val_data,val_sim),na.rm=T)) %>%
    group_by(tse_bracket) %>%
    mutate(y_pos=0.9*max(y_pos,na.rm=T)) 
  
  subtitle_str <- with(list(llh_vals=unlist(
              lapply(list_singlerun$l_incid_age_tfrom_imm, `[[`, "LLH"))), 
              paste0(fcn_shorten_geogr_names(
                fcn_print_name_vals(x=round(llh_vals))),
                ", Σ=", round(sum(llh_vals))) )
  
p <- df_plot %>%
ggplot(aes(x=age,y=value,group=type,color=type)) + 
    facet_grid(tse_bracket~year,scales=y_scale_val) +
    geom_bar(data=sim_by_type,stat="identity",aes(fill=L_type,group=1),alpha=1/3,color=NA) + # 
    geom_line(linewidth=line_w_val) +
    geom_text(data=df_llh,aes(x=x_pos,y=y_pos,group=1,label=round(llh)),color="black",hjust=-0.1) +
    xlab("") + labs(caption=list_singlerun$fit_par_caption,color="") +
    scale_x_discrete(breaks=show_every_nth(n=x_n_show_discr)) +
    scale_fill_manual(values = c("white","blue")) +
    theme_bw() + list_par$joint$standard_theme + 
    ggtitle(paste0(sel_eth, ", years →, TSE ↓"),subtitle=subtitle_str)
  
  if (!is.na(y_axes_up_lim)) {
    p <- p + geom_point(data=df_llh %>% mutate(y_max=y_axes_up_lim),
                        aes(x=x_pos,y=y_max,group=1),color=NA)
  }
  
  if (save_flag) {
    print(p)
    filename <- paste0(list_singlerun$full_path,"tse_age_year_",
                      sel_eth,ifelse(grepl("fix",y_scale_val),"_yfixed",""),".pdf")
    print(filename)
  ggsave(filename, width=44,height=22,units="cm",device = cairo_pdf)
  }
  

print(p)

}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT A JOINT FIT by selected variable -------------------

# fcn_plot_joint_fit <- function(sel_var,
#                                list_singlerun,
#                                list_pars,
#                                hjust_val=0,
#                                geomtext_yval=1,
#                                log_flag=F,
#                                plot_theme=NA) {
# 
#   list_incid_age_tfrom_imm <- list_singlerun$list_incid_age_tfrom_imm
#   joint_params <- list_pars$joint
#   list_ets_data <- list_pars$data$l_ets_plot_multi_cntr
#   list_cntr_spec_params <- list_pars$cntr_spec
#   
#   colnames_df_result <- colnames(list_incid_age_tfrom_imm[[1]]$result)
#   if (is.na(plot_theme)) { plot_theme <- joint_params$standard_theme }
#   
#   list_incid_age_tfrom_imm <- list_incid_age_tfrom_imm[names(list_cntr_spec_params)]
#   
#   for (k_ets in names(list_ets_data)) {
#     if (!is.data.frame(list_incid_age_tfrom_imm[[k_ets]]$result)) {
#       list_incid_age_tfrom_imm[[k_ets]]$result <- data.frame(
#         matrix(NA,ncol=length(colnames_df_result),
#             nrow=with(joint_params,n_age*max_t_fromimmigr/d_age*2*(sim_end_yr-imm_flow_sim_start_yr+1)/4) ))
#       colnames(list_incid_age_tfrom_imm[[k_ets]]$result) <- colnames_df_result
#     }
#   }
#   
#   df_plot <- lapply(names(list_incid_age_tfrom_imm),
#          function(xx) data.frame(list_incid_age_tfrom_imm[[xx]]$result,ethn=xx)) %>% 
#     bind_rows() %>%
#     filter(year %in% unique(list_ets_data[[1]]$df_ets_plot$year)) %>% # 
#     group_by(ethn,year,!!sym(sel_var)) %>%
#     summarise(value=sum(value)) %>%
#     mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn))) 
#   
#   # print(df_plot)
#   
#   df_ETS_plot <- fcn_ets_reshape_plot(
#                           sel_plot_var=sel_var,
#                           list_ets_plot=list_ets_data,
#                           joint_pars=joint_params)
#   # print(unique(df_ETS_plot$n_tse))
#   
#   if (any(names(joint_params$fixed_param_vals) %in% names(fit_params))) 
#     common_pars <- intersect(names(joint_params$fixed_param_vals),names(fit_params))
#     joint_params$fixed_param_vals[common_pars] <- fit_params[common_pars]
#   }
#   
# # if (T) {
# p <- df_plot %>%
# ggplot(aes(x=get(sel_var),y=value,group=1)) + 
#     facet_grid(ethn~year,scales="free_y") + # 
#     geom_line() + 
#     geom_point(data=df_ETS_plot, color="red",alpha=1/2) +
#     geom_line(data=df_ETS_plot, color="red",alpha=1/2,linetype="dashed",linewidth=1/3) +
#     # geom_text(data=l_caption$df_llh_plot,
#     #           aes(label=LLH,y=max_ETS_value*geomtext_yval),size=4,hjust=hjust_val) +
#     xlab("time since entry") + ylab("# cases") + 
#     ggtitle(label=paste0("LLH=",unlist(lapply(list_singlerun$l_incid_age_tfrom_imm ,
#                  `[[`, "LLH")) %>% sum()) ) +
#     labs(caption=list_singlerun$fit_par_caption) + 
#     theme_bw() + plot_theme + 
#     theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10),
#           strip.text=element_text(size=13))
# 
# if (log_flag) {p <- p + scale_y_log10()} 
# if (grepl("age",sel_var)) { 
#   p <- p + scale_x_discrete(breaks=show_every_nth(n=5)) }
# 
# print(p)
# 
# }


  # paste0("fitted: ",l_caption$caption_str,
  #       ",FOI:",fit_params$foi_opt, "\n", "default: ",
  #       fcn_print_name_vals(x = joint_params$fixed_param_vals[] ) )
  #
  # l_caption <- fcn_joint_fit_caption_df_llh(
  #   x_axis_var=sel_var, 
  #   list_fit_params = fit_params[joint_params$fit_param_names],
  #   list_incid_age_tfrom_imm = list_incid_age_tfrom_imm,
  #   list_cntr_spec_params = list_cntr_spec_params,
  #   joint_params = joint_params,
  #   l_ets_plot = list_ets_data) # ,k_sel_fit_pars=4
  
  # print(l_caption$df_llh_plot)
  # message(l_caption$caption_str)

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT JOINT FIT by n_t_since/age, showing type of LATENT INF -------------------

fcn_plot_tsince_age_Ltype <- function(
  list_singlerun_params,  
    l_ets_data,
    sel_var="n_tse",
    sel_yrs=NA,
    n_show_age=3,
    cntr_names,
    plot_opts=NA) {
  
  if (is.na(sel_yrs)) {sel_yrs <- unique(l_ets_data$year)}
  
  l_incid_age_tfrom_imm <- list_singlerun_params$l_incid_age_tfrom_imm[cntr_names]
  par_names <- list_singlerun_params$fit_par_caption
  age_levels <- levels(l_incid_age_tfrom_imm$India$result$age)
  
  df_ets <- lapply(cntr_names, function(x) 
  l_ets_data[[x]]$df_ets_plot %>% 
    group_by(!!sym(sel_var),year) %>%
    summarise(value=sum(value,na.rm=T)) %>%
    rename(data_val=value) %>% 
    mutate(eth=x)) %>% 
    bind_rows()
  if (sel_var %in% "age") {
    df_ets <- df_ets %>%
        mutate(age=factor(age,levels=age_levels))
  }
  
p_plot <- left_join(
  lapply(cntr_names, function(x) 
      l_incid_age_tfrom_imm[[x]]$result %>%
      mutate(eth=x) %>%
  group_by(!!sym(sel_var),year,L_type,eth) %>%
  summarise(value=sum(value)) %>%
  filter(year %in% 2006:2018)) %>% 
    bind_rows(),
  df_ets ) %>%
  mutate(eth=fcn_shorten_geogr_names(eth)) %>%
ggplot(aes(x=get(sel_var))) + facet_grid(eth~year,scales = "free_y") + 
  geom_bar(aes(y=value,fill=L_type),
    color="black",linewidth=1/5,stat="identity",alpha=2/3) +
  geom_point(aes(y=data_val),color="black",
            alpha=ifelse(hasName(plot_opts,"point_alpha_val"),plot_opts$point_alpha_val,1/2),
            size=ifelse(hasName(plot_opts,"point_size"),plot_opts$point_size,2)) +
  geom_line(aes(y=data_val,group=1),color="black",
            alpha=ifelse(hasName(plot_opts,"point_alpha_val"),plot_opts$point_alpha_val,1/2),
            linewidth=1/2,linetype="dashed") +
  theme_bw() + theme(legend.position="top") +
  scale_y_continuous(expand = expansion(mult=c(0.02,0.03))) +
  xlab("") + ylab("") +
  labs(caption=gsub("_",", ",gsub("([a-zA-Z]+)([0-9.]+)","\\1=\\2",par_names)) ) +
  ggtitle(paste0("LLH=",round(sum(map_dbl(l_incid_age_tfrom_imm, pluck, "LLH")))))

if (grepl("age",sel_var)) {
  p_plot <- p_plot + scale_x_discrete(breaks=show_every_nth(n=n_show_age))
}

if (!any(is.na(plot_opts$standard_theme))) {
  p_plot <- p_plot + plot_opts$standard_theme
}

print(p_plot)

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# PLOT MULTIPLE JOINT FITS by selected variable

fcn_plot_multiple_joint_fits <- function(
    list_post_sample_results=NULL,
    joint_params,
    list_mcmc_loop,  
    list_cntr_spec_params,
    list_ets_data,
    sel_var, x_var=NULL, facet_2nd_var="year",
    flag_aggreg_age=F,k_age=NA,
    llh_label_y=0.75,hjust_val=(-0.002),geomtext_size=4,
    flag_xlab="",
    flag_ets_line=T,
    flag_log_y=F) {
  
  if (is.null(list_post_sample_results)) {
    list_post_sample_results <- list_mcmc_loop$l_post_sample_results }
  
  plot_theme <- joint_params$standard_theme
  # list_post_sample_results=list_mcmc_loop$l_post_sample_results
  
  if (is.null(x_var)) {x_var=sel_var}
  
  df_ets <- fcn_ets_reshape_plot(sel_plot_var=sel_var,
                                 list_ets_plot = list_ets_data,
                                 joint_pars = joint_params)
  
  list_mcmc_loop$param_caption <- gsub("foi_uk.IND","\nfoi_uk.IND",
                                    gsub("foi_cob.IND","\nfoi_cob.IND",list_mcmc_loop$param_caption))
  
  if (!grepl("age",sel_var)) {
  message(sel_var)
    df_model <- list_post_sample_results$sols %>% 
      bind_rows() %>%
      filter(year %in% unique(list_ets_data[[1]]$df_ets_plot$year)) %>%
      group_by(ethn,year,!!sym(sel_var),k_it) %>%
      summarise(value=sum(value)) %>%
      mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn)))
  } else {
      df_model <- list_post_sample_results$sols %>% 
        bind_rows() %>%
        filter(year %in% unique(list_ets_data[[1]]$df_ets_plot$year)) %>%
        group_by(ethn,year,!!sym(sel_var),age_br,k_it) %>%
        summarise(value=sum(value)) %>%
        mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn)))
    }
  
  # head(df_ets,3)
  
  if (flag_aggreg_age) {
    age_lim = paste0(gsub("\\)","",strsplit(split=",",levels(df_model$age)[k_age])[[1]][2]),"+")
    df_ets <- df_ets %>% 
      mutate(age=factor(ifelse(as.numeric(age)>k_age,age_lim,as.character(age)),
                      levels=c(levels(list_ets_data$India$df_ets_plot$age)[1:k_age],age_lim) )) %>%
      group_by(ethn,year,age) %>% 
      summarise(value=sum(value))
    # model output
    df_model <- df_model %>%
      mutate(age=factor(ifelse(age_br>k_age,age_lim,as.character(age)),
          levels=c(levels(list_ets_data$India$df_ets_plot$age)[1:k_age],age_lim))) %>%
      group_by(ethn,year,age,k_it) %>% summarise(value=sum(value))
    }
  
  # datafr with likelihoods
  df_llh_labels <- left_join(
    data.frame(ethn=names(list_post_sample_results$l_incid_age_tfrom_imm),
               year=min(list_ets_data$India$df_ets_plot$year),
    llh=round(unlist( with(list_post_sample_results,
      lapply(names(l_incid_age_tfrom_imm), function(x)
      l_incid_age_tfrom_imm[[x]]$LLH ) ))) ) %>% 
    mutate(!!sym(x_var):=sort(unlist(unique(df_model[,x_var])))[2] ), # 
    df_ets %>% group_by(ethn) %>% #  df_model
      summarise(value=max(value)*llh_label_y) %>%
      mutate(ethn_orig=ethn,ethn=gsub("-|\n","_",ethn_orig))) %>%
    select(!ethn) %>% rename(ethn=ethn_orig)
  
  if (!facet_2nd_var %in% "year") {
    df_llh_labels <- df_llh_labels %>% 
      mutate(!!sym(facet_2nd_var):=unlist(unique(df_model[,facet_2nd_var]))[1])
  }
  
  title_str <- paste0("LLH=",
              round(mean(list_post_sample_results$df_sel$post_LLH[
              unique((list_post_sample_results$sols %>% bind_rows())$k_it)])))
  # ," (by ",ifelse(grepl("n_t_",facet_2nd_var),"time since entry",facet_2nd_var),")"
  
p <- df_model %>%
ggplot(aes(x=get(x_var),y=value)) + 
    facet_grid(ethn~get(facet_2nd_var),scales="free_y") +
    geom_line(aes(group=k_it),alpha=1/3) + # color="darkgrey",
    geom_point(data=df_ets,aes(x=get(x_var),y=value,group=1),color="red",alpha=1/2) +
    xlab(ifelse(nchar(flag_xlab)>0,flag_xlab,"")) + 
    ylab("# cases") + 
    ggtitle(label=title_str ) +
    geom_text(data=df_llh_labels,aes(label=paste0("LLH=",llh)),
              hjust=hjust_val,size=geomtext_size) + # 
    labs(caption=list_mcmc_loop$param_caption) +
    theme_bw() + plot_theme 
    # +     theme(axis.text.x=element_text(size=10),
        #  axis.text.y=element_text(size=10),
         # strip.text=element_text(size=13))

  if (grepl("age",x_var)) {
  p <- p + scale_x_discrete(breaks=show_every_nth(n=ifelse(grepl("age",sel_var),4,1)))
  }

if (flag_ets_line) {
  p <- p + geom_line(data=df_ets,aes(x=get(x_var),y=value,group=1),
      color="red",alpha=1/2,linewidth=1/3,linetype="dashed") + 
    theme(axis.text.x=element_text(angle=90,vjust=0.5))
}

if (flag_log_y) {
  p <- p + scale_y_log10()
}

p

}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# sample from posterior of mcmc and simulate with those parameters

fcn_sample_poster_run_sims <- function(sample_size,
         df_mcmc,
         joint_pars,
         list_mcmc_loop,
         list_cntr_spec_params,
         list_data,
         list_foi_estimates=NA) {
  
  list_post_sample <- list()
  list_post_sample$df_sel <- bind_cols(
    df_mcmc[-(1:list_mcmc_loop$n_burn_in),
                    c(list_mcmc_loop$fit_col_names,"post_LLH","n_it")], 
    data.frame(t(unlist(list_mcmc_loop$fixed_param_vals))) )
  
  # print(head(list_post_sample$df_sel,3))
  
  list_post_sample$k_ct=0
  list_post_sample$k_it_sel = sample(1:nrow(list_post_sample$df_sel),
                                     size=min(c(sample_size, nrow(list_post_sample$df_sel)) ) )
  
  for (k_par in  list_post_sample$k_it_sel) {
    list_post_sample$k_ct=list_post_sample$k_ct+1
    message(paste0("#",k_par," param set"))
    message(paste0(list_post_sample$k_ct,"/",
                   length(list_post_sample$k_it_sel) ))
    
    sel_colnames <- grep("foi",with(list_mcmc_loop,c(names(fixed_param_vals),fit_col_names)),
      value=T,invert=T)
    # print("df colnames: "); print(colnames(list_post_sample$df_sel))
    # print("list colnames: "); print(sel_colnames)
    
    
    ll_post <- c(
      as.list(list_post_sample$df_sel[k_par, sel_colnames]),
      list(foi_cob=as.list(c(
        "India"=as.numeric(list_post_sample$df_sel$foi_cob.India[k_par]),
        "Pakistan"=as.numeric(list_post_sample$df_sel$foi_cob.Pakistan[k_par]), 
        "Bangladesh"=as.numeric(list_post_sample$df_sel$foi_cob.Bangladesh[k_par]),
        "Sub_Saharan_Africa"=as.numeric(
                list_post_sample$df_sel$foi_cob.Sub_Saharan_Africa[k_par]))),
        foi_uk=as.list(c(
        "India"=as.numeric(list_post_sample$df_sel$foi_uk.India[k_par]),
        "Pakistan"=as.numeric(list_post_sample$df_sel$foi_uk.Pakistan[k_par]), 
        "Bangladesh"=as.numeric(list_post_sample$df_sel$foi_uk.Bangladesh[k_par]),
        "Sub_Saharan_Africa"=as.numeric(
                list_post_sample$df_sel$foi_uk.Sub_Saharan_Africa[k_par]))) ) )
    
    # print("list: "); print((ll_post))
    
    # run simul
    list_post_sample$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
      joint_params=joint_pars,
      fit_params=ll_post,
      model_type=list_mcmc_loop$CoB_model_type,
      list_cntr_spec_params=list_cntr_spec_params,
      # list_ets_all_cntrs=list_ets_data,
      list_data = list_data,  
      flag_reshape = T)
    
    list_post_sample$sols[[list_post_sample$k_ct]] = bind_rows(
      lapply(names(list_post_sample$l_incid_age_tfrom_imm), function(x) 
        data.frame(list_post_sample$l_incid_age_tfrom_imm[[x]]$result,
                   ethn=x,k_it=k_par)))
  }
  
  return(list_post_sample)
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# reshape matrix of output into dataframe -----------------

fcn_reshape_modeloutput_matrix <- function(model_output,
                                              param_list,
                                              row_inds) {
  # ,epsilon=0
  # message(paste0(dim(model_output),collapse = ","))
  
  if (!is.null(dim(model_output))) {
  mm <-  model_output[row_inds,]

  # first n_age*t_max cols = Ls, 2nd block = Lf
  # columns are: 1->36 age groups of given time since entry
   # L_s -> convert to incidence
  mm_incid <- (sweep(
    matrix(t( mm[,1:param_list$n_dim]),
          ncol=param_list$n_age,byrow=T),2,
          param_list$sigma_S,"*" ) +
    matrix(t( mm[,(1:(param_list$n_dim))+param_list$n_dim]), # L_f
           ncol=param_list$n_age,byrow=T)*param_list$sigma_F) 
  # + epsilon
  
  colnames(mm_incid)=rownames(mm_incid)=c()
  
  } else { mm_incid = NA}
  return(mm_incid)
}


  
  # # add up in 5-yr age brackets
  # zz <- mm_incid[, seq(1, ncol(mm_incid), by = 2)] +
  #         mm_incid[, seq(2, ncol(mm_incid), by = 2)]
  # # add up in 5-year t-since-immigr brackets
  # yy <- zz[seq(1, nrow(zz), by = 2), ] + zz[seq(2, nrow(zz), by = 2), ]
  
# as.matrix(t(as.data.frame(
# lapply(1:(nrow(zz)/2), function(r_i)
#   colSums(zz[r_i*2+c(-1,0),]) )) ))
#
# as.matrix(as.data.frame(
# lapply(1:(ncol(mm_incid)/2), function(c_i)
#   rowSums(mm_incid[,c_i*2+c(-1,0)]) ) ) ) # ; colnames(mm_incid)=c()


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# replace full geogr names with abbrevs -------------------

fcn_shorten_geogr_names <- function(your_string,replace_map=NA) {

if (is.na(replace_map)) {
replace_map <- c( "India" = "IND", 
    "Pakistan" = "PAK", 
    "Bangladesh" = "BGD", 
    "Sub_Saharan_Africa" = "SSA")
}

  return(str_replace_all(string = your_string, replace_map))
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# list of fitting results for plots, folder names --------------------

fcn_appendto_l_mcmc_loop <- function(list_mcmc_loop,
                                   list_pars,
                                   list_foi_estimates=NA,
                                   df_mcmc_results=NA,
                                   k_fit_pars_name=NA) {
  
  if (!is.data.frame(df_mcmc_results)) { df_mcmc_results <- list_mcmc_loop$df_mcmc_params }
  # print(list_mcmc_loop$df_mcmc_params)
  joint_par <- list_pars$joint
  # mean of accepted params
  list_mcmc_loop$acc_params_signif = signif(colMeans(
    df_mcmc_results[-(1:list_mcmc_loop$n_burn_in),list_mcmc_loop$fit_col_names]),
    digits=2)
  
  # subfolder name
    subfold_name_pars <- paste(
                gsub("\\.|_|slow_progr_|slowprogr_|foi","",
                              fcn_shorten_geogr_names(list_mcmc_loop$fit_col_names)),
                list_mcmc_loop$acc_params_signif, sep="",collapse=",") 
    # print(subfold_name_pars)
  
    if (joint_par$flag_imm_scaling$truthval) {
        imm_scale_str <- paste0("imm.scale ",joint_par$flag_imm_scaling$start_yr,"-") } else {
        imm_scale_str<-""}
    
    string_fixed_pars <- with(joint_par,gsub("r_baseval|_","",
                              lapply(grep("recov|death",names(fixed_param_vals),value=T,invert=T),
                                     function(x) paste0(x,fixed_param_vals[[x]]) )))

    # FoI time trend
  if (!is.null(joint_par$foi_trend$uk)) {
  foi_uk_trend_string <- paste0("FoI_UK_",
                        paste0(as.numeric(unlist(joint_par$foi_trend$uk)),collapse="_")  )
  } else {foi_uk_trend_string <- "" }
  
  if (!is.null(joint_par$foi_trend$cob)) {
  foi_cob_trend_string <- paste0("FoI_CoB",
                        paste0(as.numeric(unlist(joint_par$foi_trend$cob)),collapse="_")  )
  } else {foi_cob_trend_string <- "" }
    
  list_mcmc_loop$param_subfolder <- gsub(":|\\[|\\]","",
    gsub("\\[yr,rate,age,tse\\]|,{2,}", "", 
      gsub("__","_",
        with(joint_par,
            paste0( # c(
              subfold_name_pars, 
                 imm_scale_str,
                 string_fixed_pars,
                ifelse(any(unlist(lapply(list_pars$cntr_spec, 
                  function(x) {any(x$backgr_emig$rate>0) }))),
                  gsub("[- .=]", "",fcn_backgr_emig_string(list_par=list_pars)),""),
                "nonlin",fcn_print_hier_list(nonlin_flag),
                # epsilon inf rate
                ifelse(is.null(joint_par$eps_latent),"",
                        ifelse(eps_latent==0,"",paste0("eps",eps_latent) ) ),
                # FoI time trend
                foi_uk_trend_string, foi_cob_trend_string, 
                collapse="_"  )
                ) ) ) )
    
    print(list_mcmc_loop$fixed_param_vals)
  # parameter caption
  fixed_par_names_string <- fcn_print_name_vals(signif(unlist(list_mcmc_loop$fixed_param_vals),3))
  
  list_mcmc_loop$param_caption <-  gsub(",{2,}", ",", with(
    joint_par, 
    paste0("fitted: ",
      paste(
           c(fcn_shorten_geogr_names(list_mcmc_loop$fit_col_names)),"=",
           list_mcmc_loop$acc_params_signif, sep="",collapse=","), 
      "\n", "default: ", 
      fcn_shorten_geogr_names(fixed_par_names_string),",",
      paste0("\npre1975imm:",unique(unlist(assumed_imm_flow))),"\n",
      ifelse(any(unlist(lapply(list_pars$cntr_spec, 
        function(x) { any(x$backgr_emig$rate>0) }))),
        fcn_backgr_emig_string(list_par = list_pars) ,""),
      ifelse(flag_imm_scaling$truthval,
            paste0("\n imm.scale ",flag_imm_scaling$start_yr,"-"),""),
      "nonlin: ",fcn_print_hier_list(nonlin_flag),
      # epsilon for inf rate
      ifelse(is.null(joint_par$eps_latent),"",
        ifelse(eps_latent==0,"",paste0(", eps: ",eps_latent) ) ), "\n",
      # FoI time trend
                foi_uk_trend_string, ", ", foi_cob_trend_string
        )
      ) )
  
  list_mcmc_loop$param_caption <- gsub("foi.cob","foi_cob",list_mcmc_loop$param_caption)
  # list_mcmc_loop$param_caption <- gsub("foi.cob","foi_cob",list_mcmc_loop$param_caption)

  list_mcmc_loop$full_path <- with(list_mcmc_loop,paste0(folder_path,
                                          param_subfolder,"/"))
  
  return(list_mcmc_loop)
}

                # ifelse(length(unique(joint_par$vect_infness))==1,
                #   ",inf_unif",",inf_agedep"),
                # paste0(",t_STem",joint_par$fast_emigr_dur) 
      # ifelse(fast_emigr_pre2004_manual,
      #         paste0(",pre2004em=",fast_emigr_pre2004_scalefact),""),

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### calculate param LLHs from priors -------------------

calc_prior_prob <- function(prop_par,
                          prior_means,
                          prior_SD,
                          param_up_lims,
                          alpha_par=2) {
  probs <- c()
  for (k_name in names(prop_par) ) {
    # FOI and exp_dep uniform
    if (grepl("foi|slow_progr_expdep|p_F|sigma_F",k_name)) {
    probs[k_name] <- dunif(prop_par[k_name], min=0,max=param_up_lims[k_name]) 
    } else {
      # p_F beta distrib
    # if (grepl("p_F",k_name)) {
    # probs[k_name] <- dbeta(x=prop_par[k_name],shape1=alpha_par,
    #       shape2=alpha_par*(1-prior_means[k_name])/prior_means[k_name]) 
    # } else {# }
      # others log-normal
    probs[k_name] <- dnorm(x=log(prop_par[k_name]),mean=log(prior_means[k_name]),
          sd=1 )
  }
    }
  return(probs)
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### RUN MCMC LOOP -------------------------

fcn_run_mcmc <- function(df_prev=NULL, 
                         niter=NA,
                         list_mcmc_params,
                         joint_params,
                         list_cntr_spec,
                         list_data,
                         # niter, l_adapt,
                         print_freq_every_nth,
                         print_flags_acc_rej,
                         neg_val_cutoff=-1e-2,
                         print_rounding=3,
                         rtmv_alg_type=c("gibbs","rejection")[1]) {
  
  list_ets_data <- list_data$l_ets_plot_multi_cntr
  
  if (is.na(niter)) { niter=list_mcmc_params$niter }
  # print every nth rejected proposal
  # print_freq=niter/print_freq_every_nth
  
  # l_adapt <- list_mcmc_params$l_adapt

  if (length(print_freq_every_nth)==1) {
    print_freq_every_nth=rep(print_freq_every_nth,2) }
  
  # create empty dataframe
  mcmc_dataframe <- fcn_create_df_mcmc(
      list_mcmc_loop = list_mcmc_params,
      niter=niter,
      cntr_names = names(list_cntr_spec) ) %>%
    mutate(adapt_exp_term=NA,adapt_scale_fact=NA,acc_rate=NA)
  
  # print(mcmc_dataframe[1:3,])
  
  message("### ### ### ### ### ###")
  
  l_int_mcmc <- list()
  # LOOP
  for (k_iter in 1:niter){
    
    # FIRST ITERATION
    if (k_iter==1) {
      l_int_mcmc$k_acc=0; l_int_mcmc$k_nan=0; l_int_mcmc$k_NA=0
      l_int_mcmc$currentx = unlist(c(mcmc_dataframe[k_iter, list_mcmc_params$fit_col_names,drop=F]))
      l_int_mcmc$proposedx=l_int_mcmc$currentx
      list_mcmc_params$l_adapt$scaling_fact=1
      # print(paste0("k_iter:", k_iter))
      # print(paste0(names(l_int_mcmc$currentx),": ",l_int_mcmc$currentx))
    } else {
      # >1 ITERATIONS
      # print(k_iter)
      l_int_mcmc$currentx = mcmc_dataframe[k_iter-1,list_mcmc_params$fit_col_names] 
      # with covariance matr
      if (list_mcmc_params$l_covar$covar_use_flag) {
        
        if (l_int_mcmc$k_acc >= list_mcmc_params$l_covar$covar_start) {
          # +l_covar$covar_range
          
          cov_df <- cov((mcmc_dataframe[1:k_iter,] %>% # log
                        filter(ACCEPT) %>%
                        select(list_mcmc_params$fit_col_names) ))
          
          if (l_int_mcmc$k_acc == list_mcmc_params$l_covar$covar_start) {
              print("covar matr use started") 
              # print(signif(cov_df,3))
            }
          
          # shld FOI parameters (cntr-specific) be treated separately?
          if ( any(grepl("block",names(list_mcmc_params$l_covar))) ) {
          if (any(grepl("foi", colnames(cov_df))) & 
              list_mcmc_params$l_covar$block_covar ) {
          # foi_params <- grep("foi", colnames(cov_df), value = TRUE)
          colnames(cov_df) <- names(unlist(list_mcmc_params$priors$means))
          rownames(cov_df) <- names(unlist(list_mcmc_params$priors$means))
          # Find column names containing 'foi'
          foi_params <- grep("foi", colnames(cov_df), value=TRUE)
          diag_cov_df <- diag(cov_df)
          cov_df[foi_params,] <- 0; cov_df[,foi_params] <- 0
          diag(cov_df) <- diag_cov_df
          }
          }
          
          l_int_mcmc$covar_matr_mcmc <- cov_df
          # print(signif(cov_df,3))
          
        } else {
          # use default cov matrix (first n iters)
          l_int_mcmc$covar_matr_mcmc <- list_mcmc_params$l_covar$covar_matr_def
          l_int_mcmc$covar_matr_mcmc[] <- 0
        }
        
        # adaptive step size
        if (list_mcmc_params$l_adapt$adapt_T_F & 
            k_iter > list_mcmc_params$l_adapt$start ) {
          
          # print("adaptive step size")
          # min(list_mcmc_params$l_adapt$epsilon, 1/sqrt(k_iter))
          # CALCULATE SCALING FACTOR
          adapt_exp_term <- with(list_mcmc_params$l_adapt,exp( ( (1-epsilon)^k_iter)*(
            l_int_mcmc$acc_rate-exp_acc_rate) ))
          list_mcmc_params$l_adapt$scaling_fact <- list_mcmc_params$l_adapt$scaling_fact*adapt_exp_term
          # PRINT
          # print(paste0("adapt scaling factor: ",list_mcmc_params$l_adapt$scaling_fact))
          # print(paste0("acc rate:", l_int_mcmc$acc_rate))
          
          list_mcmc_params$l_adapt$scaling_fact <- min( c(list_mcmc_params$l_adapt$max_scaling,
                                                          list_mcmc_params$l_adapt$scaling_fact) )
          mcmc_dataframe[k_iter,c("adapt_exp_term","adapt_scale_fact","acc_rate")] = c(
                                              adapt_exp_term,
                                              list_mcmc_params$l_adapt$scaling_fact,
                                              acc_rate=l_int_mcmc$acc_rate)
        } else {
          list_mcmc_params$l_adapt$scaling_fact <- 1
        }
        
        # print(exp( (list_mcmc_params$l_covar$covar_start-
        #           l_int_mcmc$k_acc)/list_mcmc_params$l_covar$covar_start ))
        
        # generate proposal distribution
        # print(signif(l_int_mcmc$proposedx,3))
        l_int_mcmc$proposedx <- fcn_prop_distrib_covar(
                                    use_calc_cov=l_int_mcmc$k_acc > list_mcmc_params$l_covar$covar_start,
                                    def_weight_scale=exp(with(list_mcmc_params$l_covar,
                                      1-l_int_mcmc$k_acc/covar_start ) ),
                                    list_mcmc_loop=list_mcmc_params,
                                    list_int_mcmc=l_int_mcmc,
                                    rtmv_alg_type=rtmv_alg_type)
      } else {
        # covar matrix not used (don't use this)
        l_int_mcmc$proposedx = rnorm(n=length(l_int_mcmc$currentx),
                      mean=l_int_mcmc$currentx,
                      sd=list_mcmc_params$l_adapt$scaling_fact*unlist(list_mcmc_params$priors$SD) )
        names(l_int_mcmc$proposedx)=list_mcmc_params$fit_col_names
      }
      
    }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    # CAP some params to avoid nonsensical values
    # (this only needed if not using truncated distributions)
    # if (!list_mcmc_params$l_covar$use_trunc_distrib) {
    #   l_int_mcmc <- fcn_cap_fit_pars(joint_params = joint_params,
    #                                  list_mcmc_loop = list_mcmc_params,
    #                                  list_int_mcmc = l_int_mcmc,
    #                                  slowprogr_max = 1/2)
    # }
    
    ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
    
    # restruct as hierarch list
    if (any(grepl("foi_cob|foi_uk",joint_params$fit_param_names))) {
    l_int_mcmc$l_prop_distr <- c(
      l_int_mcmc$proposedx[setdiff(joint_params$fit_param_names, c("foi_cob","foi_uk"))],
      list(foi_cob=as.list(l_int_mcmc$proposedx[grepl("foi_cob",names(l_int_mcmc$proposedx))])),
      list(foi_uk=as.list(l_int_mcmc$proposedx[grepl("foi_uk",names(l_int_mcmc$proposedx))])) )
    
    names(l_int_mcmc$l_prop_distr$foi_cob) <- gsub("foi_cob.","",names(l_int_mcmc$l_prop_distr$foi_cob))
    names(l_int_mcmc$l_prop_distr$foi_uk) <- gsub("foi_uk.","",names(l_int_mcmc$l_prop_distr$foi_uk))
    
    } else {
      l_int_mcmc$l_prop_distr <- l_int_mcmc$proposedx
    }
    
    # print("prop distr:")
    # print(unlist(l_int_mcmc$l_prop_distr))
    # print("all:")
    # print(unlist(c(l_int_mcmc$l_prop_distr,joint_params$fixed_param_vals)))
    
    # SOLVE
    l_int_mcmc$l_incid_age_tfrom_imm <- fcn_calc_joint_params_all_groups(
      joint_params=joint_params,
      fit_params=c(l_int_mcmc$l_prop_distr,joint_params$fixed_param_vals),
      model_type=joint_params$CoB_model_type,
      list_cntr_spec_params=list_cntr_spec,
      list_data=list_data,
      flag_reshape=F) 
    # ,nonlin_flag = joint_params$nonlin_flag 
    
    # print(l_int_mcmc$l_incid_age_tfrom_imm$India$result[1:3,1:33])
    # print(unlist(lapply(l_int_mcmc$l_incid_age_tfrom_imm, `[[`, "LLH")))
    
    l_int_mcmc$par_string_round <- paste0(" (",
                 paste0(signif(l_int_mcmc$proposedx,digits=print_rounding),collapse=","),
                 ")",collapse = "")
    
    # Negative values in output
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(x$result<neg_val_cutoff & 
                                 is.numeric(x$result) ))) )  ) {
      message("Negative values in output!") 
      
      # print(l_int_mcmc$par_string_round) 
      print("LLH:")
      print( round(unlist( lapply(l_int_mcmc$l_incid_age_tfrom_imm, 
                        function(x) x$LLH))) )
      
      # ll <- l_int_mcmc$l_incid_age_tfrom_imm
      # neg_vals <- lapply(names(ll), function(x) which(ll[[x]]$result<0, arr.ind = T))
      # print(names(ll)[sapply(neg_vals,length)>0])
      # print(length(neg_vals))
      # print(neg_vals)
    }
    
    # NaNs in output
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(is.nan(x$result)) )) ) ) {
      l_int_mcmc$k_nan=l_int_mcmc$k_nan+1
      message( paste0("*** NaN in output! *** ", " (",l_int_mcmc$k_nan,"/",k_iter,")", 
                      l_int_mcmc$par_string_round ) )
    }
    
    # NA? (this usually if R0<1 so all inf classes 0 in 1975)
    if ( any( unlist(lapply( l_int_mcmc$l_incid_age_tfrom_imm, 
                             function(x) any(is.na(x$result)) )) ) ) {
      l_int_mcmc$k_NA=l_int_mcmc$k_NA+1
      message( paste0("*** NA in output! *** ", " (",l_int_mcmc$k_NA,"/",k_iter,")",
        "[",gsub("\\(|\\)","",l_int_mcmc$par_string_round),"]") ) # message()
    }
    
    # assign likelihoods by ethnicity
    mcmc_dataframe[k_iter,paste0("LLH.",names(list_ets_data))] = unlist(
      lapply(l_int_mcmc$l_incid_age_tfrom_imm, function(x) x$LLH))
    
    # print(paste0(names(l_int_mcmc$proposedx) ,": ",l_int_mcmc$proposedx))
    # print(paste0("prior means: ",unlist(list_mcmc_params$priors$means)))
    # print(paste0("prior SD: ",unlist(list_mcmc_params$priors$SD)))
    # print(paste0("upper lims: ",unlist(list_mcmc_params$priors$param_upper_lims)))
    
    # probability wrt priors
    all_prior_LLHs <- log(calc_prior_prob(
                           prop_par=l_int_mcmc$proposedx, 
                           prior_means=unlist(list_mcmc_params$priors$means), 
                           prior_SD=list_mcmc_params$priors$SD,
                           param_up_lims=list_mcmc_params$unif_distr_max) )
    
    # print(l_int_mcmc$proposedx)
    # print(sum(all_prior_LLHs))
    
    if (any(is.infinite(all_prior_LLHs))) {
      print("infinite prob from prior")
      print(paste0("par vals: ", paste0(signif(l_int_mcmc$proposedx,3),collapse=",")))
      print(paste0("prior-LLH: ",paste0(signif(all_prior_LLHs,3),collapse=",")))
      # all_prior_LLHs[is.infinite(all_prior_LLHs)] <- 0
    }
    # print(all_prior_LLHs)
    
    mcmc_dataframe$prior_LLH[k_iter] = sum(all_prior_LLHs)
    # sum of likelihoods
    mcmc_dataframe$LLH_sum[k_iter] = sum( unlist(lapply(names(list_cntr_spec), 
                               function(x) l_int_mcmc$l_incid_age_tfrom_imm[[x]]$LLH)) )
    mcmc_dataframe[k_iter,"post_LLH"] = mcmc_dataframe$LLH_sum[k_iter] + 
                                        mcmc_dataframe$prior_LLH[k_iter]
    
    # infinite LLH values
    # if ( is.infinite(mcmc_dataframe$prior_LLH[k_iter]) | 
    #      is.na(mcmc_dataframe$prior_LLH[k_iter]) | 
    #      is.nan(mcmc_dataframe$prior_LLH[k_iter]) ) {
    #   message("parameter likelihood wrt prior non-numeric!") 
    #   print(signif(unlist(l_int_mcmc$proposedx),4))
    # }
    
    # score
    if (k_iter==1) { l_int_mcmc$A=1 } else {
      l_int_mcmc$A = exp(mcmc_dataframe[k_iter,"post_LLH"] - 
                           mcmc_dataframe[k_iter-1,"post_LLH"] ) 
    }
    
    # fill in current params
    # ACCEPT proposal?
    if ( runif(1) < l_int_mcmc$A & !is.na(l_int_mcmc$A) ) {
      l_int_mcmc$k_acc=l_int_mcmc$k_acc+1
      l_int_mcmc$acc_rate = l_int_mcmc$k_acc/k_iter
      mcmc_dataframe[k_iter,list_mcmc_params$fit_col_names]=l_int_mcmc$proposedx
      # record as accepted param
      mcmc_dataframe$ACCEPT[k_iter] = T
      # print accepted param values
      if (print_flags_acc_rej[1]) {
        if (l_int_mcmc$k_acc %% print_freq_every_nth[1] == 0) {
          message(paste0("+ (",l_int_mcmc$k_acc,"/",k_iter,"). postLLH: ",
                         round(mcmc_dataframe[k_iter,"post_LLH"],1),
                         l_int_mcmc$par_string_round ) )
          # print("LLH: "); print(round(df_mcmc_params$LLH_sum,2))
        } 
      }
    } else {
      l_int_mcmc$acc_rate = l_int_mcmc$k_acc/k_iter
      # REJECTED
      if (print_flags_acc_rej[2]) {
        if ( (k_iter-(l_int_mcmc$k_acc+l_int_mcmc$k_nan)) %% print_freq_every_nth[2] == 0) {
          message( paste0("- (",
                          k_iter-(l_int_mcmc$k_acc+l_int_mcmc$k_nan),"/",
                          k_iter,"). postLLH: ",
              round(mcmc_dataframe[k_iter,"post_LLH"],1),
                    l_int_mcmc$par_string_round ) )
        } # print reject (every nth)
      } # print ANY rejected parset?
      mcmc_dataframe[k_iter,] = mcmc_dataframe[k_iter-1,]
      mcmc_dataframe$ACCEPT[k_iter]=F
    } # proposal rejected
    
  } # END of whole loop
  
  mcmc_dataframe <- mcmc_dataframe %>% mutate(n_it=row_number()) %>% 
                      filter(ACCEPT) %>% select(!ACCEPT)
  
  if (!is.null(df_prev)) { mcmc_dataframe <- rbind(df_prev,mcmc_dataframe)
    }
    
  return(mcmc_dataframe)
  
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign last acc iter from MCMC to single param vector (list) ---------

fcn_assign_single_paramvect_from_mcmc <- function(datafr_mcmc,
                                            list_par, # cntr_names,
                                            sel_opt) {
  
  # if (!exists("list_fit_param")) { list_fit_param <- list() }
  list_fit_param <- list(); l_mcmc_sel<-list()
  joint_param <- list_par$joint
  cntr_names <- list_par$joint$cntr_names

  if (grepl("last",sel_opt$type)) {
    l_mcmc_sel$df <- colMeans(tail(datafr_mcmc,sel_opt$n_sel))
  } else {
    l_mcmc_sel$df <- colMeans(datafr_mcmc[with(sel_opt,min_max[1]:min_max[2]),])
    }

  l_mcmc_sel$parnam <- setdiff(joint_param$fit_param_names,c("foi_uk","foi_cob"))
  if (any(grepl("foi_cob",colnames(datafr_mcmc)))) {
    list_fit_param$foi_cob <- as.list(l_mcmc_sel$df[paste0("foi_cob.",cntr_names)]) 
  } else {
    list_fit_param$foi_cob <- joint_param$fixed_param_vals$foi_cob
  }
  
  if (any(grepl("foi_uk",colnames(datafr_mcmc)))) {
    list_fit_param$foi_uk <- as.list(l_mcmc_sel$df[paste0("foi_uk.",cntr_names)]) 
  } else {
    list_fit_param$foi_uk <- joint_param$fixed_param_vals$foi_uk
  }
  
  # print(list_fit_param$foi_cob)
  names(list_fit_param$foi_cob) <- cntr_names
  names(list_fit_param$foi_uk) <- cntr_names
  # print(l_mcmc_sel$parnam)
  
  list_fit_param[l_mcmc_sel$parnam] <- l_mcmc_sel$df[l_mcmc_sel$parnam]
  reord_names <- c( grep("foi",names(list_fit_param),value=T,invert = T), 
                    grep("foi",names(list_fit_param),value=T))
  list_fit_param <- list_fit_param[reord_names]
  print( signif(unlist(list_fit_param),3)) # [joint_param$fit_param_names]
  
  # add fixed params too (this is not for mcmc)
  list_fit_param <- c(list_fit_param,joint_param$fixed_param_vals)
  
  list_fit_param <- fcn_add_caption_l_fit_param(
    list_fit_param = list_fit_param,
      list_pars = list_par)
  list_fit_param$nonlin_flag <- joint_param$nonlin_flag
  
  return(list_fit_param)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# create list of parameters from a numeric array and names ------------------

create_named_fit_param_list <- function(par_vals,
                              par_names=NA,
                              cntr_names=c("India","Pakistan",
                                "Bangladesh","Sub_Saharan_Africa")) {
  
  # for (k_foi_name in c("foi_uk","foi_cob")) {
  if (any(grepl("foi_uk|foi_cob",par_names))) {
    names(par_vals) <- c(par_names[!grepl("foi_uk|foi_cob",par_names)],
      unlist(lapply(c("foi_uk","foi_cob"), function(x) paste0(x,cntr_names))) )
  } else {
    if (is.null(names(par_vals))) { names(par_vals) <- par_names }
  }
  # }
  
  if (any(grepl("foi_cob|foi_uk",names(par_vals)))) {
    joint_pars <- par_vals[!grepl("foi_cob|foi_uk",names(par_vals))]
    foi_cob_pars <- as.list(par_vals[grepl("foi_cob",names(par_vals))])
    foi_uk_pars <- as.list(par_vals[grepl("foi_uk",names(par_vals))])
    # print(foi_uk_pars)
    names(foi_cob_pars) <- cntr_names
    names(foi_uk_pars) <- cntr_names
    out_list <- c(as.list(joint_pars), 
                    list("foi_uk"=foi_uk_pars),
                    list("foi_cob"=foi_cob_pars) )
  } else {
    out_list <- as.list(par_vals) 
    }
  
  # return
  return( out_list )
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# reshape ETS data for plotting -----------------

fcn_ets_reshape_plot <- function(sel_plot_var,
                                list_ets_plot,
                                joint_pars) {
  
  ll_ets <- lapply(names(list_ets_plot), function(xx) 
    data.frame(list_ets_plot[[xx]]$df_ets_plot,ethn=xx)) %>%
    bind_rows() %>% 
    group_by(ethn,year,!!sym(sel_plot_var)) %>%
    summarise(value=ifelse(all(is.na(value)),NA, sum(value,na.rm=T))) %>%
    mutate(ethn=gsub("-Afr","\nAfr",gsub("_","-",ethn)) )
  
  if (grepl("n_t_5",sel_plot_var) ) {
    ll_ets <- ll_ets %>% filter(!!sym(sel_plot_var)<=joint_pars$max_t)
  }
  
  ll_ets
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### assign backgr emigr rates ------------------------

fcn_assign_backgr_em_rates <- function(list_pars,
                                      start_yr,
                                      stop_yr=NA,  
                                      max_n_tse=NA,
                                      start_age_gr=1,                                 
                                      em_rate_vals) {
  
  n_tse <- with(list_pars$joint,n_dim/n_age)
  list_cntr_spec <- list_pars$cntr_spec
  cntr_names <- names(list_cntr_spec)
  if (is.na(max_n_tse)) {max_n_tse <- n_tse }
  if (all(is.na(stop_yr))) { stop_yr <- as.list(rep(list_pars$joint$sim_end_yr,4))
                             names(stop_yr) <- names(start_yr) }
  # print(stop_yr)
  
  list_cntr_spec <- lapply(
    names(list_cntr_spec), function(x) {
    rate_vals <- with(list_pars$joint,
          c(rep(0,start_age_gr-1), rep(em_rate_vals[[x]], n_age-start_age_gr+1) ) )
    
    list_cntr_spec[[x]]$backgr_emig$rate <- c(rep(rate_vals,max_n_tse),
                                              rep(rate_vals*0,n_tse-max_n_tse))
    list_cntr_spec[[x]]$backgr_emig$start_yr <- start_yr[[x]]
    list_cntr_spec[[x]]$backgr_emig$stop_yr <- stop_yr[[x]]
    
    list_cntr_spec[[x]] })
    names(list_cntr_spec) <- cntr_names
    
    list_cntr_spec
    }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# string for backgr emigr rate

fcn_backgr_emig_string <- function(list_par) {
  # Function to generate the string for each country
  gen_ctnr_string <- function(country_spec, country_code,n_age) {
    backgr_emig <- country_spec$backgr_emig
    # start_yr <- 
    rate <- backgr_emig$rate
    
    # Find the first non-zero rate and its index
    n_start_age <- ifelse(any(rate>0), which(rate != 0)[1],NA)
    non_zero_rate <- ifelse(any(rate>0), rate[n_start_age],0)
    n_tse_max <- (which.min(rate)-1)/n_age
    n_tse_max <- ifelse(n_tse_max==0,n_age,n_tse_max)
    if (non_zero_rate==0) {n_tse_max <- NA}
    
    # Format the string
    if (non_zero_rate>0) {
    sprintf("%s:[%s,%s,%d,%d]",
            country_code, paste0(backgr_emig$start_yr,"-",substr(backgr_emig$stop_yr,3,4)), 
            ifelse(non_zero_rate == 0, "0", sprintf("%.2f", non_zero_rate)), 
            n_start_age, n_tse_max)} else {""}
  }
  
  # Generate the string for all countries
  result_string <- fcn_shorten_geogr_names(
    paste0("backg.em.[yr,rate,age,tse]: ",paste(
        lapply(names(list_par$cntr_spec), function(country_code) {
        gen_ctnr_string(country_spec=list_par$cntr_spec[[country_code]],
                        country_code=country_code,n_age=list_par$joint$n_age)
          }),   collapse = "," )))

  return(result_string)
}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### assign immigr scaling ------------------------

fcn_assign_immigr_scaling <- function(list_cntr_spec,joint_pars) {
list_cntr_spec <- lapply(
    names(list_cntr_spec), function(x) {
    if (joint_pars$flag_imm_scaling$truthval) {
      list_cntr_spec[[x]]$immigr_scaling <- l_params$data$immigr_scaling[[x]] } else {
      list_cntr_spec[[x]]$immigr_scaling <- 1
    }
    list_cntr_spec[[x]] })
  names(list_cntr_spec) <- joint_pars$cntr_names
  list_cntr_spec
  }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### add caption string to l_fit_params ------------------------

fcn_add_caption_l_fit_param <- function(list_fit_param,
                                        list_pars) {
  
  joint_pars <- list_pars$joint
  foi_opt <- joint_pars$l_foi_estimates$type
  
  par_edit_names <- gsub("_","", gsub("foi.cob.","cob_",
                                 gsub("foi.uk.","uk_", 
          fcn_shorten_geogr_names(names(unlist(
            list_fit_param[joint_pars$all_adj_params]))) ) ) )
  
   list_fit_param$fit_par_caption <- paste0( 
    paste0(par_edit_names,"=",
           signif(unlist(list_fit_param[joint_pars$all_adj_params]),2)),
            collapse="_")
  
   list_fit_param$fit_par_caption <- sub( "_(uk[^_]*?)_", "\n\\1_", 
     sub("_(cob[^_]*?)_", "\n\\1_", 
    list_fit_param$fit_par_caption, perl=TRUE) )
  
   list_fit_param$fit_par_caption <- gsub("_",",",list_fit_param$fit_par_caption)
   
   if (any(unlist(lapply(list_pars$cntr_spec, function(x) {any(x$backgr_emig$rate>0) })))) {
     
     list_fit_param$fit_par_caption <- paste0(
       list_fit_param$fit_par_caption,"\n",
       gsub(",{2,}", "", fcn_backgr_emig_string(list_pars)))
   }
   
   if (joint_pars$flag_imm_scaling$truthval) {
     list_fit_param$fit_par_caption <- paste0(
       list_fit_param$fit_par_caption,"\n",
       ifelse(joint_pars$flag_imm_scaling$truthval,
         paste0("imm.scale ",joint_pars$flag_imm_scaling$start_yr,"-"),""))
     }
  
  list_fit_param$fit_par_caption <- gsub("slow_progr|slowprogr","slow",
                       list_fit_param$fit_par_caption)
    
  # nonlin flag
  list_fit_param$fit_par_caption <- paste0(
                        list_fit_param$fit_par_caption, "\n nonlin: ",
                        fcn_print_hier_list(list_pars$joint$nonlin_flag),
                        ifelse(is.null(joint_pars$eps_latent),"",
                          ifelse(joint_pars$eps_latent==0,"",
                              paste0(", eps: ",joint_pars$eps_latent) )) ) 
  # FoI time trend
  if (!is.null(joint_pars$foi_trend$uk)) {
  list_fit_param$fit_par_caption <- paste0(
                        list_fit_param$fit_par_caption, "\n FoI_UK: ",
                        paste0(as.numeric(unlist(joint_pars$foi_trend$uk)),collapse="_")  )
  }
  
  if (!is.null(joint_pars$foi_trend$cob)) {
  list_fit_param$fit_par_caption <- paste0(
                        list_fit_param$fit_par_caption, "\n FoI_CoB: ",
                        paste0(as.numeric(unlist(joint_pars$foi_trend$cob)),collapse="_")  )
  }
  
  # list_fit_param$l_joint_fit_captions$log_flag=F
  list_fit_param$foi_opt <- foi_opt
  list_fit_param$full_path <- paste0(
                c("output/inflow_progr_immigr/manual_fits/",
                        gsub("yr_rate_age_tse","",gsub(",","_",
                          gsub("=| |:|val|\\[yr_rate_age_tse\\]|\\[|\\]","",
                            gsub("\n","_",list_fit_param$fit_par_caption),"/"))),"/"),
                                  collapse="")
  list_fit_param$nonlin_flag <- joint_pars$nonlin_flag
  
  return(list_fit_param)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### calc and plot fit for age structure of foreign born groups ------------------------

fcn_calc_plot_age_distr_census <- function(list_single_run,
                                          list_pars,
                                          l_ONS_data=NA,
                                          plot_flag=F, print_flag=F) {

  if (all(is.na(l_ONS_data))) {l_ONS_data <- list_pars$data$l_ONS_data}
  
  list_pars$joint$LLH_age_struct$calc <- T
  list_pars$joint$LLH_age_struct$LLH <- T
  
if (print_flag) {tic()}
df_tot_pop <- lapply(list_pars$joint$cntr_names, function(sel_eth) 
  fcn_single_run_joint_alg_dde_model(
  sel_eth = sel_eth,
  fit_params = list_single_run[list_pars$joint$all_adj_params],
  joint_pars = list_pars$joint,
  list_cntr_spec_pars = list_pars$cntr_spec)$df_tot_pop)
if (print_flag) {toc()}
names(df_tot_pop) <- list_pars$joint$cntr_names

ons_cens_yrs <- unique(l_ONS_data$ons_2011_2021_eth_age$year)

# print(fcn_single_run_joint_alg_dde_model(
#   sel_eth = "India",
#   fit_params = list_single_run[list_pars$joint$all_adj_params],
#   joint_pars = list_pars$joint,
#   list_cntr_spec_pars = list_pars$cntr_spec))
# print(names(df_tot_pop))

# joint_pars
if (plot_flag) {
p <- with(list(df_data=l_ONS_data$ons_2011_2021_eth_age %>%
  filter(year %in% ons_cens_yrs) %>% mutate(type="data")),
lapply(names(df_tot_pop), function(x) 
    df_tot_pop[[x]] %>% data.frame() %>% 
    mutate(year=ons_cens_yrs,ethn=x)) %>%
  bind_rows() %>%
  pivot_longer(!c(year,ethn),names_to = "age") %>%
  mutate(age=2*as.numeric(gsub("X","",age)),type="simul") %>%
ggplot(aes(x=age,y=value,color=factor(year),group=year)) + 
  facet_wrap(~ethn,scale="free_y") + 
  geom_line(linewidth=1) + 
  geom_point(data=df_data) + 
  geom_line(data=df_data,linetype="dashed",alpha=1/2) +
  scale_x_continuous(breaks=(1:9)*10) +
  labs(color="year",caption=list_single_run$fit_par_caption) +
  theme_bw() + list_pars$joint$standard_theme )

print(p)
}

return(df_tot_pop)

}


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### plot fit for selected ethnic group ------------------------

# plot
fcn_plot_single_ethn_fit_tsince_age <- function(
    df_incid,
    l_ets,
    sel_eth_group,
    log_flag_val=F,
    var_plot,
    default_params,
    fit_params,
    stand_theme=NA) {
  
  if (is.na(stand_theme)) {stand_theme <- default_params$standard_theme }
  
  df_dom_reshaped <- fcn_matrix_to_df_incid_age_tfrom_imm(
    model_output = df_incid$df_dom,
    default_params = default_params,
    age_levels=levels(list_ets_all_cntrs[[sel_eth_group]]$df_ets_plot$age),
    new_params = list(sigma_S=fcn_create_progr_vect_matr(l_params=fit_params,
                 default_params=default_params)$sigma_S_vals,
                      sigma_F=fit_params$sigma_F))
  # calc LLH
  LLH_flag <- l_singlerun_params$l_incid_age_tfrom_imm[[sel_eth_group]]$LLH
  # ETS data
  df_ets = l_ets[[sel_eth_group]]$df_ets_plot
  # fit params
  fit_params = c(fit_params[!grepl("foi",names(fit_params))],
                 fit_params$foi_cob[sel_eth_group])
  fit_param_names=names(fit_params)
  
  par_caption=gsub("sigma","σ",
          paste0(c(gsub(sel_eth_group,"FOI",fit_param_names),
              ifelse(default_params$flag_imm_scale,"scalefrom","scaleinflow")),
              "=", c(signif(unlist(fit_params),digits=2),
                  ifelse(default_params$flag_imm_scale,default_params$scale_year,NA) ),
                  collapse=",") )
  
  # message(paste0(c(signif(unlist(default_params[fit_param_names]),digits=2),
  #           ifelse(default_params$flag_imm_scale,default_params$scale_year,NA) ),",") )
  
  if (grepl("t|t_since",var_plot)) {
    df_concat <- bind_rows(
      # model
      df_dom_reshaped %>%
        group_by(n_tse,year) %>%
        summarise(value=sum(value),type="model"),
      # data
      df_ets %>% group_by(n_tse,year) %>%
        summarise(value=sum(value,na.rm = T),type="ETS") ) %>%
      filter(year %in% unique(df_ets$year)) 
    
    # print(tail(df_concat))
    
p_model_data <- df_concat %>%
ggplot(aes(x=n_tse,y=value,color=type)) +
      facet_wrap(~year) + # ,scales = "free_y"
      geom_line(aes(linewidth=type)) + 
      geom_point(aes(size=type),alpha=1/2) + 
      scale_linewidth_manual(values=c(0,1/2)) + 
      scale_size_manual(values=c(2,3/4)) +
      scale_color_manual(values=c("red","black"))  +
      xlab("yrs since entry") + ylab("n cases") + 
      labs(color="",linewidth="",size="",caption=par_caption) +
      ggtitle(label=sel_eth_group,
              subtitle=ifelse(!is.na(LLH_flag),paste0("logLLH=",round(LLH_flag)),"")) +
      theme_bw() + stand_theme + theme(axis.text.y=element_text(size=9))
    
    if (log_flag_val) { p_model_data <- p_model_data + scale_y_log10() }
    p_model_data
    
  } else {
    
    # PLOT BY AGE
p_model_data <- bind_rows(
      df_dom_reshaped %>%
        group_by(age,year) %>%
        summarise(value=sum(value),type="model"),
      df_ets %>% group_by(age,year) %>%
        summarise(value=sum(value),type="ETS") ) %>%
      filter(year %in% unique(df_ets$year) ) %>% 
ggplot(aes(x=age,y=value,color=type,group=type)) + facet_wrap(~year) +
      geom_line(aes(linewidth=type)) + #,alpha=1/3
      geom_point(aes(size=type),alpha=1/2) + 
      scale_linewidth_manual(values=c(1/4,2/3)) + 
      scale_size_manual(values=c(2,2/3)) +  
      scale_color_manual(values=c("red","black")) +
      xlab("") + ylab("n cases") + 
      labs(color="",linewidth="",size="",caption=par_caption ) +
      ggtitle(label=sel_eth_group,
              subtitle=ifelse(!is.na(LLH_flag),paste0("logLLH=",round(LLH_flag)),"")) + 
      theme_bw() + stand_theme + # scale_y_log10() +
      theme(axis.text.x=element_text(size=10),axis.text.y=element_text(size=10))
    
    if (log_flag_val) { p_model_data <- p_model_data + scale_y_log10() }
    p_model_data
  }
  p_model_data
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot total case numbers per year for all ethn groups ---------------------------
# ETS vs model
# mode split by Latent type

# fcn_plot_all_eth_ets_model_yearly_total <- function(list_ets,
#                                                     list_model_incid,
#                                                     list_cntr_spec_params,
#                                                     fit_params, joint_params,
#                                                     hjust_val=0,y_text_adj=1,
#                                                     plot_theme=NA) {
#   
#   colnames_df_result <- colnames(list_model_incid[[1]]$result)
#   plot_theme <- joint_params$standard_theme
#   
#   l_caption <- fcn_joint_fit_caption_df_llh( # x_axis_var=sel_var,
#     list_fit_params = fit_params[joint_params$fit_param_names],
#     list_incid_age_tfrom_imm = list_model_incid,
#     list_cntr_spec_params = list_cntr_spec_params,
#     joint_params = joint_params,
#     l_ets_plot = list_ets)  
#   
#   # print(l_caption$df_llh_plot)
#   
#   # dataframe for plotting (NAs -> dataframe)
#   for (k_ets in names(list_ets)) {
#     if (!is.data.frame(list_model_incid[[k_ets]]$result)) {
#       list_model_incid[[k_ets]]$result <- data.frame(
#             matrix(NA,ncol=length(colnames_df_result),
#                   nrow=with(joint_params,n_age*max_t/d_age*2*(sim_end_yr-imm_flow_sim_start_yr+1)/4)))
#       colnames(list_model_incid[[k_ets]]$result) <- colnames_df_result
#     }
#   }
#   
#   df_comb = bind_rows(
#     # ETS data
#     bind_rows(lapply(names(list_ets), function(x) 
#       list_ets[[x]]$df_ets_plot %>% mutate(eth=x))) %>% 
#       group_by(year,eth) %>% summarise(value=sum(value,na.rm = T)) %>% 
#       mutate(type="data",L_type="total"),
#     # model
#     bind_rows(lapply( intersect(names(list_model_incid),names(list_ets)), function(x) 
#       list_model_incid[[x]]$result %>% mutate(eth=x))) %>% 
#       filter(year %in% unique(list_ets$India$matr_ets$year) ) %>%
#       group_by(year,eth,L_type) %>% 
#       summarise(value=sum(value)) %>% mutate(type="model") %>%
#       group_by(year,eth) %>% mutate(L_total=sum(value)) %>%
#       pivot_longer(cols = c(value,L_total)) %>%
#       mutate(name=ifelse(name %in% "L_total",name,L_type)) %>% 
#       select(!L_type) %>% rename(L_type=name) %>% unique()  ) 
# 
#   l_caption$df_llh_plot <- left_join(df_comb %>% filter(type %in% "data" & year %in% 2006 ) %>%
#                     rename(ets_initial=value),
#                   l_caption$df_llh_plot %>% rename(eth=ethn) %>%
#                     mutate(eth=gsub("-|\n","_",eth)) )
#   
# df_comb %>%
# ggplot(aes(x=year,y=value)) + 
#     geom_line(aes(color=type,linewidth=type,group=L_type,linetype=L_type)) + 
#     geom_point(aes(color=type)) +
#     facet_wrap(~eth,scales="free_y") +
#     geom_text(data=l_caption$df_llh_plot,
#               aes(x=min(list_ets$India$df_ets_plot$year), y=ets_initial*y_text_adj, label=LLH),
#               hjust=hjust_val) +
#     scale_color_manual(values = c("red","black")) +
#     scale_linewidth_manual(values=c(1/6,1/2)) +
#     scale_linetype_manual(values = c("dotted","dashed","solid","solid")) +
#     scale_x_continuous(breaks=unique(list_ets$India$matr_ets$year)) +
#     ylab("# cases in ETS") +
#     labs(caption=paste0(l_caption$caption_str,",FOI:",fit_params$foi_opt)) + 
#     ggtitle(label=paste0("LLH=",sum(l_caption$df_llh_plot$LLH_val) ) ) +
#     xlab("") + ylim(c(0,NA)) + theme_bw() + plot_theme  
#   
#  # if (log_flag==T) { p <- p + scale_y_log10(); p } else { p }
# 
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# dataframe with LLHs and FOI

fcn_joint_fit_caption_df_llh <- function(
    x_axis_var="n_tse",
    list_fit_params,
    list_incid_age_tfrom_imm,
    list_cntr_spec_params,
    joint_params,
    l_ets_plot,
    k_sel_fit_pars=NA) {

  l_joint_fit <- list()
  list_fit_params_caption <- list_fit_params[
    grep(pattern="foi_cob|foi_uk",x=joint_params$fit_param_names,value=T,invert=T)]
  # 
  
  l_joint_fit$caption_str <- paste0( 
    paste0(names(list_fit_params_caption),"=",
              signif(unlist(list_fit_params_caption),digits=2),
              collapse=","),     ",",
    with(joint_params, ifelse(flag_imm_scaling$truthval,
      paste0("imm.scale ",flag_imm_scaling$start_yr,"-"),"")), 
    "\n",
    "FoI_uk: ", paste0(  fcn_shorten_geogr_names(names(list_fit_params$foi_uk)),"=",
              signif(unlist(list_fit_params$foi_uk),digits=2),
              collapse=","),
    "\n",
    "FoI_CoB: ", paste0(  fcn_shorten_geogr_names(names(list_fit_params$foi_cob)),"=",
              signif(unlist(list_fit_params$foi_cob),digits=2),
              collapse=","),
    collapse=",")

  l_joint_fit$df_llh_plot = data.frame(year=2006,
              ethn=gsub("-Afr","\nAfr",
              gsub("_","-",names(list_cntr_spec_params))),
            LLH_val=round(unlist(lapply(names(list_cntr_spec_params),
                          function(xx) list_incid_age_tfrom_imm[[xx]]$LLH))))  %>%
    mutate(LLH=paste0("LLH=",LLH_val,"\n","  foi=",
                  signif(unlist(list_fit_params$foi_cob),3)),
      !!sym(x_axis_var):=unique(unlist(list_incid_age_tfrom_imm$India$result[,x_axis_var]))[1],
           max_ETS_value=unlist(lapply(names(l_ets_plot),
                          function(x)
                              max( (l_ets_plot[[x]]$df_ets_plot %>%
                                            group_by(year,!!sym(x_axis_var)) %>%
                                            summarise(value=sum(value)))$value) )))
  l_joint_fit
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# truncate ETS data ---------------------------

fcn_trunc_ets_by_tsince_age <- function(type,n_t_since=NA,n_age=NA,
                                           list_ets) {
  if (grepl("age",type)) {
  
    for (k_cntr in names(list_ets)) {
      list_ets[[k_cntr]]$matr_ets[,(2+n_age+1):ncol(list_ets[[k_cntr]]$matr_ets)] <- NA
      list_ets[[k_cntr]]$df_ets_plot$value[
        as.numeric(list_ets[[k_cntr]]$df_ets_plot$age)>n_age] <- NA
    }

  } else {
    for (k_cntr in names(list_ets)) {
      list_ets[[k_cntr]]$matr_ets[
        list_ets[[k_cntr]]$matr_ets$n_tse>n_t_since,-(1:2)] <- NA
      list_ets[[k_cntr]]$df_ets_plot$value[
        list_ets[[k_cntr]]$df_ets_plot$n_tse>n_t_since*5] <- NA
    }
    
  }
  
  return(list_ets)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# shape ETS data ---------------------------


# ETS_time_since_entry_aggr,,levels(incid_age_tfrom_imm$age)
fcn_df_ETS_plot <- function(ETS_file_path,
                            sel_eth, # cob_params,
                            joint_params,
                            n_age=NA,
                            age_res=NA, 
                            tse_res=NA) {
  
  if (is.na(age_res)) {age_res = joint_params$d_age }
  if (is.na(tse_res)) {tse_res = joint_params$d_age }
  if (is.na(n_age)) {n_age = with(joint_params,max_agelim/d_age) } 
  
  ETS_tsince_aggr <- with(joint_params,
  # read_csv("data/ETS files/ETS_time_since_entry.csv") %>%
    read_csv(ETS_file_path) %>%
  filter(!is.na(timesinceent) & !is.na(age) &
           grepl("Indian|Bangl|Black_Afr|Pakist",ethgrp) &
      timesinceent <= max_t_fromimmigr ) %>% #
  mutate(age_grp_num=floor(age/age_res),
         age_grp=paste0("[",age_grp_num*age_res,"-",
                  (age_grp_num+1)*age_res,")"),
         age_grp=ifelse(age_grp_num>=max_agelim/age_res-1,
                         paste0(max_agelim-age_res,"+"),age_grp),
         age_grp=reorder(age_grp,age_grp_num),
         yr_since_imm=(floor(timesinceent/tse_res)+1)*tse_res,
         # yr_since_imm=ifelse(yr_since_imm>60,60,yr_since_imm),
         age_at_immigr=(floor(age/age_res)-
                floor(timesinceent/age_res))*age_res,
         age_at_immigr=ifelse(age_at_immigr>max_agelim-age_res,
                              max_agelim-age_res,age_at_immigr))
      )
  
  # age_levels
  age_levels <- c(paste0("[",(0:(n_age-2))*age_res,",",(1:(n_age-1))*age_res,")"),
                  paste0((joint_params$n_age-1)*age_res,"+"))
  
  df_ets <- ETS_tsince_aggr %>% 
    select(!age) %>%
    filter( grepl(ifelse(grepl("Africa",sel_eth),
            "Africa",sel_eth),ethgrp) &
            yr_since_imm<joint_params$max_t_fromimmigr ) %>% 
    mutate(n_tse=yr_since_imm/tse_res ) %>%
    rename(age=age_grp) %>%
    mutate( age=as.character(age),
            age=factor(gsub("-",",",age), levels=age_levels) ) %>%
    group_by(year,age,n_tse) %>% 
    summarise(value=sum(n)) %>% 
    group_by(year) %>% 
    complete(age=age_levels,
             n_tse=c(1:(joint_params$max_t_fromimmigr/tse_res)) ) %>%
    mutate(age=factor(age,levels=age_levels),
           age_br=as.numeric(age) )
  
  # row indices
  ets_row_inds <- seq.default(
    ( min(ETS_tsince_aggr$year) - joint_params$imm_flow_sim_start_yr), # /joint_params$t_step_uk
    (1/2+max(ETS_tsince_aggr$year) - joint_params$imm_flow_sim_start_yr), # /joint_params$t_step_uk
    by=1)
  
  # ETS DATA in matrix format (has years 2006-2018)
  # in matrix form, for LLH calculation
  m_ets <- df_ets  %>% # mutate(n_tse=n_tse/tse_res) %>%
    arrange(year,n_tse,age) %>% 
    ungroup() %>%
    select(!age) %>%
    pivot_wider(names_from=age_br,names_sort=T) %>%
    complete(year,n_tse)
  
  list("df_ets_plot"=df_ets,
        "ets_row_inds"=ets_row_inds,
        "matr_ets"=m_ets)
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# plot country of origin prevalence

fcn_CoB_prevalence_plot <- function(list_joint_fit_captions,
                                    plot_params,
                                    joint_sol,
                                    joint_params) {
  
  sel_eth = list_joint_fit_captions$x_sel
  plot_theme=joint_params$standard_theme
  cob_matr_pop_dyn <- sapply(1:joint_params$n_age, function(x) rowSums(joint_sol[,
          seq(x,ncol(joint_sol),by=joint_params$n_age)]))
  # message(paste0(dim(cob_matr_pop_dyn),collapse=","))
  
  if (grepl("last|stat|end",plot_params$plot_type)) {
    
    l_preval_t_end <- lapply(1:3, function(x) 
      100*joint_sol[plot_params$statplot_sel_year,(1:joint_params$n_age)+x*joint_params$n_age]/
        cob_matr_pop_dyn[plot_params$statplot_sel_year,] ) 
    y_max <- lapply(l_preval_t_end, max)
    
    # print(l_preval_t_end)
    
    data.frame(age=(1:joint_params$n_age)*joint_params$d_age,
      Ls=l_preval_t_end[[1]],
      Lf=l_preval_t_end[[2]]) %>%
      pivot_longer(!age) %>%
    ggplot(aes(x=age,y=value)) + facet_wrap(~name,scales="free_y") +
      geom_point(alpha=1/2) + geom_line() + ylab("% popul") +
      scale_y_continuous(limits=c(0,NA)) +
      ggtitle(paste0(sel_eth," latent inf. prevalence % by age")) +
      theme_bw() + joint_params$standard_theme
    
    # dev.off()
  } else {
    # prevalence dynamics  
    l_dyn_preval = lapply(1:3, function(x) # seq.default(1,nrow(joint_sol),by=2)
      (joint_sol[,(1:joint_params$n_age)+x*joint_params$n_age]/cob_matr_pop_dyn) %>% 
        as.data.frame() %>%
        mutate(year=with(joint_params,imm_flow_sim_start_yr:sim_end_yr)) %>%
        pivot_longer(!year) %>% 
        mutate(varname=c("Ls","Lf","I")[x],
               age=(as.numeric(gsub("V","",name)))*joint_params$d_age, # -x*joint_params$n_age
               age_dec=ceiling(age/10),
               dec_ind=1+((age-joint_params$d_age) %% 10)/joint_params$d_age ) %>%
        rowwise() %>% mutate(age_dec_char=paste0((age_dec-1)*10,"-",age_dec*10)) )
    names(l_dyn_preval)=c("Ls","Lf","I")
    
    # plot
    l_dyn_preval[[plot_params$var_name]] %>%
      filter(ifelse(is.numeric(plot_params$min_year),year>=plot_params$min_year,min(year))) %>%
    ggplot(aes(x=year,y=value*100,color=factor(dec_ind),group=dec_ind)) + 
        facet_wrap(~age_dec_char,scales=plot_params$y_scale) + geom_line() + 
        xlab("") + ylab("% popul") + 
        labs(color="2.5 yr agegroup \n within decade",
             caption=gsub("_",",",gsub("([a-zA-Z]+)(?=\\d|\\.)", "\\1=",
                      list_joint_fit_captions$par_names, perl=TRUE)) ) + # gsub("0.","=0.",)
        ggtitle(paste0(plot_params$var_name," prevalence in ",sel_eth, " (% popul)")) +
        scale_y_continuous(limits = c(0,NA)) +
        theme_bw() + plot_theme 
    }
}


 
    # par(mfrow=c(1,2))
    # plot( (1:joint_params$n_age)*joint_params$d_age, l_preval_t_end[[1]],
    #       xlab="Age",ylab="% L_s",type="b",
    #       ylim=c(0,lapply(l_preval_t_end,max)[[1]]*1.05))
    # plot( (1:joint_params$n_age)*joint_params$d_age,l_preval_t_end[[2]],
    #       col="blue",type="b",ylab="% L_f (blue), I",
    #       ylim=c(0,lapply(l_preval_t_end, max)[[2]]*1.05),xlab="age"); abline(v=plot_params$val_abline)
   

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# annual change of popul in CoB
# if (F) {
#   
# deriv_pop_struct <- function(time, state_vars, pop_params) {
# # get params
#   with(pop_params,{
#     if (time>n_switch_yr){
#       death_rates <- m_CoB_deaths_by_age[time-n_switch_yr,]
#       n_birth_year_n <- ann_births_from_1950[time-n_switch_yr]
#     } else {
#       death_rates <- death_rate_1950
#       n_birth_year_n <- ann_births_before_1950[time]
#     }
#     
#     dN_dt <- c(n_birth_year_n,rep(0,n_age-1)) + (1/d_age)*c(0,state_vars[1:(n_age-1)]) -
#       (1/(d_age) + death_rates)*state_vars
#     return(c(dN_dt)) })
# }
# 
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# DEACTIVATED/UNCALLED functions

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# functions to create params and ODE system

# # create matrices for ageing and disease progression
# fcn_params_list_create <- function(max_age,max_t_fromimmigr,age_bracket_size,
#   tot_imm,
#   emigr_rate,
#   fast_rate_dur,
#   death_rates,
#   sigma_S_vect,sigma_F,
#   last_yr, # 
#   emigr_data_startyear,
#   imm_data_start_year) {
#   
#   # dimensions
#   n_age_compartm <- length(seq.default(from=0,to=max_age,by=age_bracket_size))-1
#   n_timefromimmigr_compartm <- length(seq.default(from=0,
#                                                   to=max_t_fromimmigr,by=age_bracket_size))-1
#   message(n_timefromimmigr_compartm)
#   n_dim <- n_age_compartm*n_timefromimmigr_compartm
#   delta_vect <- rep( c(rep(1/age_bracket_size,n_age_compartm-1),0),
#                      n_timefromimmigr_compartm)
#   
#   K_age = matrix(0,n_dim,n_dim); K_progr_slow=K_age; K_progr_fast=K_age
#   K_emigr=K_age; K_death=K_age
#   for (k_age_targ in 2:n_age_compartm) {
#     for (k_t_imm_targ in 2:n_timefromimmigr_compartm) {
#       linear_ind_targ <- (k_t_imm_targ-1)*n_age_compartm + k_age_targ
#       linear_ind_source <- (k_t_imm_targ-2)*n_age_compartm + k_age_targ-1
#       K_age[linear_ind_targ,linear_ind_source] <- 1/age_bracket_size
#     }
#   }
#   diag(K_age) = (-delta_vect)
#   # print(K_age)
#   diag(K_progr_slow) <- -rep(sigma_S_vect,n_timefromimmigr_compartm)
#   diag(K_progr_fast) <- -rep(rep(sigma_F,n_age_compartm),n_timefromimmigr_compartm)
#   # emigration rates: a slow rate applying to everyone staying >5yrs
#   diag(K_emigr) = -rep(emigr_rate$slow, n_timefromimmigr_compartm)
#   # FAST rate applying for ppl <5 OR 10 yrs in the country
#   inds_fast_emigr <- 1:(n_age_compartm*(fast_rate_dur/age_bracket_size) )
#   diag(K_emigr)[inds_fast_emigr] = -rep(emigr_rate$fast, fast_rate_dur/age_bracket_size )
#   # message(n_timefromimmigr_compartm)
#   message(paste0("Kdeath dim: ",dim(K_death)))
#   diag(K_death) = -rep(death_rates,n_timefromimmigr_compartm)
#   # inflow_vect=matrix(0,nrow = n_dim,ncol=1),
#   
#   
#   return(list(K_age=K_age,
#               K_progr_slow=K_progr_slow,K_progr_fast=K_progr_fast,
#               K_emigr=K_emigr,K_death=K_death,
#               max_t=max_t_fromimmigr, 
#               tot_imm=tot_imm,
#               n_age=n_age_compartm,
#               n_dim=n_dim,
#               last_yr=last_yr,
#               fast_emigr_dur=fast_rate_dur,
#               age_resol=age_bracket_size,
#               t_emigr_data_start=emigr_data_startyear-imm_data_start_year,
#               imm_data_start_year=imm_data_start_year) )
# }



# set init cond for joint model ----------------------
# if (F){
# fcn_init_cond_joint_sol <- function(cob_params,joint_params,m_cob_pop,num_init_infect) {
#   t_max <- with(cob_params,
#                 length(CoB_pop_start_year:sim_end_yr) )*(1/joint_params$t_step_uk)
#   joint_sol <- matrix(0,ncol=joint_params$n_age*4 + 
#                         joint_params$n_dim*2,nrow=t_max)
#   
#   # init cond (assuming no latents in the UK at t=0 (in 1975) )
#   for (k in 1:(1/joint_params$t_step_uk) ) {
#     # susceptibles
#     joint_sol[k,1:joint_params$n_age] <- round(m_cob_pop[1,])
#     # infections
#     joint_sol[k,(1:joint_params$n_age)+3*joint_params$n_age] <- num_init_infect 
#   }
#   joint_sol
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# if (F) {
# fcn_wrangle_popdyn_to_df <- function(pop_dyn_matr,pop_dom_pars,age_max) {
#   
#   pop_dyn_matr %>% data.frame() %>%
#     mutate(time=0:(nrow(pop_dyn_matr)-1)) %>%
#     pivot_longer(!time) %>% 
#     mutate(n_t_imm=ceiling(as.numeric(gsub("X","",name))/pop_dom_pars$n_age)*pop_dom_pars$age_resol,
#            agegroup=as.numeric(gsub("X","",name)) %% (age_max/pop_dom_pars$age_resol),
#            agegroup=ifelse(agegroup==0,age_max/pop_dom_pars$age_resol,agegroup),
#            age_val=agegroup*pop_dom_pars$age_resol,
#            n_tse=ceiling(n_t_imm/5)*5,
#            age_br=ceiling(age_val/5)) %>%
#     group_by(time,n_tse,age_br) %>%
#     summarise(value=sum(value)) %>%
#     mutate(age=paste0("[",(age_br-1)*5,",",age_br*5,")"),
#            age_br=ifelse(age_br>(-1+age_max/5),age_max/5,age_br),
#            age=factor(ifelse(age_br>=age_max/5,"85+",age))) %>%
#     ungroup() %>% arrange(n_tse,age_br) %>%
#     mutate(age=factor(age,levels=unique(age))) %>%
#     relocate(value,.after=last_col())
#   
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # ODE system for whole immigrant population -----------------
# if (F) {
# deriv_pop_linear_age_timefromimmigr <- function(time, state_vars, parms) {
#   with(parms,{
#     n_fast <- fast_emigr_dur/age_resol
#     if (time>t_emigr_data_start) { # n_fast*age_resol
#       diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,]
#     }
#     # output derivatives
#     dx_dt <- c( m_inflow_total_volumes[time,], rep(0,n_dim-n_age)) + 
#       (K_age+K_emigr+K_death) %*% state_vars
#     
#     return(dx_dt)
#   })
# }
# }


### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# assign best LLH iter from LHS to a single param vector (stored as a list)

# if (F) {
#   
# fcn_assign_single_paramvect_from_LHS <- function(df_lhs,sel_type="max",row_num_manual=NA,
#                                                  joint_params,cntr_name) {
#   
#   list_fit_param <- list()
#   if (grepl("max",sel_type)) {
#     k_sel_lhs <- as.numeric(
#       (df_lhs %>% rownames_to_column() %>% filter(if_all(contains("LLH"), ~ . !=0)) %>% 
#          filter(LLH_sum==max(LLH_sum,na.rm=T)) )$rowname ) } else {
#            k_sel_lhs <- row_num_manual
#          }
#   df_sel_lhs <- df_lhs[k_sel_lhs,]
#   list_fit_param <- as.list(df_sel_lhs[,joint_params$fit_param_names[1:5]])
#   list_fit_param$foi_cob <- as.list( df_sel_lhs[,paste0("foi_cob.",cntr_names)] )
#   names(list_fit_param$foi_cob) <- gsub("foi_cob.","",cntr_names)
#   # rm(list = c("df_sel_lhs","k_sel_lhs")); 
#   print(signif(unlist(list_fit_param),3))
#   
#   list_fit_param <- fcn_add_caption_l_fit_param(
#     list_fit_param = list_fit_param,
#     joint_pars = joint_param)
#   
#   return(list_fit_param)
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

# if (F) {
# fcn_sigmaS_vals <- function(baseval,slow_progr_expdep,n_age,slow_progr_age) {
#   baseval*exp((0:(n_age-1))*slow_progr_expdep)
# }
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### incident cases from slow progression for an immigrant of ENTRY age 'a', after time 't ----

# if (F){
#   
# fcn_incid_ann_cases_t <- function(
#     Ls_t0,
#                       age_imm,
#                       agedep_slow,
#                       sigma_S,
#                       t_since_imm,
#                       t_window) {
#   
#   return(Ls_t0*(
#     exp( -(exp(age_imm*agedep_slow)*sigma_S/agedep_slow)*(exp(agedep_slow*(t_since_imm-t_window))) ) - 
#       exp( -(exp(age_imm*agedep_slow)*sigma_S/agedep_slow)*(exp(agedep_slow*t_since_imm)) ) ))
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ### function to calc modeled incidence by simple expon model & calculate LLH ------------------
# 
# fcn_exp_mod_LLH <- function(fit_array,
#                             names_fit_array,
#                             cntr_names,
#                             ets_data,
#                             joint_params,
#                             fixed_pars,
#                             type_out="LLH") {
#   
#   year_range = min(joint_params$all_immigr_sources$year):max(ets_data$year)
#   
#   # create list
#   list_exp_model <- fcn_exp_mod_paramlist_from_array(fit_array=fit_array,
#                                                      year_range = year_range,
#                                                      names_fit_array=names_fit_array,
#                                                      cntr_names=cntr_names)
#   
#   # print(sapply(list_exp_model,length))
#   # calculate
#   # tic()
# 
#   x_out <- left_join(ets_data,
#                      list_exp_model[names(list_exp_model)[sapply(list_exp_model, length)>1]] %>% 
#                        bind_rows(.id="name") %>% 
#                        pivot_longer(!name,names_to="eth") %>%
#                        group_by(name,eth) %>%
#                        mutate(year_index=row_number()) %>%
#                        pivot_wider(names_from = name) ,
#                      by=c("eth","year_index")) %>%
#     ungroup() %>%
#     mutate(max_Lf=fixed_pars$max_Lf*exp(-foi_coeff*ifelse(
#                           year_entry-foi_decl_start_yr<0,0,year_entry-foi_decl_start_yr) ),
#            max_Ls=fixed_pars$max_Ls*exp(-foi_coeff*ifelse(
#                           year_entry-foi_decl_start_yr<0,0,year_entry-foi_decl_start_yr))) %>%
#     mutate(
#       model_Ls_preval=max_Ls*dbeta(x=(1/2+age_entry)/(fixed_pars$Ls_age_scale*joint_params$max_agelim),
#                                    shape1=betadistr_Ls_alpha,
#                                    shape2=betadistr_Ls_beta), 
#       model_Lf_preval=max_Lf*dbeta(x=(1/2+age_entry)/(fixed_pars$Lf_age_scale*joint_params$max_agelim),
#                                    shape1=betadistr_Lf_alpha,
#                                    shape2=betadistr_Lf_beta),
#            modeled_cases=imm_vol*(
#              fcn_incid_ann_cases_t(Ls_t0=model_Ls_preval,
#                                    age_imm=age_entry,
#                                    agedep_slow=list_exp_model$slow_progr_expdep,
#                                    sigma_S = list_exp_model$slowprogr_baseval,
#                                    t_since_imm = timesinceent, t_window = 1) + 
#                       model_Lf_preval*exp(-list_exp_model$sigma_F*timesinceent)*(
#                         exp(list_exp_model$sigma_F)-1) ),
#            log_LLH=dpois(x=n,lambda=modeled_cases,log=T) )
# 
# if (grepl("LLH|llh",type_out)) {
#     return(sum((x_out %>% group_by(eth) %>% summarise(log_LLH=sum(log_LLH)))$log_LLH) )
#   } else {
#     return(x_out)
#   }
#   
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ### create list from array (Exp model) ------------------
# 
# fcn_exp_mod_paramlist_from_array <- function(fit_array,
#                                              names_fit_array,
#                                              cntr_names,
#                                              year_range) {
#   
#   list_exp_model <- as.list(unique(gsub("[0-9]","",names_fit_array)))
#   names(list_exp_model) <- unique(gsub("[0-9]","",names_fit_array))
#   # print(names(list_exp_model))
#   # assign parameters to list
#   for (k_name in names(list_exp_model) ) {
#     if (sum(grepl(k_name,names_fit_array))>1) {
#       list_exp_model[[k_name]] <- lapply(fit_array[grepl(k_name,names_fit_array)], 
#                                          function(x) rep(x, length(year_range)))
#       names(list_exp_model[[k_name]]) <- cntr_names
#     } else {
#       list_exp_model[[k_name]] <- fit_array[grepl(k_name,names_fit_array)]
#     }
#   }
#   list_exp_model
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### create dataframe from list -----------------------

# fcn_exp_model_list_to_df <- function(list_exp_model) {
#   list_exp_model[names(list_exp_model)[sapply(list_exp_model, length)>1]] %>% 
#     bind_rows(.id="name") %>% 
#     pivot_longer(!name,names_to="eth") %>%
#     group_by(name,eth) %>%
#     mutate(year_index=row_number()) %>%
#     pivot_wider(names_from=name)
# }

# } # end of if gate to NOT create these functions

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### MCMC for simple expon model (where age distrib of prevalence ~ beta distrib) ------------------
### peak of prevalence can change exponentially from yr to yr

# if (F) {
# fcn_exp_mod_simple_mcmc <- function(list_all_inputs,
#                                     n_length,
#                                     l_cov,
#                                     lower_bounds=NA,
#                                     upper_bounds=NA,
#                                     sd_scale_factor=NA,
#                                     step_size_vect=NA,
#                                     print_every_nth=list(all_T_F=F,all=100,
#                                                          accept_T_F=T,accept_n=5,
#                                                          acc_val=F),
#                                     trunc_alg="rejection") {
# 
#   llh_vals <- c(); l_array_acc <- list(); acc_rate <- c()
#   datafr_array_acc <- data.frame(matrix(NA,nrow = n_length,ncol = length(list_all_inputs$fitting_array)))
#   # l_vartypes <- unique(gsub("[0-9]","",names(list_all_inputs$fitting_array)))
#   names_fitting_array <- names(list_all_inputs$fitting_array)
#   adapt_scaling_val <- 1
# 
#   for (k_mcmc in 1:n_length) {
#     # print(k_mcmc)
#     if (k_mcmc==1) {
#       # first iteration
#       k_acc = 0
#       llh_vals[k_mcmc] <- fcn_exp_mod_LLH(fit_array = list_all_inputs$fitting_array,
#                                           names_fit_array=names(list_all_inputs$fitting_array),
#                                           cntr_names = names(list_all_inputs$l_cntr_spec_params),
#                                           ets_data = list_all_inputs$ETS_time_since_entry_imm,
#                                           joint_params = list_all_inputs$joint_CoB_UK_params,
#                                           fixed_pars=list_all_inputs$fixed_pars)
#       llh_last_acc <- llh_vals[k_mcmc]
#       fitting_array_acc <- list_all_inputs$fitting_array
#     } else {
#       # k_mcmc>1 iterations
# 
#       if (list_all_inputs$l_adapt$adapt_T_F & k_acc > list_all_inputs$l_adapt$start ) {
#         epsilon = min(list_all_inputs$l_adapt$epsilon, 1/sqrt(k_mcmc))  # Decreasing but not too small
#         #
#         adapt_scaling_val <- exp( log(adapt_scaling_val) +
#                       ((1-epsilon)^k_mcmc)*( acc_rate[k_acc-1] -
#                                                         list_all_inputs$l_adapt$exp_acc_rate) )
#         adapt_scaling_val <- min(c(list_all_inputs$l_adapt$max_scaling,adapt_scaling_val))
#         # if (k_mcmc %% print_every_nth$all==0) { print(adapt_scaling_val) }
#       }
# 
#       # print(paste0("k_mcmc=",k_mcmc))
#       # print(paste0("dim=",dim(diag((step_size_vect)^2)*adapt_scaling_val) ))
#       # print(paste0("length_mean=",length(fitting_array_acc)))
# 
#       # generate prop distrib w/o covariance
#       if (all(is.na(lower_bounds))) {
#         def_var_term <- rnorm(n=length(fitting_array_acc),
#                                     mean = fitting_array_acc, sd = step_size_vect*adapt_scaling_val) } else {
#         def_var_term <- as.numeric(rtmvnorm(n=1, mean=as.numeric(fitting_array_acc),
#                                    sigma=diag((step_size_vect)^2)*adapt_scaling_val,
#                                    lower = lower_bounds,
#                                    upper = upper_bounds, algorithm = trunc_alg))
#         # print(fitting_array_prop); print(k_acc)
#                                     }
#       # proposal distrib
#       # BEFORE starting to use covariance matrix
#       if (k_acc <= l_cov$cov_matr_start+l_cov$cov_shift) {
#         # print(def_var_term)
#         fitting_array_prop <- def_var_term
# 
#       } else {
#         # use covariance matrix
# 
#         # no lower bounds
#         if (all(is.na(lower_bounds))) {
#           if (k_acc==(l_cov$cov_matr_start+l_cov$cov_shift)) {print("Covar matrix switched on.")}
#           cov_term <- cov_weight*mvrnorm(mu=fitting_array_acc,
#                             Sigma = cov(datafr_array_acc[l_cov$cov_start:k_acc,])*adapt_scaling_val )
#         } else {
#           cov_matrix <- cov(datafr_array_acc[l_cov$cov_matr_start:k_acc,])
#           l_cov_sep <- list()
#           for (k_var in 1:length(l_cov$l_vartypes)) {
#             cov_matr_sub <- cov_matrix[grepl(l_cov$l_vartypes[k_var],names_fitting_array),
#                        grepl(l_cov$l_vartypes[k_var],names_fitting_array)]
# 
#             l_cov_sep[[k_var]] <- c(rtmvnorm(n=1,
#                       mean=fitting_array_acc[grepl(l_cov$l_vartypes[k_var],names_fitting_array)],
#                       sigma=cov_matr_sub*adapt_scaling_val,
#                       lower=lower_bounds[grepl(l_cov$l_vartypes[k_var],names_fitting_array)],
#                       upper=upper_bounds[grepl(l_cov$l_vartypes[k_var],names_fitting_array)],
#                       algorithm=trunc_alg) )
#             names(l_cov_sep[[k_var]]) <- grep(l_cov$l_vartypes[k_var],
#                                               names_fitting_array,value=T)
#           }
#           # print(l_cov_sep)
#           cov_term <- as.numeric(unlist(l_cov_sep)[names_fitting_array])
#           # print(cov_term)
# 
#         }
#         # exp( log(scaling) + ((1 - list_all_inputs$l_adapt$epsilon)^k)*( acc_rate[k_acc-1] -
#         #       list_all_inputs$l_adapt$exp_acc_rate) )
#         fitting_array_prop <- (1-l_cov$cov_weight)*def_var_term + l_cov$cov_weight*cov_term
#       }
# 
#       # if (all(is.na(step_size_vect))) {step_size_vect <- fitting_array_acc*sd_scale_factor }
# 
#       # likelihood of proposal distrib
#       llh_k <- fcn_exp_mod_LLH(fit_array = fitting_array_prop,
#                                names_fit_array=names(list_all_inputs$fitting_array),
#                                cntr_names = names(list_all_inputs$l_cntr_spec_params),
#                                ets_data = list_all_inputs$ETS_time_since_entry_imm,
#                                joint_params = list_all_inputs$joint_CoB_UK_params,
#                                fixed_pars=list_all_inputs$fixed_pars)
# 
#       if (print_every_nth$all_T_F & (k_mcmc %% print_every_nth$all == 0)) { print(k_mcmc) }
# 
#       # print(paste0("new prob:",llh_k,", last prob: ",llh_last_acc))
# 
#       # ACCEPT PROPOSAL?
#         if (log(runif(1)) < llh_k - llh_last_acc) { # log(runif(1)) < llh_prop - llh_last_acc
#           k_acc <- k_acc+1; fitting_array_acc <- fitting_array_prop
#           llh_last_acc <- llh_k
#           llh_vals[k_acc] <- llh_k
#           acc_rate[k_acc] <- k_acc/k_mcmc
#           # print scaling
#           if (k_acc > list_all_inputs$l_adapt$start) {
#             print(paste0("adapt_scaling_val=",signif(adapt_scaling_val,2)))    }
# 
#           l_array_acc[[k_acc]] <- fitting_array_acc
#           datafr_array_acc[k_acc,] <- l_array_acc[[k_acc]]
# 
#           if (print_every_nth$accept_T_F) {
#             if (k_acc %% print_every_nth$accept_n == 0) {
#               print(paste0("r_acc=",signif(k_acc/k_mcmc,2),"|n=",k_mcmc,"|","LLH=",signif(llh_k)))
#               # print(paste0("LLH=",signif(llh_k)))
#               if (print_every_nth$acc_val) {print(signif(fitting_array_acc,3))}
#             }
#           } # print
# 
#         } # accepted proposal distrib
# 
#     }
#   }
# 
#   datafr_array_acc <- datafr_array_acc[1:k_acc,] %>% # as.data.frame(do.call(rbind, l_array_acc)) %>%
#     setNames(names(list_all_inputs$fitting_array)) %>%
#     rownames_to_column(var = "n_it") %>%
#     mutate(n_it=as.numeric(n_it),
#            LLH=llh_vals,accept_rate=acc_rate)
# 
#   return(datafr_array_acc)
# 
# }
# }

# with lower/upper bounds
# corr_term <- diag(ncol(datafr_array_acc))*1/1e3
# rownames(corr_term) <- colnames(datafr_array_acc)
# colnames(corr_term) <- colnames(datafr_array_acc)
# diag_cov_matr <- l_cov$diag_corr_term*10^round(log10(diag(cov_matrix)))
#         # diag(length(fitting_array_acc))*l_cov$diag_corr_term
# # diag(cov_matrix) <- diag(cov_matrix) + l_cov$diag_corr_term
# cov_term <- as.numeric(rtmvnorm(n=1,mean=fitting_array_acc,
#                           sigma=cov_matrix + diag(diag_cov_matr),
#                                 lower=lower_bounds,
#                                 upper=upper_bounds, algorithm=trunc_alg))
# print(cov_term)




### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# solve lin alg problem with constraints (calc prevalences as unknowns) ----------------------------

if (F) {
# solve_lsei function
solve_lsei <- function(x_sel, k_prev_id,
                       col_names=c("incid_const_Ls","incid_const_Lf"),
                       up_lims) {

  C_m <- as.matrix(x_sel[,col_names])
  n_vals <- as.matrix(x_sel$n)

  prev_sol_lsei <- lsei(A = C_m, B = n_vals,
                        G = rbind(diag(2), -diag(2)),
                        H = c(0, 0, -up_lims["Ls"], -up_lims["Lf"]), type = 2)

  list(preval_id = k_prev_id,
       prev_Lf_entry = prev_sol_lsei$X["incid_const_Lf"],
       prev_Ls_entry = prev_sol_lsei$X["incid_const_Ls"],
       n_pred = c(C_m %*% prev_sol_lsei$X),
       LLH = c(dpois(x = n_vals, lambda = C_m %*% prev_sol_lsei$X, log = TRUE)) )
}
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# solve lin alg problem with constraints  + SCALE COEFF MATRIX ----------------------------

if (F) {
solve_lsei_scaled <- function(x_sel, k_prev_id,
                              col_names=c("incid_const_Ls","incid_const_Lf"),
                              up_lims) {

  C_m <- as.matrix(x_sel[,col_names])
  scale_factors <- apply(C_m, 2, function(x) sqrt(sum(x^2)))
  C_m_scaled <- sweep(C_m, 2, scale_factors, "/")
  n_vals <- as.matrix(x_sel$n)

  prev_sol_lsei <- lsei(A = C_m_scaled, B=n_vals,
                        G = rbind(diag(2), -diag(2)),
                        H = c(0,0, -up_lims["Ls"], -up_lims["Lf"]), type=2)

  sol_unscaled <- prev_sol_lsei$X / scale_factors

  list(preval_id = k_prev_id,
       prev_Lf_entry = sol_unscaled["incid_const_Lf"],
       prev_Ls_entry = sol_unscaled["incid_const_Ls"],
       n_pred = c(C_m_scaled %*% prev_sol_lsei$X),
       LLH = c(dpois(x = n_vals, lambda = C_m_scaled %*% prev_sol_lsei$X, log = TRUE)) )
}
}

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# joint model of country of origin AND immigration

# if (F) {
#   
#   deriv_fast_slow_joint_CoB_domestic <- function(time, state_vars, pop_params, C_M) {
#     with(pop_params,{
#       if (time>n_switch_yr){
#         lambda <- foi_cob*vect_foi[time-n_switch_yr] # exp(-alpha_time*(time/t_max))
#         ## PRINT
#         # print(time - n_switch_yr)
#         #
#         death_rates <- m_CoB_deaths_by_age[time-n_switch_yr,]
#         n_birth_year_n <- ann_births[time-n_switch_yr] 
#       } else {
#         lambda <- foi_cob*vect_foi[1]
#         death_rates <- death_rate_1950
#         n_birth_year_n <- ann_births_before_1950[time]
#       }
#       
#       # state variable indices stacked: [S;Ls;Lf;I]
#       first_n_inds <- 1:n_age
#       S_vect <- state_vars[first_n_inds]
#       Ls_vect <- state_vars[first_n_inds+n_age]
#       Lf_vect <- state_vars[first_n_inds+2*n_age]
#       I_vect <- state_vars[first_n_inds+3*n_age]
#       pop_vect <- m_pop_dyn[time,] # *1e3
#       # Force of infection
#       FoI_vect <- C_M %*% (I_vect/pop_vect)
#       new_infects <- lambda*S_vect*FoI_vect
#       
#       # derivatives for CoB
#       dS_dt <- (-new_infects) + c(n_birth_year_n,rep(0,n_age-1)) + 
#         (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/(d_age) + death_rates)*S_vect
#       dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#         (sigma_S + (1/d_age) + death_rates)*Ls_vect
#       dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#         (sigma_F + (1/d_age) + death_rates)*Lf_vect
#       dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#         (k_recov + (1/d_age) + death_rates + k_TB_death)*I_vect
#       
#       # domestic model: country of arrival
#       Lsdom_vect <- state_vars[(1:n_dim)+4*n_age]
#       Lfdom_vect <- state_vars[(1:n_dim)+4*n_age+n_dim]
#       # volume inflows: L_s, L_f
#       time_dom <- time - (imm_data_start_year-CoB_pop_start_year)
#       if (time+CoB_pop_start_year < imm_data_start_year) {
#         dLsdom_dt <- rep(0,n_dim)
#         dLfdom_dt <- rep(0,n_dim)
#       } else {
#         total_inflow_t <- t_step_uk*c(m_inflow_total_volumes[time_dom+1,])
#         # sapply(1:n_age, function(x) fcn_inflow_total_volumes[[x]](time_dom))
#         # print(total_inflow_t)
#         inflow_Ls_volume <- c(total_inflow_t*Ls_vect/pop_vect,rep(0,n_dim-n_age))
#         inflow_Lf_volume <- c(total_inflow_t*Lf_vect/pop_vect,rep(0,n_dim-n_age))
#         # print(dim( c( (K_progr_slow+K_age+K_emigr+K_death) %*% Lsdom_vect) ))
#         # print(length(inflow_Lf_volume))
#         dLsdom_dt <- inflow_Ls_volume + c((K_progr_slow+K_age+K_emigr+K_death) %*% Lsdom_vect)
#         dLfdom_dt <- inflow_Lf_volume + c((K_progr_fast+K_age+K_emigr+K_death) %*% Lfdom_vect) 
#       }
#       
#       # output
#       c(dS_dt,dLs_dt,dLf_dt,dI_dt,dLsdom_dt,dLfdom_dt)
#     })
#   }
#   
# }
# 
# # run joint model
# if (F) {
# run_joint_model <- function(t_min,t_max_val,joint_params,orig_cntr_params,
#                             cntr_orig_pop_dyn,cont_matr,n_init_infect) {
#   
#   l_pop_params=list(t_step_uk=joint_params$t_step_uk,
#                     n_dim=joint_params$n_dim,
#                     d_age=orig_cntr_params$d_age,
#                     n_age=orig_cntr_params$n_age,
#                     p_F=orig_cntr_params$p_F,
#                     sigma_S=orig_cntr_params$sigma_S,
#                     sigma_F=orig_cntr_params$sigma_F,
#                     k_recov=orig_cntr_params$k_recov,
#                     k_TB_death=orig_cntr_params$k_TB_death,
#                     CoB_pop_start_year=orig_cntr_params$CoB_pop_start_year,
#                     m_CoB_deaths_by_age=orig_cntr_params$m_CoB_deaths_by_age,
#                     imm_data_start_year=joint_params$imm_data_start_year,
#                     n_switch_yr=orig_cntr_params$n_switch_yr,
#                     foi_cob=orig_cntr_params$foi_cob,
#                     vect_foi=orig_cntr_params$vect_foi,
#                     ann_births=orig_cntr_params$ann_births,
#                     death_rate_1950=orig_cntr_params$death_rate_1950,
#                     ann_births_before_1950=orig_cntr_params$ann_births_before_1950,
#                     K_progr_slow=joint_params$K_progr_slow,
#                     K_progr_fast=joint_params$K_progr_fast,
#                     K_age=joint_params$K_age,
#                     K_emigr=joint_params$K_emigr,
#                     K_death=joint_params$K_death,
#                     m_inflow_total_volumes=joint_params$m_inflow_total_volumes,
#                     m_pop_dyn=cntr_orig_pop_dyn)
#   
#   # create matrix that will store solution
#   df_sol=fcn_init_cond_joint_sol(cob_params=orig_cntr_params,
#                                  joint_params=joint_params,
#                                  m_cob_pop=cntr_orig_pop_dyn,
#                                  num_init_infect=n_init_infect)
#   
#   for (t_k in t_min:t_max_val ) {
#     t_val <- floor(t_k/(1/joint_params$t_step_uk))
#     # print(t_k)
#     df_sol[t_k,] <- df_sol[t_k-1,] + 
#       joint_params$t_step_uk*deriv_fast_slow_joint_CoB_domestic(
#         time=t_val,
#         state_vars=df_sol[t_k-1,],
#         pop_params=l_pop_params,
#         C_M=cont_matr)
#   }
#   
#   df_sol
#   
# }
# 
# }
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # dynamical system for latent cases in cntr of immigration
# 
# if (F) {
#   
# latents_age_timefromimmigr_deriv <- function(time, state_vars, parms) {
#   with(parms,{
#     # inflow of latents ### if (dyn_age_dist) {}
#     inflow_vect <- c(m_inflow_Ls_volumes[time,], rep(0,n_dim-n_age), 
#                      m_inflow_Lf_volumes[time,], rep(0,n_dim-n_age)) # matrix()
#     
#     n_fast <- fast_emigr_dur/age_resol
#     if (time>t_emigr_data_start) { # n_fast*age_resol
#       diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,] # rep(, n_fast)
#     }
#     # output derivatives
#     x_t <- state_vars[1:(n_dim*2)]
#     dx_dt <- inflow_vect +  rbind(
#       (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim],
#       (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
#     # output derivatives and incident cases
#     return(dx_dt)
#   })
# }
# }
# 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# # country of origin model, WITH contacts
# 
# if (F) {
# deriv_fast_slow_latent_contacts_extFoI <- function(time, state_vars, pop_params, C_M) {
#   with(pop_params,{
#     # time-dep FoI
#     # time-dep mortality
#     # death_rates <- m_CoB_deaths_by_age[time,]
#     if (time>n_switch_yr){
#       lambda <- foi_cob*vect_foi[time-n_switch_yr] # exp(-alpha_time*(time/t_max))
#       death_rates <- m_CoB_deaths_by_age[time-n_switch_yr,]
#       n_birth_year_n <- ann_births[time-n_switch_yr] } else {
#         lambda <- foi_cob*vect_foi[1]
#         death_rates <- death_rate_1950
#         n_birth_year_n <- ann_births_before_1950[time]
#       }
#     
#     # state variable indices stacked: [S;Ls;Lf;I]
#     first_n_inds <- 1:n_age
#     S_vect <- state_vars[first_n_inds]
#     Ls_vect <- state_vars[first_n_inds+n_age]
#     Lf_vect <- state_vars[first_n_inds+2*n_age]
#     I_vect <- state_vars[first_n_inds+3*n_age]
#     pop_vect <- m_pop_dyn[time,] # *1e3
#     # Force of infection
#     FoI_vect <- C_M %*% (I_vect/pop_vect)
#     new_infects <- lambda*S_vect*FoI_vect
#     
#     # derivatives
#     dS_dt <- (-new_infects) + c(n_birth_year_n,rep(0,n_age-1)) + 
#       (1/d_age)*c(0,S_vect[1:(n_age-1)]) - (1/(d_age) + death_rates)*S_vect
#     dLs_dt <- (1-p_F)*new_infects + (1/d_age)*c(0,Ls_vect[1:(n_age-1)]) -
#       (sigma_S + (1/d_age) + death_rates)*Ls_vect
#     dLf_dt <- p_F*new_infects + (1/d_age)*c(0,Lf_vect[1:(n_age-1)]) - 
#       (sigma_F + (1/d_age) + death_rates)*Lf_vect
#     dI_dt <- sigma_S*Ls_vect +  sigma_F*Lf_vect + (1/d_age)*c(0,I_vect[1:(n_age-1)]) - 
#       (k_recov + (1/d_age) + death_rates + k_TB_death)*I_vect
#     #     print(c(lambda))
#     # output
#     if (model_type %in% "ode") {
#       list(c(dS_dt,dLs_dt,dLf_dt,dI_dt)) } else {
#         c(dS_dt,dLs_dt,dLf_dt,dI_dt) }
#   })
# }
# }
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# # population structure for CoB (eg. India)
# 
# # cntr_orig_params$CoB_pop_start_year <- 1881
# # cntr_orig_params$agestr_data_start_yr <- 1950
# # cntr_orig_params$n_switch_yr <- cntr_orig_params$agestr_data_start_yr - 
# #     cntr_orig_params$CoB_pop_start_year
# # cntr_orig_params$death_rate_1950 <- c(v_death_stat)
# # cntr_orig_params$ann_births_before_1950
# 
# 
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ###
# country of origin model, with uniform FoI (no contact structure)
# if (F) {
#   deriv_fast_slow_latent_ext_FoI <- function(time, state_vars, pop_params) {
#     with(pop_params,{
#       # time-dep population size and agedistr
#       pop_vect <- pop_dyn[time,]
#       # time-dep FoI
#       lambda <- foi_cob*vect_foi[time]
#       # exp(-alpha_time*(time/t_max))
#       # time-dep mortality
#       death_rates <- m_CoB_deaths_by_age[time,]
#       
#       # susceptible pop by age groups
#       S_vect <- pop_vect*exp(-(alpha_age*((1:n_age)-1))*lambda )
#       # output derivatives
#       dLs_dt <- lambda*(1-p_F)*S_vect + (1/d_age)*c(0,state_vars[1:(n_age-1)]) - 
#         (sigma_S + (1/d_age) + death_rates)*state_vars[1:n_age]
#       dLf_dt <- lambda*p_F*S_vect + (1/d_age)*c(0,state_vars[(1:(n_age-1))+n_age]) - 
#         (sigma_F + (1/d_age) + death_rates)*state_vars[(1:n_age)+n_age]
#       # output
#       return(c(dLs_dt,dLf_dt))
#     })
#   }
# }


## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# # running demogr dynamics backwards
# #
# # try with backward running ODE
# # (this doesnt work bc there are instabilities due to non-stationary deaths)
# if (F) {
# deriv_backward_pop_dyn <- function(time, state_vars, parms) {
#   n_dim <- length(state_vars)
#   # birth_per_yr, death_per_yr,
#   with(as.list(parms), {
#     dx_dt <- -c(birth_per_yr[ceiling(time)],rep(0,n_dim-1)) + 
#       (death_per_yr + rep(1/d_age,n_age) )*state_vars -
#       rep(1/d_age,n_age)*c(0,state_vars[1:(n_dim-1)])
#     list(dx_dt) })
# }
# # solve
# if (F) {
# xx <- ode(y=cntr_orig_params$m_india_agestruct[1,]*1e3,
#           times=seq.default(1/365,70,by=1/365),
#           func=deriv_backward_pop_dyn,
#           parms=list(n_age=cntr_orig_params$n_age,d_age=cntr_orig_params$d_age,
#                      birth_per_yr=rev(n_birth_hist),
#                      death_per_yr=cntr_orig_params$m_CoB_deaths_by_age[1,]) )
# }
# }
# 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# if (F) {
#   
#   # back-calculate age-structure 
#   n_birth_hist <- india_historical_popul$pop_n*births_approx$y[
#       births_approx$x %in% min(births_approx$x):1949]
#   t_step <-1/52
#   t_span <- 1:(length(min(india_crude_birth_rate_hist$year):1949)/t_step)
#   back_calc_pop <- matrix(0,nrow=length(t_span),
#                           ncol=cntr_orig_params$n_age)
#   interpol_births <- approx(x=1:length(n_birth_hist),y=n_birth_hist,
#                             xout=seq.default(0,length(n_birth_hist),by=t_step))$y
#   for (k_backyr in t_span) {
#     current_row_ind <- nrow(back_calc_pop)-k_backyr+1
#     if (k_backyr==1) {
#       last_pop_vect <- cntr_orig_params$m_india_agestruct[1,]*1e3 } else {
#         last_pop_vect <- back_calc_pop[current_row_ind+1,] }
#     # invert matrix
#     back_calc_pop[current_row_ind,] <- solve(diag(cntr_orig_params$n_age) + t_step*K_age - 
#                             t_step*diag(cntr_orig_params$m_CoB_deaths_by_age[1,]) ) %*% matrix(
#                             last_pop_vect - t_step*c(interpol_births[current_row_ind],
#                                         rep(0,cntr_orig_params$n_age-1)), ncol=1)
#   }
#   # this leads to instabilities...
#   plot(back_calc_pop[nrow(back_calc_pop),],type = "b"); 
#   lapply(nrow(back_calc_pop):(nrow(back_calc_pop)-50), 
#          function(x) lines(back_calc_pop[x,],col="blue"))
#   
# }

## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## ## 
# fcn_local_matr <- function(time, state_vars, parms,
#                            n_dim,n_age,n_fast,t_emigr_data_start,
#                            K_progr_slow,K_progr_fast,K_age,K_emigr,K_death,
#                            m_fast_emigr_exps,m_inflow_Ls_volumes,m_inflow_Lf_volumes) {
#   # with(parms,{
#   # inflow of latents ### if (dyn_age_dist) {}
#   inflow_vect <- c(m_inflow_Ls_volumes[time,], rep(0,n_dim-n_age), 
#                    m_inflow_Lf_volumes[time,], rep(0,n_dim-n_age)) # matrix()
#   
#   # n_fast <- fast_emigr_dur/age_resol
#   if (time>t_emigr_data_start) { # n_fast*age_resol
#     diag(K_emigr)[1:(n_fast*n_age)] <- m_fast_emigr_exps[time,] # rep(, n_fast)
#   }
#   # output derivatives
#   x_t <- state_vars[1:(n_dim*2)]
#   dx_dt <- inflow_vect +  rbind( (K_progr_slow+K_age+K_emigr+K_death) %*% x_t[1:n_dim], # 
#           (K_progr_fast+K_age+K_emigr+K_death) %*% x_t[(1:n_dim)+n_dim] )
#   # output derivatives and incident cases
#   return(dx_dt)
#   # })
# }

###
# tic()
# for (t_val in 2:params$max_t) {
#   solution_age_tfrom_imm[t_val,] <- solution_age_tfrom_imm[t_val-1,] + 
#     fcn_local_matr(time=t_val,state_vars=solution_age_tfrom_imm[t_val-1,],
#                    parms=params,
#                    n_dim=params$n_dim,
#                    n_age=params$n_age,
#                    n_fast=params$fast_emigr_dur/params$age_resol,
#                    t_emigr_data_start=params$t_emigr_data_start,
#                    K_progr_slow=params$K_progr_slow,
#                    K_progr_fast=params$K_progr_fast,
#                    K_age=params$K_age,
#                    K_emigr=params$K_emigr,
#                    K_death=params$K_death,
#                    m_fast_emigr_exps = params$m_fast_emigr_exps,
#                    m_inflow_Ls_volumes = params$m_inflow_Ls_volumes, 
#                    m_inflow_Lf_volumes = params$m_inflow_Lf_volumes)
# }
# toc() 
# 
#
#

# ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# ###  standard plotting settings --------------
# standard_theme <- theme(plot.title=element_text(hjust=0.5,size=16),
#                         axis.text.x=element_text(size=13,angle=90,vjust=1/2),
#                         axis.text.y=element_text(size=13),
#                         axis.title.x=element_text(size=15),
#                         axis.title.y=element_text(size=15),
#                         strip.text = element_text(size=17),
#                         text=element_text(family="Calibri"),
#                         legend.text=element_text(size=12))

# panel.grid=element_line(linetype="dashed",colour="black",size=0.1),
# every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 

# Function to create matplot with single labels with individual offsets
# matplot_single_labels <- function(x, y, type = "l", labels = NULL, label_pos = "end", 
#                                 label_offset = 0.2, ...) {
#   # Create the base matplot
#   matplot(x, y, type = type, xlab = "x", ylab = "y", ...)
#   
#   # Get number of lines
#   n_lines <- ncol(if(is.matrix(y)) y else as.matrix(y))
#   
#   # If no labels provided, use column numbers
#   if (is.null(labels)) {
#     labels <- 1:n_lines
#   }
#   
#   # If single offset provided, repeat it for all lines
#   if (length(label_offset) == 1) {
#     label_offset <- rep(label_offset, n_lines)
#   }
#   
#   # Get the positions for labels
#   if (label_pos == "end") {
#     # Put labels at the end of lines
#     x_pos <- tail(x, 1)
#     y_pos <- if(is.matrix(y)) y[nrow(y),] else tail(y, 1)
#   } else {
#     # Put labels at the start of lines
#     x_pos <- x[1]
#   }
#   
#   # Add labels with individual offsets
#   for (i in 1:n_lines) {
#     text(x = x_pos + label_offset[i], y = y_pos[i], labels = labels[i])
#   }
# }

# Example usage:
# x <- 1:10
# y <- matrix(rnorm(30), ncol=3)
# Different offsets for each line:
# matplot_single_labels(x, y, type="l", col=1:3, lty=1, label_offset=c(0.2, 0.5, 0.8))
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # join ETS dataframe with fitting params and cntr (ethn) spec params (death, LT, ST) -----------
# 
# fcn_join_ets_paramlists <- function(df_ets,df_cntr_spec_pars,
#                                     fitting_array,
#                                     col_names=c("preval_id", "incid_const_Lf","incid_const_Ls","n"),
#                                     switch_year=NA) {
#   
#   df_ets <- left_join(df_ets, 
#                       df_cntr_spec_pars, 
#                       by=c("eth","age_entry") )
#   # p_LT
#   if (any(grepl("p_LT",names(fitting_array)))) {
#     df_ets <- df_ets %>% 
#       mutate(p_LT=ifelse(year_entry<switch_year,fitting_array$p_LT,p_LT))
#   }
#   
#   df_proc <- df_ets %>%
#     mutate(sigma_S=with(fitting_array,slowprogr_baseval*exp(slow_progr_expdep*age)),
#            # constant (parametric) terms of incidence, coming from diff sources: [Ls,Lt] x [LT,ST]
#            incid_const_Ls_LT=sigma_S*(p_LT*imm_vol*exp( -(
#              (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent)) + 
#                with(fitting_array,slowprogr_baseval/slow_progr_expdep)*exp(
#                  fitting_array$slow_progr_expdep*(age_entry+timesinceent)) + 
#                LT_rate_int*timesinceent ) )),
#            incid_const_Ls_ST=sigma_S*((1-p_LT)*imm_vol*exp( -(
#              (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent)) + 
#                with(fitting_array,slowprogr_baseval/slow_progr_expdep)*exp(
#                  fitting_array$slow_progr_expdep*(age_entry+timesinceent)) +
#                ST_em_rate*timesinceent ) )),
#            incid_const_Lf_LT=fitting_array$sigma_F*(
#              p_LT*imm_vol*exp(- ( (LT_rate_int+fitting_array$sigma_F)*timesinceent + 
#                                     (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent))) )),
#            incid_const_Lf_ST=fitting_array$sigma_F*(
#              (1-p_LT)*imm_vol*exp(- ((ST_em_rate+fitting_array$sigma_F)*timesinceent + 
#                                        (delta0/gamma_death)*exp(gamma_death*(age_entry+timesinceent))) )),
#            # sum the terms by latent type
#            incid_const_Lf=incid_const_Lf_LT+incid_const_Lf_ST,
#            incid_const_Ls=incid_const_Ls_LT+incid_const_Ls_ST)
#   
#   # print(df_proc[,10:ncol(df_proc)])
#   
#   return(df_proc[,col_names])
#   
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# MCMC for regression model (prevalence is back-calculated from data) -----------------------------

# fcn_regr_mod_simple_mcmc <- function(list_all_inputs,
#                                      n_length,
#                                      l_cov,
#                                      lower_bounds=NA,
#                                      upper_bounds=NA,
#                                      sd_scale_factor=NA,
#                                      step_size_vect=NA,
#                                      print_every_nth=list(all_T_F=F,all=100,
#                                                           accept_T_F=T,accept_n=5,
#                                                           acc_val=F),
#                                      trunc_alg="rejection") {
#   
#   llh_vals <- c(); acc_rate <- c() # l_array_acc <- list(); 
#   datafr_array_acc <- data.frame(matrix(NA,nrow = n_length,
#                                         ncol = length(list_all_inputs$fitting_array)))
#   names_fitting_array <- names(list_all_inputs$fitting_array)
#   adapt_scaling_val <- 1
#   # maximum prevalence values allowed
#   # l_fitting$Ls_Lf_max,
#   
#   for (k_mcmc in 1:n_length) {
#     # print(k_mcmc)
#     if (k_mcmc==1) {
#       
#       # print("head `df_cntr_spec_params`")
#       # print(head(list_all_inputs$df_cntr_spec_params,3))
#       # print("head `ets_data`")
#       # print(head(list_all_inputs$ets_data %>% select(-eth,-year,-imm_vol,-age),3))
#       
#       # create joined dataframe 
#       ets_with_par_est <- fcn_join_ets_paramlists(
#         df_ets=list_all_inputs$ets_data,
#         df_cntr_spec_pars=list_all_inputs$df_cntr_spec_params,
#         fitting_array=list_all_inputs$fitting_array,
#         switch_year = list_all_inputs$switch_year)
#       
#       # print(list_all_inputs$fitting_array)
#       # print(list_all_inputs$switch_year)
#       # print("ets_with_par_est")
#       # print(head(ets_with_par_est,3)) 
#       
#       # split dataframe
#       l_out <- vector("list", length(unique(ets_with_par_est$preval_id)))
#       ets_split_filt <- split(ets_with_par_est, ets_with_par_est$preval_id)
#       
#       # calculate prevalences
#       l_out <- lapply(seq_along(ets_split_filt), function(k_ct) {
#         solve_lsei(x_sel = ets_split_filt[[k_ct]], 
#                    k_prev_id = names(ets_split_filt)[k_ct],
#                    # col_names=c("incid_const_Lf","incid_const_Ls"),
#                    up_lims=list_all_inputs$Ls_Lf_max ) })
#       
#       
#       # first iteration
#       k_acc = 0
#       llh_vals[k_mcmc] <- sum(unlist(lapply(l_out, function(x) x$LLH)))
#       
#       llh_last_acc <- llh_vals[k_mcmc]
#       fitting_array_acc <- list_all_inputs$fitting_array
#     } else {
#       # k_mcmc>1 iterations
#       
#       if (list_all_inputs$l_adapt$adapt_T_F & k_acc > list_all_inputs$l_adapt$start ) {
#         adapt_scaling_val <- exp( log(adapt_scaling_val) + 
#           ((1-list_all_inputs$l_adapt$epsilon)^k_mcmc)*( acc_rate[k_acc-1] - 
#                                                            list_all_inputs$l_adapt$exp_acc_rate) )
#         adapt_scaling_val <- min(c(list_all_inputs$l_adapt$max_scaling,adapt_scaling_val))
#         # if (k_mcmc %% print_every_nth$all==0) { print(adapt_scaling_val) }
#       }
#       
#       # print(paste0("k_mcmc=",k_mcmc))
#       # print(paste0("dim=",dim(diag((step_size_vect)^2)*adapt_scaling_val) ))
#       # print(paste0("length_mean=",length(fitting_array_acc)))
#       
#       # generate prop distrib w/o covariance
#       if (all(is.na(lower_bounds))) {
#         def_var_term <- rnorm(n=length(fitting_array_acc),
#                               mean = as.numeric(fitting_array_acc), sd = step_size_vect*adapt_scaling_val) } else {
#                                 def_var_term <- as.numeric(rtmvnorm(
#                                   n=1, 
#                                   mean=as.numeric(fitting_array_acc),
#                                   sigma=diag((step_size_vect)^2)*adapt_scaling_val,
#                                   lower = lower_bounds,
#                                   upper = upper_bounds, algorithm = trunc_alg))
#                                 # print(fitting_array_prop); print(k_acc)
#                               }
#       # proposal distrib
#       # BEFORE starting to use covariance matrix
#       if (k_acc <= l_cov$cov_matr_start+l_cov$cov_shift) {
#         # print(def_var_term)
#         fitting_array_prop <- def_var_term
#         
#       } else {
#         # use covariance matrix
#         
#         # no lower bounds
#         if (all(is.na(lower_bounds))) {
#           if (k_acc==(l_cov$cov_matr_start+l_cov$cov_shift)) {print("Covar matrix switched on.")}
#           cov_term <- cov_weight*mvrnorm(mu=unlist(fitting_array_acc),
#                                          Sigma = cov(datafr_array_acc[l_cov$cov_start:k_acc,])*adapt_scaling_val )
#         } else {
#           cov_matrix <- cov(datafr_array_acc[l_cov$cov_matr_start:k_acc,])
#           cov_term <- as.numeric(c(rtmvnorm(n=1,
#                                             mean=unlist(fitting_array_acc),
#                                             sigma=cov_matrix*adapt_scaling_val,
#                                             lower=lower_bounds,
#                                             upper=upper_bounds,
#                                             algorithm=trunc_alg) ))
#           
#           
#         }
#         # exp( log(scaling) + ((1 - list_all_inputs$l_adapt$epsilon)^k)*( acc_rate[k_acc-1] - 
#         #       list_all_inputs$l_adapt$exp_acc_rate) )
#         fitting_array_prop <- (1-l_cov$cov_weight)*def_var_term + l_cov$cov_weight*cov_term
#       }
#       
#       fitting_array_prop <- as.list(fitting_array_prop)
#       names(fitting_array_prop) <- names_fitting_array
#       
#       # calculate prevals
#       # create dataframe w/ proposed params
#       ets_with_par_est <- fcn_join_ets_paramlists(
#         df_ets=list_all_inputs$ets_data,
#         df_cntr_spec_pars=list_all_inputs$df_cntr_spec_params,
#         fitting_array=fitting_array_prop,
#         switch_year = list_all_inputs$switch_year )
#       # split to list
#       l_out <- vector("list", length(unique(ets_with_par_est$preval_id)))
#       ets_split_filt <- split(ets_with_par_est, ets_with_par_est$preval_id)
#       # calculate prevalences
#       l_out <- lapply(seq_along(ets_split_filt), function(k_ct) {
#         solve_lsei(x_sel = ets_split_filt[[k_ct]], 
#                    k_prev_id = names(ets_split_filt)[k_ct],
#                    # col_names=c("incid_const_Lf","incid_const_Ls"),
#                    up_lims=list_all_inputs$Ls_Lf_max ) })
#       
#       # likelihood of proposal distrib
#       llh_k <- sum(unlist(lapply(l_out, function(x) x$LLH)))
#       
#       if (print_every_nth$all_T_F & (k_mcmc %% print_every_nth$all == 0)) { print(k_mcmc) }
#       
#       # print(paste0("new prob:",llh_k,", last prob: ",llh_last_acc))
#       
#       # ACCEPT PROPOSAL? 
#       if (log(runif(1)) < llh_k - llh_last_acc) { # log(runif(1)) < llh_prop - llh_last_acc
#         k_acc <- k_acc+1; fitting_array_acc <- fitting_array_prop
#         llh_last_acc <- llh_k
#         llh_vals[k_acc] <- llh_k
#         acc_rate[k_acc] <- k_acc/k_mcmc
#         # print scaling
#         if (k_acc > list_all_inputs$l_adapt$start) {
#           print(paste0("adapt_scaling_val=",signif(adapt_scaling_val,2)))    }
#         
#         # l_array_acc[[k_acc]] <- fitting_array_acc
#         datafr_array_acc[k_acc,] <- unlist(fitting_array_acc)
#         
#         if (print_every_nth$accept_T_F) {
#           if (k_acc %% print_every_nth$accept_n == 0) {
#             print(paste0("r_acc=",signif(k_acc/k_mcmc,2),"|n=",k_acc,"/",k_mcmc,"|","LLH=",signif(llh_k)))
#             # print(paste0("LLH=",signif(llh_k))) 
#             if (print_every_nth$acc_val) {print(signif(unlist(fitting_array_acc),3))}
#           }
#         } # print
#       } # accepted proposal distrib
#     }
#   }
#   
#   datafr_array_acc <- datafr_array_acc[1:k_acc,] %>% 
#     setNames(names(list_all_inputs$fitting_array)) %>%
#     rownames_to_column(var = "n_it") %>%
#     mutate(n_it=as.numeric(n_it),
#            LLH=llh_vals,accept_rate=acc_rate)
#   
#   return(datafr_array_acc)
#   
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # beta distrib: age scaled, times scaling factor -----------
# fcn_beta_distr_scaled <- function(x_vals,params) {
#   return(params["max_val"]*dbeta(
#     x=x_vals/(max(x_vals)*params["scale_age"]), 
#     shape1=params["alpha"], 
#     shape2=params["beta"]))
# }

### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### ### 
# # fit Ls prevalence with a beta distrib -----------
# 
# fcn_fit_preval_betadistr <- function(par, preval_data, other_par) {
#   # Ensure the parameters are positive
#   # if (alpha <= 0 || beta <= 0) { return(Inf) } # Penalize if alpha or beta is non-positive
#   if (other_par$max_fixed) { par_max_val <- other_par$max_val } else {par_max_val <- par["max_val"]}
#   
#   beta_est <- par_max_val*dbeta(x=other_par$age_val/(max(other_par$age_val)*other_par$scale_age),
#                                 shape1=par["alpha"], shape2=par["beta"])
#   # print(beta_est)
#   return(sum((preval_data-beta_est)^2))
# }

system("R CMD SHLIB inflow_progr_immigr/helpers.c")
dyn.load("inflow_progr_immigr/helpers.so")
update_df_dom <- function(df_dom, tk, tstep, vec) .Call("updatedfdom", df_dom, tk, tstep, vec)