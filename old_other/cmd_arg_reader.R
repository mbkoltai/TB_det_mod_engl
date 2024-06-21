# Function to parse named arguments
parse_args <- function(args) {
  parsed_args <- list()
  for (arg in args) {
    key_value <- strsplit(arg, "=")[[1]]
    if (length(key_value) == 2) {
      parsed_args[[key_value[1]]] <- key_value[2]
    }
  }
  return(parsed_args)
}

# Get command line arguments
args <- parse_args(commandArgs(trailingOnly = TRUE))

# Parse the arguments
# parsed_args <- parse_args(args)
message(paste0(args,collapse = " | "))