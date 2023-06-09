library(tidyverse); library(odin)

# multiple assignment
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

### for plots with factors as x-axis, show every nth tick --------------
show_every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }
# for graphs with factos x-axis
# every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }


standard_theme <- theme(plot.title=element_text(hjust=0.5,size=16),
                        axis.text.x=element_text(size=11,angle=90,vjust=1/2),axis.text.y=element_text(size=11),
                        axis.title=element_text(size=14),text=element_text(family="Calibri"),
                        legend.text=element_text(size=12))
# panel.grid=element_line(linetype="dashed",colour="black",size=0.1),
# every_nth = function(n) { return(function(x) {x[c(TRUE, rep(FALSE, n - 1))]}) }
