#include <stdlib.h>
#include <string.h>  /* for strlen */

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

SEXP updatedfdom(SEXP dat, SEXP tk, SEXP tstep, SEXP vec) {
  
  if (!Rf_isMatrix(dat))
    Rf_error("dats must be a matrix\n");
  
  R_xlen_t nr, nc;
  const SEXP dims = Rf_getAttrib(dat, R_DimSymbol);
  switch (TYPEOF(dims))
  {
  case INTSXP:
    nr = INTEGER(dims)[0];
    nc = INTEGER(dims)[1];
    break;
  case REALSXP:
    nr = REAL(dims)[0];
    nc = REAL(dims)[1];
    break;
  default:
    Rf_error("dats must be a matrix\n");
  }
  
  if (LENGTH(dims) != 2) {
    Rf_error("dats must be a matrix\n");
  }
  
  if (LENGTH(vec) != nc) {
    Rf_error("vec must be of length equal to the number of columns in dat\n");
  }
  
  tk = Rf_coerceVector(tk, INTSXP);
  tstep = Rf_coerceVector(tstep, REALSXP);
  vec = Rf_coerceVector(vec, REALSXP);
  
  int ttk = INTEGER_RO(tk)[0] - 1;
  if (ttk >= nr)
    Rf_error("Index exceeds number of rows");
  
  if (ttk <= 0)
    Rf_error("Index wrong");
  
  double* pdat = REAL(dat);
  const double* pvec = REAL_RO(vec);
  
  double stepsize = REAL_RO(tstep)[0];
  for (R_xlen_t j = 0; j < nc; j++) {
    int index = ttk + (nr * j);
    double previous = pdat[index - 1];
    pdat[index] = previous + stepsize * pvec[j];
  }
  return dat;
}