#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector approxfun_cpp(NumericVector x, NumericVector y, NumericVector xout, int rule) {
  int n = x.size();
  int nout = xout.size();
  NumericVector yout(nout);
  
  for (int i = 0; i < nout; i++) {
    double xi = xout[i];
    
    // Find the index of the largest x value less than xi
    int j = std::upper_bound(x.begin(), x.end(), xi) - x.begin() - 1;
    
    if (j < 0) {
      // Handle the case where xi is smaller than the smallest x value
      yout[i] = y[0];
    } else if (j >= n - 1) {
      // Handle the case where xi is larger than the largest x value
      yout[i] = y[n - 1];
    } else {
      // Perform linear interpolation
      double xj = x[j];
      double xj1 = x[j + 1];
      double yj = y[j];
      double yj1 = y[j + 1];
      
      yout[i] = yj + (xi - xj) / (xj1 - xj) * (yj1 - yj);
    }
  }
  
  return yout;
}