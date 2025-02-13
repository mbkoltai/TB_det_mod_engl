#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector nonlinear_fun_cpp(NumericVector x, double a, double b) {
  NumericVector res(2);  // Vector to store the function results
  res[0] = pow(x[0], 2) + pow(x[1], 2) - a;  // First equation
  res[1] = x[0] * x[1] - b;                 // Second equation
  return res;  // Return the result
}