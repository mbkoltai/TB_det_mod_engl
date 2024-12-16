#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericVector nonlinear_system_cpp(Rcpp::List params, NumericVector x) {
  // Extract parameters from the list
  double a = as<double>(params["a"]);
  double b = as<double>(params["b"]);
  
  // Define the nonlinear equations
  NumericVector res(2);
  res[0] = pow(x[0], 2) + pow(x[1], 2) - a;  // First equation
  res[1] = x[0] * x[1] - b;  // Second equation
  
  return res;  // Return the result
}