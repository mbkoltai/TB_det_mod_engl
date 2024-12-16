#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

// [[Rcpp::depends(RcppArmadillo)]]

// [[Rcpp::export]]
NumericVector compute_derivatives(NumericVector state_vars, 
                                  int n_age, double d_age, double foi_init, 
                                  double k_recov, double birth_rate, 
                                  NumericVector sigma_S, double sigma_F, 
                                  NumericMatrix cont_matr, 
                                  NumericVector death_rate, 
                                  NumericVector vect_infness) {
  
  // Convert Rcpp NumericMatrix to Armadillo matrix
  mat cont_matr_arma(cont_matr.begin(), cont_matr.nrow(), cont_matr.ncol(), false);
  
  // Convert Rcpp NumericVector to Armadillo vector
  vec S_vect = as<vec>(state_vars[Range(0, n_age - 1)]);
  vec Ls_vect = as<vec>(state_vars[Range(n_age, 2 * n_age - 1)]);
  vec Lf_vect = as<vec>(state_vars[Range(2 * n_age, 3 * n_age - 1)]);
  vec I_vect = as<vec>(state_vars[Range(3 * n_age, 4 * n_age - 1)]);
  vec R_vect = as<vec>(state_vars[Range(4 * n_age, 5 * n_age - 1)]);
  
  // Create a vector of 1's for multiplication
  vec ones = ones<vec>(n_age); // Armadillo's function to create a vector of ones
  
  // Vector of new infections
  vec new_infects = foi_init * S_vect % (cont_matr_arma * vect_infness);
  
  // Derivatives (using Armadillo syntax for vector operations)
  vec dS_dt = zeros<vec>(n_age);
  dS_dt(0) = birth_rate - new_infects(0) + (1 / d_age) * S_vect(0) - (1 / d_age + death_rate(0)) * S_vect(0);
  for (int i = 1; i < n_age; i++) {
    dS_dt(i) = -new_infects(i) + (1 / d_age) * S_vect(i - 1) - (1 / d_age + death_rate(i)) * S_vect(i);
  }
  
  vec dLs_dt = zeros<vec>(n_age);
  dLs_dt(0) = (1 - death_rate(0)) * new_infects(0) + (1 / d_age) * Ls_vect(0) - 
              (sigma_S(0) + (1 / d_age) + death_rate(0)) * Ls_vect(0);
  for (int i = 1; i < n_age; i++) {
    dLs_dt(i) = (1 - death_rate(i)) * new_infects(i) + (1 / d_age) * Ls_vect(i - 1) - 
                (sigma_S(i) + (1 / d_age) + death_rate(i)) * Ls_vect(i);
  }

  vec dLf_dt = zeros<vec>(n_age);
  dLf_dt(0) = death_rate(0) * new_infects(0) + (1 / d_age) * Lf_vect(0) - 
              (sigma_F + (1 / d_age) + death_rate(0)) * Lf_vect(0);
  for (int i = 1; i < n_age; i++) {
    dLf_dt(i) = death_rate(i) * new_infects(i) + (1 / d_age) * Lf_vect(i - 1) - 
                (sigma_F + (1 / d_age) + death_rate(i)) * Lf_vect(i);
  }

  vec dI_dt = zeros<vec>(n_age);
  dI_dt(0) = sigma_S(0) * Ls_vect(0) + sigma_F * Lf_vect(0) + (1 / d_age) * I_vect(0) - 
             (k_recov + (1 / d_age) + death_rate(0)) * I_vect(0);
  for (int i = 1; i < n_age; i++) {
    dI_dt(i) = sigma_S(i) * Ls_vect(i) + sigma_F * Lf_vect(i) + (1 / d_age) * I_vect(i - 1) - 
               (k_recov + (1 / d_age) + death_rate(i)) * I_vect(i);
  }

  vec dR_dt = zeros<vec>(n_age);
  dR_dt(0) = k_recov * I_vect(0) + (1 / d_age) * R_vect(0) - (1 / d_age + death_rate(0)) * R_vect(0);
  for (int i = 1; i < n_age; i++) {
    dR_dt(i) = k_recov * I_vect(i) + (1 / d_age) * R_vect(i - 1) - (1 / d_age + death_rate(i)) * R_vect(i);
  }
  
  // Combine the derivatives into one vector to return
  vec result(dS_dt.n_elem + dLs_dt.n_elem + dLf_dt.n_elem + dI_dt.n_elem + dR_dt.n_elem);
  result.head(dS_dt.n_elem) = dS_dt;
  result.subvec(dS_dt.n_elem, dS_dt.n_elem + dLs_dt.n_elem - 1) = dLs_dt;
  result.subvec(dS_dt.n_elem + dLs_dt.n_elem, dS_dt.n_elem + dLs_dt.n_elem + dLf_dt.n_elem - 1) = dLf_dt;
  result.subvec(dS_dt.n_elem + dLs_dt.n_elem + dLf_dt.n_elem, 
                dS_dt.n_elem + dLs_dt.n_elem + dLf_dt.n_elem + dI_dt.n_elem - 1) = dI_dt;
  result.subvec(dS_dt.n_elem + dLs_dt.n_elem + dLf_dt.n_elem + dI_dt.n_elem, 
                result.n_elem - 1) = dR_dt;

  return wrap(result); // Convert to NumericVector before returning
}