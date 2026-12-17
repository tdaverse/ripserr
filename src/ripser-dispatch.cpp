// Rcpp dispatch layer: the only translation unit with Rcpp attributes. It
// exposes two bindings forwarding to the two compile-time variants built from
// 'ripser.cpp':
//   ripser_cpp_dist_2_binding -> ripser_cpp_dist_2 (no USE_COEFFICIENTS; Z/2Z)
//   ripser_cpp_dist_p_binding -> ripser_cpp_dist_p (USE_COEFFICIENTS; mod p)
// Run-time selection between these bindings is performed in R.

#include <Rcpp.h>

#include "ripser-variants.h"

// [[Rcpp::export]]
Rcpp::List ripser_cpp_dist_2_binding(const Rcpp::NumericVector &dataset, int dim, double thresh, double ratio, int p) {
  return ripser_cpp_dist_2(dataset, dim, thresh, ratio, p);
}

// [[Rcpp::export]]
Rcpp::List ripser_cpp_dist_p_binding(const Rcpp::NumericVector &dataset, int dim, double thresh, double ratio, int p) {
  return ripser_cpp_dist_p(dataset, dim, thresh, ratio, p);
}
