#ifndef RIPSER_VARIANTS_H
#define RIPSER_VARIANTS_H

#include <Rcpp.h>

// One symbol per compiled variant. Each is defined in 'ripser.cpp', which is
// compiled once per compile-time option (see 'src/Makevars'). Both keep the
// same signature (including `p`) for consistency; the `_2` variant ignores `p`.
Rcpp::List ripser_cpp_dist_2(const Rcpp::NumericVector &dataset, int dim, double thresh, double ratio, int p);
Rcpp::List ripser_cpp_dist_p(const Rcpp::NumericVector &dataset, int dim, double thresh, double ratio, int p);

#endif
