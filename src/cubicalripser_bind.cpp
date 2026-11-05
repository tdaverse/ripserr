#include <Rcpp.h>

#include <algorithm>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "config.h"
#include "dense_cubical_grids.h"
#include "persistence.h"
#include "write_pairs.h"

//' @param tconstruction A logical value indicating whether to use the
//'   T-construction (values on top-dimensional cells) instead of the default
//'   V-construction (values on vertices).
//' @param embedded A logical value indicating whether to use the embedded
//'   construction for Alexander duality.
// [[Rcpp::export]]
Rcpp::NumericMatrix cubicalripser_cpp_compute(
    Rcpp::NumericVector data, Rcpp::IntegerVector dims, int maxdim = 3,
    bool top_dim = false, bool tconstruction = false, bool embedded = false,
    double threshold = 1.7976931348623157e+308) {
  const R_xlen_t nd = dims.size();
  if (nd < 1 || nd > 4) {
    Rcpp::stop("`dims` must have length 1 to 4");
  }

  uint32_t shape[4] = {1u, 1u, 1u, 1u};
  uint64_t expected = 1u;
  for (R_xlen_t i = 0; i < nd; ++i) {
    if (dims[i] <= 0) {
      Rcpp::stop("every entry of `dims` must be positive");
    }
    shape[i] = static_cast<uint32_t>(dims[i]);
    const uint64_t axis = static_cast<uint64_t>(shape[i]);
    if (expected > std::numeric_limits<uint64_t>::max() / axis) {
      Rcpp::stop("the product of `dims` is too large");
    }
    expected *= axis;
  }
  if (static_cast<uint64_t>(data.size()) != expected) {
    Rcpp::stop("`data` has length " + std::to_string(data.size()) +
               " but `dims` implies " + std::to_string(expected) +
               " elements");
  }
  if (R_IsNA(threshold) || R_IsNaN(threshold)) {
    Rcpp::stop("`threshold` must not be NA or NaN");
  }

  Config config;
  config.format = NUMPY;
  config.threshold = std::min(threshold, std::numeric_limits<double>::max());
  config.embedded = embedded;
  config.print = false;
  config.verbose = false;
  config.representatives = false;
  config.num_threads = 1;
  if (top_dim) {
    config.method = ALEXANDER;
  }

  const uint8_t ndim = static_cast<uint8_t>(nd);
  std::unique_ptr<DenseCubicalGrids> dcg;
  if (tconstruction) {
    dcg = std::make_unique<DenseCubicalGrids>(
        config, ndim, shape[0], shape[1], shape[2], shape[3],
        TConstructionTag{});
  } else {
    dcg = std::make_unique<DenseCubicalGrids>(config, ndim, shape[0], shape[1],
                                              shape[2], shape[3]);
  }
  config.maxdim = std::max(0, std::min(maxdim, static_cast<int>(dcg->dim) - 1));

  const Persistence persistence =
      compute_persistence(*dcg, data.begin(), true, config);
  const std::vector<WritePairs>& writepairs = persistence.pairs;
  const InputCoordinates& input_voxel = persistence.input_voxel;

  if (writepairs.size() >
      static_cast<size_t>(std::numeric_limits<int>::max())) {
    Rcpp::stop("too many persistence pairs to return as an R matrix");
  }
  const int p = static_cast<int>(writepairs.size());
  const int num_axes = (dcg->dim > 3) ? 4 : 3;
  const int num_column = 3 + 2 * num_axes;

  Rcpp::NumericMatrix result(p, num_column);
  for (int i = 0; i < p; ++i) {
    const WritePairs& wp = writepairs[i];
    result(i, 0) = wp.dim;
    result(i, 1) = wp.birth;
    result(i, 2) = wp.death;
    const auto b = input_voxel(wp.birth_x, wp.birth_y, wp.birth_z, wp.birth_w);
    const auto d = input_voxel(wp.death_x, wp.death_y, wp.death_z, wp.death_w);
    for (int a = 0; a < num_axes; ++a) {
      result(i, 3 + a) = static_cast<double>(b[a]);
      result(i, 3 + num_axes + a) = static_cast<double>(d[a]);
    }
  }
  return result;
}
