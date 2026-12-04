#' @title Cubical persistent homology via `CubicalRipser`
#' 
#' @description Compute the persistent homology of a cubical filtration
#'   constructed from a numeric array. `cubical()` wraps bindings to the C++
#'   library [`CubicalRipser`](https://github.com/shizuo-kaji/CubicalRipser)
#'   with pre- and post-processing conveniences.
#' 
#' @details A _cubical filtration_ is constructed from values on a cubical
#'   lattice by either assigning the values to vertices and inferring values at
#'   higher-dimensional cubes (the _\eqn{V}-constructon_) or assigning the
#'   values to top-dimensional cubes and inferring values at lower-dimensional
#'   cubes (the _\eqn{T}-constructon_). The filtration determines a nested
#'   sequence of _cubical complexes_.
#'
#'   `cubical()` has one primary method: [`array`][base::array], to which
#'   [matrices][base::matrix] (in R version `<4.0.0`) and [numeric
#'   vectors][base::numeric] are transformed during dispatch.
#'
#'   Note that the superlevel set filtration (`sublevel = FALSE`) will yield
#'   persistent pairs with `death` preceding `birth`.
#' 
#' @param dataset object on which to calculate persistent homology
#' @param ... other relevant parameters
#' @rdname cubical
#' @export cubical
#' @return `PHom` object
#' @examples 
#' 
#' # 1-dim example
#' dataset <- rnorm(1500)
#' dim(dataset) <- 1500
#' cubical_hom1 <- cubical(dataset)
#' 
#' # 2-dim example
#' dataset <- rnorm(10 ^ 2)
#' dim(dataset) <- rep(10, 2)
#' cubical_hom2 <- cubical(dataset)
#' 
#' # 3-dim example
#' dataset <- rnorm(8 ^ 3)
#' dim(dataset) <- rep(8, 3)
#' cubical_hom3 <- cubical(dataset)
#' 
#' # 4-dim example
#' dataset <- rnorm(5 ^ 4)
#' dim(dataset) <- rep(5, 4)
#' cubical_hom4 <- cubical(dataset)
#' 
#' # sublevel versus superlevel
#' cubical(volcano)
#' cubical(volcano, sublevel = FALSE)
# Notes:
# - figure out format from `dataset`
# - return_format will be "df" (opinionated) w/ additional "PHom" S3 class
# - standardize will be a different method (can be connected w/ magrittr pipe)
# - apart from dataset, only `threshold = 9999, method = "lj"` are needed
cubical <- function(dataset, ...) {
  UseMethod("cubical")
}

#' @rdname cubical
#' @param threshold Numeric; maximum filtration value to consider.
#' @param method Deprecated and ignored; the upgraded C++ backend uses Link Join
#'   only.
#' @param filtration Character, case-insensitive; whether to use the `"V"`
#'   (vertex; default) or `"T"` (top-dimensional) construction.
#' @param max_dim Integer; the maximum homology dimension to compute. Values
#'   greater than the dimension of the complex minus one are ignored (no error);
#'   a negative value is an error.
#' @param top_dim Logical; whether to compute only the top homology dimension
#'   using Alexander duality; incompatible with `max_dim`.
#' @param embedded Logical; whether to use the embedded construction for
#'   Alexander duality.
#' @param sublevel Logical; whether to take the sublevel set filtration or else
#'   the superlevel set filtration.
#' @section Limits:
#'   The planar fast path is used for 1-D and 2-D arrays unless Alexander
#'   duality (`top_dim = TRUE`) is applied to an array with at least two
#'   dimensions greater than 1. Otherwise, the 15-bit C++ coordinate encoding
#'   bounds each dimension to 32760.
#' @export cubical.array
#' @export
cubical.array <- function(
    dataset,
    threshold = NULL,
    method = "lj",
    filtration = "V",
    max_dim = 3L,
    top_dim = FALSE,
    embedded = FALSE,
    sublevel = TRUE,
    ...
) {
  # do this before checks since it modifies `dataset`
  if (! is.logical(sublevel) || is.na(sublevel))
    stop("`sublevel` must be `TRUE` or `FALSE`.")
  if (! sublevel) {
    dataset <- -dataset
    if (! is.null(threshold)) threshold <- -threshold
  }
  # +Inf for operation; binding reports essentials as `Inf` & censored as `NA`
  if (is.null(threshold)) threshold <- .Machine$double.xmax
  
  # handle deprecated `method` argument
  if (!missing(method)) {
    warning("`method` parameter has been deprecated; ",
            "ignoring `method`; the C++ backend uses Link Join only.",
            immediate. = TRUE, call. = TRUE)
  }
  
  # warn if both max_dim and top_dim are supplied (max_dim is ignored then)
  call <- match.call()
  max_dim_passed <- "max_dim" %in% names(call)
  top_dim_passed <- "top_dim" %in% names(call)
  if (max_dim_passed && top_dim_passed) {
    warning(
      "both `max_dim` and `top_dim` supplied; ",
      "`top_dim = TRUE` forces `max_dim` to the complex dimension minus one.",
      immediate. = TRUE, call. = TRUE
    )
  }
  
  # validate and normalize `filtration` (mirrors cubicalripserq's API)
  filtration <- match.arg(toupper(filtration), c("V", "T"))
  tconstruction <- identical(filtration, "T")
  
  # ensure valid arguments passed
  validate_params_cub(threshold = threshold)
  validate_arr_cub(dataset, top_dim = top_dim)
  
  # surly checks for max_dim
  error_integer(max_dim, "max_dim")
  if (max_dim < 0)
    stop("`max_dim` must be nonnegative, passed value =", max_dim)
  
  stopifnot(is.logical(top_dim) && !is.na(top_dim))
  stopifnot(is.logical(embedded) && !is.na(embedded))
  
  # calculate persistent homology using the updated CubicalRipser binding
  ans <- cubicalripser_cpp_compute(as.vector(dataset), dim(dataset),
                                   maxdim = max_dim,
                                   top_dim = top_dim,
                                   tconstruction = tconstruction,
                                   embedded = embedded,
                                   threshold = threshold)
  
  if (! sublevel) {
    birth_avail <- !is.na(ans[, 2L])
    death_avail <- !is.na(ans[, 3L])
    ans[birth_avail, 2L] <- -ans[birth_avail, 2L]
    ans[death_avail, 3L] <- -ans[death_avail, 3L]
  }
  
  # keep only dimension, birth, death columns (drop coordinates)
  ans <- as.data.frame(ans[, c(1L, 2L, 3L), drop = FALSE])
  colnames(ans) <- c("dimension", "birth", "death")
  ans$dimension <- as.integer(ans$dimension)
  
  # convert data frame to a PHom object
  ans <- new_PHom(ans)
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export cubical.matrix
#' @export
cubical.matrix <- function(dataset, ...) {
  # older R versions (R < 4), where matrix should be converted to array
  #   don't have to do anything for R >= 4
  if (!("array" %in% class(dataset))) {
    dataset <- as.array(dataset,
                        dim = dim(dataset))
  }
  
  # calculate persistent homology using cubical.array
  ans <- cubical.array(dataset, ...)
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export cubical.numeric
#' @export
cubical.numeric <- function(dataset, ...) {
  # convert the numeric vector to a 1-dimensional array
  dataset <- as.array(dataset, dim = 1L)
  
  # calculate persistent homology using cubical.array
  ans <- cubical.array(dataset, ...)
  
  return(ans)
}
