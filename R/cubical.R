#' @title Cubical persistent homology via `CubicalRipser`
#' 
#' @description Compute the persistent homology of a cubical filtration
#'   constructed from a numeric array. `cubical()` wraps bindings to the C++
#'   library [`CubicalRipser`](https://github.com/shizuo-kaji/CubicalRipser)
#'   with pre- and post-processing conveniences.
#' 
#' @param x object on which to calculate persistent homology
#' @param max_dim Integer; the maximum homology dimension to compute. Values
#'   greater than the dimension of the complex minus one are ignored (no error);
#'   a negative value is an error.
#' @param threshold Numeric; value at which to censor the filtration.
#' @param construction Character; whether to use the `"vertex"` (default) or
#'   `"top_dimension"` construction. Case-insensitive, so that `"V"` and `"T"`
#'   are accepted.
#' @param top_dim Logical; whether to compute only the top homology dimension
#'   using Alexander duality; incompatible with `max_dim`.
#' @param embedded Logical; whether to use the embedded construction for
#'   Alexander duality.
#' @param level_set Character; whether to take the `"sublevel"` (default) or
#'   `"superlevel"` set filtration.
#' @param ... other relevant parameters
#' @param dataset Deprecated; use `x` instead.
#' @param method Deprecated and ignored; the upgraded C++ backend uses Link Join
#'   only.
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
#'   Note that the superlevel set filtration will yield persistent pairs with
#'   `death` preceding `birth`.
#'
#' @section Limits: Arrays are limited to \eqn{2^32 - 2} entries with the planar
#'   fast path. This is used for 1-D and 2-D arrays unless Alexander duality
#'   (`top_dim = TRUE`) is applied to an array with at least two dimensions
#'   greater than 1. Otherwise, the 15-bit C++ coordinate encoding bounds each
#'   dimension to 32,760.
#' 
#' @section Version: 
#'   The package binds `CubicalRipser` adapted from version `0.0.39+` at commit
#'   `ded0196fd01d6502b6c748376b9d0b845352c034`.
#' 
#' @return A `PHom` object.
#'
#' @examples 
#' 
#' # cubical persistent homology of a function on a grid
#' image(powehi, asp = 1, col = gray.colors(n = 100, start = 0, end = 1))
#' ( powehi_cub <- cubical(powehi) )
#' head(powehi_cub)
#' tail(powehi_cub)
#' plot(
#'   powehi_cub$birth, powehi_cub$death,
#'   pch = powehi_cub$dimension + 1, col = powehi_cub$dimension + 1,
#'   xlim = c(0, 1), ylim = c(0, 1), asp = 1
#' )
#' abline(a = 0, b = 1)
#' 
#' # handle 4-dimensional arrays
#' dataset <- rnorm(5^4)
#' dim(dataset) <- rep(5, 4)
#' cubical(dataset)
#' # limit the dimension
#' cubical(dataset, max_dim = 1)
#' 
#' # treat univariate time series as functions
#' plot(ldeaths)
#' ( ld_cub <- cubical(ldeaths, threshold = 3500) )
#' as.data.frame(ld_cub)
#' 
#' # detect trenches with sublevel set persistence (default)
#' image(volcano, asp = 1, col = terrain.colors(n = 100))
#' cubical(volcano)
#' # detect peaks with superlevel set persistence
#' cubical(volcano, level_set = "superlevel")
#' # the T-construction treats array entries as cubes rather than vertices
#' cubical(volcano, level_set = "superlevel", construction = "top_dimension")
#'
#' @rdname cubical
#' @export
cubical <- function(x, ..., dataset = NULL) {
  if (missing(x)) {
    if (missing(dataset)) stop("argument `x` is missing", call. = FALSE)
    x <- dataset
  }
  UseMethod("cubical", x)
}

#' @rdname cubical
#' @export
cubical.array <- function(
    x,
    max_dim = 3L,
    threshold = NULL,
    construction = "vertex",
    top_dim = FALSE,
    embedded = FALSE,
    level_set = "sublevel",
    ...,
    dataset = NULL,
    method = NULL
) {
  call <- match.call()
  
  # handle deprecated `dataset` argument
  if (! missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # handle removed `sublevel` argument
  if ("sublevel" %in% names(list(...))) {
    stop("The development-version `sublevel` argument ",
         "has been replaced with `level_set`.", call. = FALSE)
  }
  
  level_set <- match.arg(level_set, c("sublevel", "superlevel"))
  superlevel <- identical(level_set, "superlevel")
  
  # do this before checks since it modifies `x`
  if (superlevel) {
    x <- -x
    if (! is.null(threshold)) threshold <- -threshold
  }
  # +Inf for operation; binding reports essentials as `Inf` & censored as `NA`
  if (is.null(threshold)) threshold <- .Machine$double.xmax
  
  # handle deprecated `method` argument
  if (! missing(method)) {
    warning("`method` parameter has been deprecated; ",
            "ignoring `method`; the C++ backend uses Link Join only.",
            immediate. = TRUE, call. = TRUE)
  }
  
  # warn if both max_dim and top_dim are supplied (max_dim is ignored then)
  max_dim_passed <- "max_dim" %in% names(call)
  top_dim_passed <- "top_dim" %in% names(call)
  if (max_dim_passed && top_dim_passed) {
    warning(
      "both `max_dim` and `top_dim` supplied; ",
      "`top_dim = TRUE` forces `max_dim` to the complex dimension minus one.",
      immediate. = TRUE, call. = TRUE
    )
  }
  
  # validate and normalize `construction` (mirrors cubicalripserq's API)
  construction <- match.arg(tolower(construction), c("vertex", "top_dimension"))
  tconstruction <- identical(construction, "top_dimension")
  
  # ensure valid arguments passed
  validate_params_cub(threshold = threshold)
  validate_arr_cub(x, top_dim = top_dim)
  
  # surly checks for max_dim
  error_integer(max_dim, "max_dim")
  if (max_dim < 0)
    stop("`max_dim` must be nonnegative, passed value =", max_dim)
  
  stopifnot(is.logical(top_dim) && !is.na(top_dim))
  stopifnot(is.logical(embedded) && !is.na(embedded))
  
  # calculate persistent homology using the updated CubicalRipser binding
  ans <- cubicalripser_cpp_compute(as.vector(x), dim(x),
                                   maxdim = max_dim,
                                   top_dim = top_dim,
                                   tconstruction = tconstruction,
                                   embedded = embedded,
                                   threshold = threshold)
  
  if (superlevel) {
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
  call[[1L]] <- as.name("cubical")
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export
cubical.matrix <- function(x, ..., dataset = NULL) {
  call <- match.call()
  call[[1L]] <- as.name("cubical")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # older R versions (R < 4), where matrix should be converted to array
  #   don't have to do anything for R >= 4
  if (!("array" %in% class(x))) {
    x <- as.array(x, dim = dim(x))
  }
  
  # calculate persistent homology using cubical.array
  ans <- cubical.array(x, ...)
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export
cubical.numeric <- function(x, ..., dataset = NULL) {
  call <- match.call()
  call[[1L]] <- as.name("cubical")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # convert the numeric vector to a 1-dimensional array
  x <- as.array(x, dim = 1L)
  
  # calculate persistent homology using cubical.array
  ans <- cubical.array(x, ...)
  attr(ans, "call") <- call
  
  return(ans)
}

#' @rdname cubical
#' @export
cubical.ts <- function(x, ..., dataset = NULL) {
  call <- match.call()
  call[[1L]] <- as.name("cubical")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.", call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # check if multivariate time series and warn + stop
  if (inherits(x, "mts") || (is.matrix(x) && ncol(x) > 1)) {
    stop("Multivariate time series are not supported.", call. = FALSE)
  }
  
  # convert to numeric vector (removes tsp attributes)
  x <- as.numeric(x)
  
  # calculate persistent homology using cubical.numeric
  ans <- cubical.numeric(x, ...)
  attr(ans, "call") <- call
  
  return(ans)
}
