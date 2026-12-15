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
#' @param construction Character, case-insensitive; whether to use the `"V"`
#'   (vertex; default) or `"T"` (top-dimensional) construction.
#' @param top_dim Logical; whether to compute only the top homology dimension
#'   using Alexander duality; incompatible with `max_dim`.
#' @param embedded Logical; whether to use the embedded construction for
#'   Alexander duality.
#' @param sublevel Logical; whether to take the sublevel set filtration or else
#'   the superlevel set filtration.
#' @param ... other relevant parameters
#' @param dataset Deprecated; use `x` instead.
#' @param method Deprecated and ignored; the upgraded C++ backend uses Link Join
#'   only.
#' @param output class of output object; either `PHom` (default; legacy)
#'   or `persistence` (from the
#'   **[phutil](https://cran.r-project.org/package=phutil)** package)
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
#' @return `PHom` or [`persistence`][phutil::as_persistence] object
#'
#' @examples 
#'
#' # 1-dimensional example
#' dataset <- rnorm(1500)
#' dim(dataset) <- 1500
#' cubical(dataset)
#' 
#' # 4-dimensional example
#' dataset <- rnorm(5^4)
#' dim(dataset) <- rep(5, 4)
#' cubical(dataset)
#' # limit the dimension
#' cubical(dataset, max_dim = 1)
#' 
#' # sublevel versus superlevel
#' cubical(volcano)
#' cubical(volcano, sublevel = FALSE)
#'
#' # V- versus T-construction
#' cubical(volcano, sublevel = FALSE)
#' cubical(volcano, sublevel = FALSE, construction = "T")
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
    construction = "V",
    top_dim = FALSE,
    embedded = FALSE,
    sublevel = TRUE,
    output = c("PHom", "persistence"),
    ...,
    dataset = NULL,
    method = NULL
) {
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # record the user-facing threshold before transformations
  threshold_param <- threshold

  # do this before checks since it modifies `x`
  if (! is.logical(sublevel) || is.na(sublevel))
    stop("`sublevel` must be `TRUE` or `FALSE`.")
  if (! sublevel) {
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
  
  # validate and normalize `construction` (mirrors cubicalripserq's API)
  construction <- match.arg(toupper(construction), c("V", "T"))
  tconstruction <- identical(construction, "T")
  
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
  ans <- switch(
    match.arg(output),
    PHom = {
      lifecycle::deprecate_soft(
        "1.1.0",
        I("'PHom' class"),
        with = I("'persistence' from the {phutil} package"),
        id = "PHom"
      )
      new_PHom(ans)
    },
    persistence = phutil::as_persistence(
      ans,
      engine = "ripserr::cubical",
      filtration = "cubical",
      parameters = list(
        max_dim = max_dim,
        threshold = threshold_param,
        construction = construction,
        top_dim = top_dim,
        embedded = embedded,
        sublevel = sublevel
      )
    )
  )
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export
cubical.matrix <- function(x, ..., dataset = NULL) {
  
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
  
  # return
  return(ans)
}

#' @rdname cubical
#' @export
cubical.numeric <- function(x, ..., dataset = NULL) {
  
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
  
  return(ans)
}

#' @rdname cubical
#' @export
cubical.ts <- function(x, ..., dataset = NULL) {
  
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
  
  return(ans)
}
