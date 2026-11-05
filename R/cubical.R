#' This function is an R wrapper for the CubicalRipser C++ library to calculate
#' persistent homology. For more information on the C++ library, see
#' <https://github.com/CubicalRipser>. For more information on how objects of
#' different classes are evaluated by `cubical`, read the Details section
#' below.
#' 
#' `cubical.array` assumes `dataset` is a lattice, with each element containing
#' the value of the lattice at the point represented by the indices of the
#' element in the `array`.
#' 
#' `cubical.matrix` is redundant for versions of `R` at or after 4.0. For
#' previous versions of `R`, in which objects with class `matrix` do not
#' necessarily also have class `array`, `dataset` is converted to an `array`
#' and persistent homology is then calculated using `cubical.array`.
#' 
#' Note that the superlevel set filtration (`sublevel = FALSE`) will yield a
#' persistence diagram in which `death` precedes `birth`.
#' 
#' @title Calculating Persistent Homology via a Cubical Complex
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
#' @param threshold maximum filtration value to consider
#' @param method deprecated; the C++ backend uses Link Join only and
#'   this argument is ignored
#' @param sublevel logical; whether to take the sublevel set filtration or else
#'   the superlevel set filtration
#' @export cubical.array
#' @export
cubical.array <- function(
    dataset,
    threshold = .Machine$double.xmax,
    method = "lj",
    sublevel = TRUE,
    ...
) {
  # do this before checks since it modifies `dataset`
  if (! is.logical(sublevel) || is.na(sublevel))
    stop("`sublevel` must be `TRUE` or `FALSE`.")
  if (! sublevel) dataset <- -dataset
  
  # handle deprecated `method` argument
  if (!missing(method)) {
    warning("`method` parameter has been deprecated; ",
            "ignoring `method`; the C++ backend uses Link Join only.",
            immediate. = TRUE, call. = TRUE)
  }
  
  # ensure valid arguments passed
  validate_params_cub(threshold = threshold)
  validate_arr_cub(dataset)
  
  # calculate persistent homology using the updated CubicalRipser binding
  ans <- cubicalripser_cpp_compute(as.vector(dataset), dim(dataset), threshold = threshold)
  
  # remove never-dying features (death at threshold)
  remove_row <- which(ans[, 3L] == threshold)
  if (length(remove_row) > 0L)
    ans <- ans[-remove_row, , drop = FALSE]
  
  if (! sublevel) ans[, c(2L, 3L)] <- -ans[, c(2L, 3L)]
  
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
