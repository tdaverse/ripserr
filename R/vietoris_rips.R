#' @title Vietoris-Rips persistent homology via `Ripser`
#' 
#' @description Compute the persistent homology of a Vietoris-Rips filtration
#'   constructed from a distance matrix. `vietoris_rips()` wraps bindings to the
#'   C++ library [`Ripser`](https://github.com/Ripser/ripser) with pre- and
#'   post-processing conveniences.
#'   
#' @details A _Vietoris-Rips complex_ \eqn{R_d(X)} is constructed on a point
#'   cloud (a finite metric space) \eqn{X} for a diameter \eqn{d} as a simplex
#'   for every vertex set of diameter at most \eqn{d}. The _Vietoris-Rips
#'   filtration_ comprises the nested sequence of VR complexes \eqn{\empty
#'   \subseteq \cdots \subseteq R_d(X) \subseteq \cdots \subseteq K(X)}, where
#'   \eqn{K(X)} is the complete complex on \eqn{X}.
#'
#'   `vietoris_rips()` has two primary S3 methods: [`dist`][stats::dist], to
#'   which [matrices][base::matrix] and [data frames][base::data.frame] are
#'   transformed during dispatch, and `numeric`, to which uni- and multivariate
#'   [time series][stats::ts] are transformed. Time series are transformed to
#'   matrices via the Takens (sliding window) embedding proposed in Perea &
#'   Harer (2015) <doi:10.1007/s10208-014-9206-z> and used to obtain
#'   quasi-attractors in Umeda (2017) <doi:10.1527/tjsai.D-G72>. (NB: If a
#'   multi-time series is unclassed, then method dispatch will pass it to
#'   `vietoris_rips.matrix`).
#' 
#' @param dataset object on which to calculate persistent homology
#' @param ... other relevant parameters
#' @rdname vietoris_rips
#' @export vietoris_rips
#' @return `PHom` object
#' @examples
#'
#' # create a 2-d point cloud of a circle (100 points)
#' num.pts <- 100
#' rand.angle <- runif(num.pts, 0, 2*pi)
#' pt.cloud <- cbind(cos(rand.angle), sin(rand.angle))
#'
#' # calculate persistent homology (num.pts by 3 numeric matrix)
#' pers.hom <- vietoris_rips(pt.cloud)
#' 
#' # sliding window persistent homology
#' ( ld.phom <- vietoris_rips(ldeaths, data_dim = 12) )
#' plot(
#'   ld.phom$birth, ld.phom$death,
#'   pch = ld.phom$dimension + 1, col = ld.phom$dimension + 1,
#'   xlim = c(0, 3200), ylim = c(0, 3200), asp = 1
#' )
#' abline(a = 0, b = 1)
#' 
#' # multiple time series; window defaults to period
#' ( sb.phom <- vietoris_rips(Seatbelts[, 2:4]) )
#' plot(
#'   sb.phom$birth, sb.phom$death,
#'   pch = sb.phom$dimension + 1, col = sb.phom$dimension + 1,
#'   xlim = c(0, 1600), ylim = c(0, 1600), asp = 1
#' )
#' abline(a = 0, b = 1)
#'
#' # coefficient field matters
#' data(projective_plane)
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, p = 2L)
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, p = 3L)
# Notes:
# - figure out format from `dataset`
# - return_format will be "df" (opinionated) w/ additional "PHom" S3 class
# - standardize will be a different method (can be connected w/ magrittr pipe)
# - apart from dataset, only `max_dim = 1L, threshold = -1, p = 2L` are needed
vietoris_rips <- function(dataset, ...) {
  UseMethod("vietoris_rips")
}

# dispatch to the appropriate C++ binding based on the coefficient modulus
ripser_cpp_dist <- function(dataset, dim, thresh, ratio, p) {
  if (p == 2L) {
    ripser_cpp_dist_2_binding(dataset, dim, thresh, ratio, p)
  } else {
    ripser_cpp_dist_p_binding(dataset, dim, thresh, ratio, p)
  }
}

#' @rdname vietoris_rips
#' @export vietoris_rips.data.frame
#' @export
vietoris_rips.data.frame <- function(dataset, ...) {
  
  # convert to matrix and pass to vietoris_rips.matrix
  ans <- vietoris_rips.matrix(as.matrix(dataset), ...)
  
  # return
  return(ans)
}

#' @param max_dim maximum dimension of persistent homology features to be
#'   calculated
#' @param dim deprecated; passed to `max_dim` or ignored if `max_dim` is
#'   specified
#' @param threshold maximum simplicial complex diameter to explore
#' @param p prime field in which to calculate persistent homology
#' @rdname vietoris_rips
#' @export vietoris_rips.matrix
#' @export
vietoris_rips.matrix <- function(
    dataset,
    max_dim = 1L,
    threshold = -1,
    p = 2L,
    dim = NULL,
    ...
) {
  
  # shortcut for special case (only 1 row should return empty PHom)
  if (nrow(dataset) == 1L) return(new_PHom())
  
  # handle `dim` if passed
  if (! is.null(dim)) {
    max_dim_use <- "max_dim" %in% names(match.call())
    warning("`dim` parameter has been deprecated; ",
            if (max_dim_use) "using" else "use",
            " `max_dim` instead.",
            immediate. = TRUE, call. = TRUE)
    if (! max_dim_use) max_dim <- dim
  }
  
  # ensure valid arguments passed
  validate_params_vr(
    max_dim = max_dim,
    threshold = threshold,
    p = p
  )
  validate_mat_vr(dataset = dataset)
  
  # convert no-threshold value
  if (threshold == -1) threshold <- Inf
  
  # convert distance matrix
  dataset <- stats::dist(dataset)
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(dataset, max_dim, threshold, 1., p)
  
  # coerce to 'PHom' class
  ans <- new_PHom(ripser_ans_to_df(ans))
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export vietoris_rips.dist
#' @export
vietoris_rips.dist <- function(
    dataset,
    max_dim = 1L,
    threshold = -1,
    p = 2L,
    dim = NULL,
    ...
) {
  
  # handle `dim` if passed
  if (! is.null(dim)) {
    max_dim_use <- "max_dim" %in% names(match.call())
    warning("`dim` parameter has been deprecated; ",
            if (max_dim_use) "using" else "use",
            " `max_dim` instead.",
            immediate. = TRUE, call. = TRUE)
    if (! max_dim_use) max_dim <- dim
  }
  
  # ensure valid arguments passed
  validate_params_vr(
    max_dim = max_dim,
    threshold = threshold,
    p = p
  )
  validate_dist_vr(dataset = dataset)
  
  # convert no-threshold value
  if (threshold == -1) threshold <- Inf
  
  # convert distance matrix
  dataset <- dataset
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(dataset, max_dim, threshold, 1., p)
  
  # coerce to 'PHom' class
  ans <- new_PHom(ripser_ans_to_df(ans))
  
  # return
  return(ans)
}

#' @aliases vietoris_rips.numeric vietoris_rips.ts
#' @importFrom stats tsp
#' @param data_dim desired end data dimension (for `"ts"`, defaults to obs/time
#'   if > 1)
#' @param dim_lag time series lag factor between dimensions
#' @param sample_lag time series lag factor between samples (rows)
#' @param method currently only allows `"qa"` (quasi-attractor method)
#' @rdname vietoris_rips
#' @export vietoris_rips.numeric
#' @export
vietoris_rips.numeric <- function(
    dataset,
    data_dim = 2L,
    dim_lag = 1L, sample_lag = 1L,
    method = "qa",
    ...
) {
  
  # ensure valid arguments passed
  validate_params_ts_vr(
    vec_len = if (is.matrix(dataset)) nrow(dataset) else length(dataset),
    data_dim = data_dim,
    dim_lag = dim_lag,
    sample_lag = sample_lag,
    method = method
  )
  
  # convert numeric vector (as time series) to appropriate matrix
  converted <- switch(
    method,
    qa = if (is.matrix(dataset)) {
      numeric_matrix_to_quasi_attractor(
        dataset, data_dim,
        dim_lag, sample_lag
      )
    } else {
      numeric_vector_to_quasi_attractor(
        dataset, data_dim,
        dim_lag, sample_lag
      )
    },
    stop(paste("invalid method; this line of code should never be reached"))
  )
  
  # pass matrix to vietoris_rips.matrix
  ans <- vietoris_rips.matrix(converted, ...)
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export vietoris_rips.ts
#' @export
vietoris_rips.ts <- function(
    dataset,
    data_dim = max(tsp(dataset)[3], 2),
    ...
) {
  
  # convert to numeric vector and pass to vietoris_rips.numeric
  ans <- vietoris_rips.numeric(as.numeric(dataset), data_dim = data_dim, ...)
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export vietoris_rips.mts
#' @export
vietoris_rips.mts <- function(
    dataset,
    data_dim = max(tsp(dataset)[3], 2),
    ...
) {
  
  # convert to numeric matrix and pass to vietoris_rips.numeric
  ans <- vietoris_rips.numeric(as.matrix(dataset), data_dim = data_dim, ...)
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export vietoris_rips.default
#' @export
vietoris_rips.default <- function(dataset, ...) {
  stop(paste("no method for the generic vietoris_rips function exists for",
             "objects with class:", class(dataset)))
}
