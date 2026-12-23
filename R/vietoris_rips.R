#' @aliases vietoris_rips.numeric vietoris_rips.ts
#'
#' @title Vietoris-Rips persistent homology via `Ripser`
#' 
#' @description Compute the persistent homology of a Vietoris-Rips filtration
#'   constructed from a distance matrix. `vietoris_rips()` wraps bindings to the
#'   C++ library [`Ripser`](https://github.com/Ripser/ripser) with pre- and
#'   post-processing conveniences.
#' 
#' @param x Object (data set) for which to compute persistent homology.
#' @param ... Arguments passed to methods.
#' @param max_dim Integer; maximum dimension of persistent pairs to compute.
#' @param threshold Numeric; diameter at which to censor the filtration.
#' @param min_ratio Numeric; value \eqn{r} at which to include only persistent
#'   pairs with death-to-birth ratio _strictly_ greater than \eqn{r}.
#' @param modulus Integer; modulus of coefficient field (must be prime).
#' @param dataset Deprecated; use `x` instead.
#' @param embed_dim Integer; dimension of the embedding space (defaults to
#'   obs/time if > 1, else 2, for `ts`/`mts`).
#' @param embed_delay Integer or one of `"autocorrelation"` and
#'   `"quarterperiod"`; delay lag between embedding dimensions, or a method to
#'   select it based on the input (defaults to obs/4*time, rounded up).
#' @param stride Integer; lag between successive sliding windows.
#' @param method currently only allows `"qa"` (quasi-attractor method)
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
#'   quasi-attractors in Umeda (2017) <doi:10.1527/tjsai.D-G72>. In these cases,
#'   `embed_delay` may be selected automatically by the autocorrelation method
#'   (first local minimum of the absolute autocorrelation) or by the
#'   quarter-period method (one quarter the dominant period). The arguments
#'   `data_dim`, `dim_lag`, and `sample_lag` are deprecated; use `embed_dim`,
#'   `embed_delay`, and `stride` instead. (NB: If a multi-time series is
#'   unclassed, then method dispatch will pass it to `vietoris_rips.matrix`).
#'
#' @section Limits: Point cloud size \eqn{n} is bounded by the simplex index
#'   used by `Ripser`: computing up to dimension \eqn{k} requires the binomial
#'   coefficient \eqn{\binom{n}{k + 2}} to fit in a signed 64-bit integer
#'   (\eqn{2^{63} - 1}) with default bindings, 56-bit (\eqn{2^{55} - 1}) with
#'   coefficient fields enabled. Memory is quadratic with \eqn{n} and will limit
#'   practical use.
#' 
#' @section Version: 
#'   The package binds `Ripser` adapted from version `1.2.1+` at commit
#'   `01add51ff64aaf40889483260cc5c3b7d0f2a1e7`.
#' 
#' @return A `PHom` object.
#'
#' @examples
#' 
#' # VR persistent homology of a pseudometric space
#' plot(cmdscale(eurodist), asp = 1)
#' ( euro_vr <- vietoris_rips(eurodist, max_dim = 0) )
#' # equivalent to single-linkage clustering in degree 0
#' ( euro_sl <- hclust(eurodist, method = "single") )
#' cbind(
#'   euro_sl$height,
#'   subset(euro_vr, is.finite(death))$death
#' )
#' 
#' # transforms point clouds (coordinates) to `dist` using euclidean distance
#' plot(quakes[, 1:2], asp = 1)
#' quake_vr <- vietoris_rips(
#'   subset(quakes, select = c(lat, long)),
#'   min_ratio = 1.2
#' )
#' quake_vr
#' quake_vr1 <- subset(quake_vr, dimension == 1L)
#' plot(
#'   quake_vr1$birth, quake_vr1$death,
#'   asp = 1,
#'   pch = 2, col = 2,
#'   xlim = c(0, 6), ylim = c(0, 6)
#' )
#' abline(a = 0, b = 1)
#' 
#' # send time series through a sliding window embedding
#' plot(ldeaths)
#' ( ld_vr <- vietoris_rips(ldeaths, embed_dim = 4) )
#' plot(
#'   ld_vr$birth, ld_vr$death,
#'   pch = ld_vr$dimension + 1, col = ld_vr$dimension + 1,
#'   xlim = c(0, 1600), ylim = c(0, 1600), asp = 1
#' )
#' abline(a = 0, b = 1)
#' 
#' # embedding dimension defaults to quarter-period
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
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, modulus = 2L)
#' vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5, modulus = 3L)
#' 
#' @importFrom stats tsp
#' @rdname vietoris_rips
#' @export
vietoris_rips <- function(x, ..., dataset = NULL) {
  if (missing(x)) {
    if (missing(dataset)) stop("argument `x` is missing", call. = FALSE)
    x <- dataset
  }
  UseMethod("vietoris_rips", x)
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
#' @export
vietoris_rips.data.frame <- function(x, ..., dataset = NULL) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # convert to matrix and pass to vietoris_rips.matrix
  ans <- vietoris_rips.matrix(as.matrix(x), ...)
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.matrix <- function(
    x,
    max_dim = 1L,
    threshold = NULL,
    min_ratio = 1.,
    modulus = 2L,
    ...,
    dataset = NULL
) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # handle retired `p` argument
  if ("p" %in% names(list(...))) {
    stop("The coefficient field order should be specified using `modulus`; ",
         "the `p` argument was previously non-functional should not be used.",
         call. = FALSE)
  }
  
  # shortcut for special case (only 1 row should return empty PHom)
  if (nrow(x) == 1L) {
    ans <- new_PHom()
    attr(ans, "call") <- call
    return(ans)
  }
  
  # convert no-threshold value
  if (is.null(threshold)) threshold <- Inf
  # previous default
  if (threshold == -1) {
    warning("Set `threshold = Inf`, not `-1`, for the complete filtration.")
    threshold <- Inf
  }
  
  # ensure valid arguments passed
  validate_params_vr(
    max_dim = max_dim,
    threshold = threshold,
    min_ratio = min_ratio,
    modulus = modulus
  )
  validate_mat_vr(x = x)

  # convert distance matrix
  x <- stats::dist(x)
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(x, max_dim, threshold, min_ratio, modulus)
  
  # coerce to 'PHom' class
  ans <- new_PHom(ripser_ans_to_df(ans))
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.dist <- function(
    x,
    max_dim = 1L,
    threshold = NULL,
    min_ratio = 1.,
    modulus = 2L,
    ...,
    dataset = NULL
) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # handle retired `p` argument
  if ("p" %in% names(list(...))) {
    stop("The coefficient field order should be specified using `modulus`; ",
         "the `p` argument was previously non-functional should not be used.",
         call. = FALSE)
  }
  
  # convert no-threshold value
  if (is.null(threshold)) threshold <- Inf
  # previous default
  if (threshold == -1) {
    warning("Set `threshold = Inf`, not `-1`, for the complete filtration.")
    threshold <- Inf
  }
  
  # ensure valid arguments passed
  validate_params_vr(
    max_dim = max_dim,
    threshold = threshold,
    min_ratio = min_ratio,
    modulus = modulus
  )
  validate_dist_vr(x = x)
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(x, max_dim, threshold, min_ratio, modulus)
  
  # coerce to 'PHom' class
  ans <- new_PHom(ripser_ans_to_df(ans))
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.numeric <- function(
    x,
    embed_dim = 2L,
    embed_delay = 1L,
    stride = 1L,
    method = "qa",
    ...,
    dataset = NULL
) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  dots <- list(...)
  dep <- reconcile_deprecated_dots(dots, "data_dim", "embed_dim",
                                  embed_dim, missing(embed_dim))
  embed_dim <- dep$value; dots <- dep$dots
  dep <- reconcile_deprecated_dots(dots, "dim_lag", "embed_delay",
                                  embed_delay, missing(embed_delay))
  embed_delay <- dep$value; dots <- dep$dots
  dep <- reconcile_deprecated_dots(dots, "sample_lag", "stride",
                                  stride, missing(stride))
  stride <- dep$value; dots <- dep$dots
  x <- reconcile_deprecated_dataset(x, dataset, missing(x), missing(dataset))
  embed_delay <- resolve_embed_delay(embed_delay, x)
  
  # ensure valid arguments passed
  validate_params_ts_vr(
    vec_len = if (is.matrix(x)) nrow(x) else length(x),
    embed_dim = embed_dim,
    embed_delay = embed_delay,
    stride = stride,
    method = method
  )
  
  # convert numeric vector (as time series) to appropriate matrix
  converted <- switch(
    method,
    qa = if (is.matrix(x)) {
      numeric_matrix_to_quasi_attractor(x, embed_dim, embed_delay, stride)
    } else {
      numeric_vector_to_quasi_attractor(x, embed_dim, embed_delay, stride)
    },
    stop(paste("invalid method; this line of code should never be reached"))
  )
  
  # pass matrix to vietoris_rips.matrix
  ans <- do.call(vietoris_rips.matrix, c(list(converted), dots))
  attr(ans, "call") <- call
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.ts <- function(
    x,
    embed_dim = max(tsp(x)[3], 2),
    embed_delay = max(ceiling(tsp(x)[3] / 4), 1),
    ...,
    dataset = NULL
) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  dots <- list(...)
  dep <- reconcile_deprecated_dots(dots, "data_dim", "embed_dim",
                                  embed_dim, missing(embed_dim))
  embed_dim <- dep$value; dots <- dep$dots
  dep <- reconcile_deprecated_dots(dots, "dim_lag", "embed_delay",
                                  embed_delay, missing(embed_delay))
  embed_delay <- dep$value; dots <- dep$dots
  x <- reconcile_deprecated_dataset(x, dataset, missing(x), missing(dataset))
  ans <- do.call(
    vietoris_rips.numeric,
    c(list(as.numeric(x), embed_dim = embed_dim, embed_delay = embed_delay),
      dots)
  )
  attr(ans, "call") <- call
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.mts <- function(
    x,
    embed_dim = max(tsp(x)[3], 2),
    embed_delay = max(ceiling(tsp(x)[3] / 4), 1),
    ...,
    dataset = NULL
) {
  call <- match.call()
  call[[1L]] <- as.name("vietoris_rips")
  dots <- list(...)
  dep <- reconcile_deprecated_dots(dots, "data_dim", "embed_dim",
                                  embed_dim, missing(embed_dim))
  embed_dim <- dep$value; dots <- dep$dots
  dep <- reconcile_deprecated_dots(dots, "dim_lag", "embed_delay",
                                  embed_delay, missing(embed_delay))
  embed_delay <- dep$value; dots <- dep$dots
  x <- reconcile_deprecated_dataset(x, dataset, missing(x), missing(dataset))
  ans <- do.call(
    vietoris_rips.numeric,
    c(list(as.matrix(x), embed_dim = embed_dim, embed_delay = embed_delay),
      dots)
  )
  attr(ans, "call") <- call
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.default <- function(x, ..., dataset = NULL) {
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  stop(paste("no method for the generic vietoris_rips function exists for",
             "objects with class:", class(x)))
}
