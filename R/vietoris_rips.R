# BRACE: Merge note for `coefficients`: it appends projective_plane examples
# using `p =` to this roxygen block and inserts a ripser_cpp_dist() dispatch
# wrapper after the generic. Keep both; convert example `p =` to `modulus =`,
# and leave the wrapper's internal `p` plumbing intact.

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
#' @param ratio Numeric; value \eqn{r} at which to include only persistent pairs
#'   with death-to-birth ratio greater than \eqn{r}.
#' @param modulus Integer; modulus of coefficient field (must be prime).
#' @param dataset Deprecated; use `x` instead.
#' @param embed_dim Integer; dimension of the embedding space (defaults to
#'   obs/time if > 1, else 2, for `ts`/`mts`).
#' @param embed_delay Integer or one of `"autocorrelation"` and
#'   `"quarterperiod"`; delay lag between embedding dimensions, or a method to
#'   select it based on the input (defaults to obs/4*time, rounded up).
#' @param stride Integer; lag between successive sliding windows.
#' @param method currently only allows `"qa"` (quasi-attractor method)
#' @param output class of output object; either `PHom` (default; legacy)
#'   or `persistence` (from the
#'   **[phutil](https://cran.r-project.org/package=phutil)** package)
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
#' @return `PHom` or [`persistence`][phutil::as_persistence] object
#'
#' @examples
#'
#' # create a 2-D point cloud of a circle
#' set.seed(946676)
#' theta <- runif(100, 0, 2*pi)
#' pc <- cbind(cos(theta), sin(theta))
#' plot(pc, asp = 1)
#' # calculate persistent homology
#' ( ph <- vietoris_rips(pc) )
#' # inspect features
#' head(ph)
#' tail(ph)
#' # impose thresholds
#' tail(vietoris_rips(pc, threshold = 1))
#' tail(vietoris_rips(pc, threshold = .2))
#' 
#' # sliding window persistent homology
#' ( ld.phom <- vietoris_rips(ldeaths, embed_dim = 12) )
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

#' @rdname vietoris_rips
#' @export
vietoris_rips.data.frame <- function(x, ..., dataset = NULL) {
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # convert to matrix and pass to vietoris_rips.matrix
  ans <- vietoris_rips.matrix(as.matrix(x), ...)
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.matrix <- function(
    x,
    max_dim = 1L,
    threshold = NULL,
    ratio = 1.,
    modulus = 2L,
    output = c("PHom", "persistence"),
    ...,
    dataset = NULL
) {
  
  # handle deprecated `dataset` argument
  if (!missing(dataset)) {
    warning("`dataset` has been deprecated; use `x` instead.",
            call. = FALSE)
    if (missing(x)) x <- dataset
  }
  
  # capture additional parameters passed by time series methods
  dots <- list(...)
  # handle retired `p` argument
  if ("p" %in% names(dots)) {
    stop("The coefficient field order should be specified using `modulus`; ",
         "the `p` argument was previously non-functional should not be used.",
         call. = FALSE)
  }
  extra_parameters <- dots[[".parameters"]]
  if (is.null(extra_parameters)) extra_parameters <- list()
  
  # shortcut for special case (only 1 row should return empty PHom)
  if (nrow(x) == 1L) {
    return(switch(
      match.arg(output),
      PHom = {
        lifecycle::deprecate_soft(
          "1.1.0",
          I("'PHom' class"),
          with = I("'persistence' from the {phutil} package"),
          id = "PHom"
        )
        new_PHom()
      },
      persistence = phutil::as_persistence(
        matrix(NA_real_, nrow = 0L, ncol = 3L),
        engine = "ripserr::vietoris_rips",
        filtration = "Vietoris-Rips",
        parameters = c(
          list(
            max_dim = max_dim,
            threshold = threshold,
            modulus = modulus
          ),
          extra_parameters
        )
      )
    ))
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
    ratio = ratio,
    modulus = modulus
  )
  validate_mat_vr(x = x)

  # convert distance matrix
  x <- stats::dist(x)
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(x, max_dim, threshold, ratio, modulus)
  
  # coerce to 'PHom' class
  ans <- switch(
    match.arg(output),
    PHom = {
      lifecycle::deprecate_soft(
        "1.1.0",
        I("'PHom' class"),
        with = I("'persistence' from the {phutil} package"),
        id = "PHom"
      )
      new_PHom(ripser_ans_to_df(ans))
    },
    persistence = phutil::as_persistence(
      ans,
      engine = "ripserr::vietoris_rips",
      filtration = "Vietoris-Rips",
      parameters = c(
        list(
          max_dim = max_dim,
          threshold = threshold,
          modulus = modulus
        ),
        extra_parameters
      )
    )
  )
  
  # return
  return(ans)
}

#' @rdname vietoris_rips
#' @export
vietoris_rips.dist <- function(
    x,
    max_dim = 1L,
    threshold = NULL,
    ratio = 1.,
    modulus = 2L,
    output = c("PHom", "persistence"),
    ...,
    dataset = NULL
) {
  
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
    ratio = ratio,
    modulus = modulus
  )
  validate_dist_vr(x = x)
  
  # calculate persistent homology
  ans <- ripser_cpp_dist(x, max_dim, threshold, ratio, modulus)
  
  # coerce to 'PHom' class
  ans <- switch(
    match.arg(output),
    PHom = {
      lifecycle::deprecate_soft(
        "1.1.0",
        I("'PHom' class"),
        with = I("'persistence' from the {phutil} package"),
        id = "PHom"
      )
      new_PHom(ripser_ans_to_df(ans))
    },
    persistence = phutil::as_persistence(
      ans,
      engine = "ripserr::vietoris_rips",
      filtration = "Vietoris-Rips",
      parameters = list(
        max_dim = max_dim,
        threshold = threshold,
        modulus = modulus
      )
    )
  )
  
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
  ans <- do.call(
    vietoris_rips.matrix,
    c(
      list(converted),
      list(.parameters = list(
        embed_dim = embed_dim,
        embed_delay = embed_delay,
        stride = stride,
        method = method
      )),
      dots
    )
  )
  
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
