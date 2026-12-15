#####AUTO-ERROR MESSAGES#####
error_class <- function(var, param_name, desired_class) {
  if (all(!(desired_class %in% class(var)))) {
    stop(paste0(param_name, " parameter must be of class ", desired_class,
                ", passed value (class) = ", var, " (", class(var), ")"))
  }
}

# reconcile a deprecated argument passed via ...
reconcile_deprecated_dots <- function(dots, old, new, new_value, new_missing) {
  if (old %in% names(dots)) {
    if (!new_missing) {
      stop("Use `", new, "` instead of deprecated `", old, "`.", call. = FALSE)
    }
    warning("`", old, "` is deprecated; use `", new, "` instead.", call. = FALSE)
    new_value <- dots[[old]]
    dots[[old]] <- NULL
  }
  list(value = new_value, dots = dots)
}

reconcile_deprecated_dataset <- function(x, dataset, x_missing, dataset_missing) {
  if (!dataset_missing) {
    warning("`dataset` has been deprecated; use `x` instead.", call. = FALSE)
    if (x_missing) x <- dataset
  }
  x
}

error_integer <- function(x, param_name) {
  error_class(x, param_name, c("integer", "numeric"))
  
  if (!close_to_integer(x)) {
    stop(paste(param_name, "parameter must be an integer, passed value =",
               x, "with class", class(x)))
  }
}

#####NUMERICAL STUFF#####
# check if two numeric vars are close enough to be considered equal
close_numeric <- function(x, y, epsilon = 1e-6) {
  return(abs(x - y) < epsilon)
}

# confirm that x is within epsilon distance from an integer
close_to_integer <- function(x, epsilon = 1e-6) {
  return(abs(x - round(x)) < epsilon)
}

#####PARAMETER VALIDATION FUNCTIONS#####
# BRACE: Merge note for `coefficients`: it adds a `p < 2` check in
# validate_params_vr(); rename that check and its message to `modulus` and
# retain it.
# make sure parameters for vietoris_rips make sense
validate_params_vr <- function(max_dim, threshold, ratio, modulus) {
  # stuff for max_dim
  error_integer(max_dim, "max_dim")
  
  if (max_dim < 0) {
    stop(paste("max_dim parameter must be non-negative, passed value =",
               max_dim))
  }
  
  # stuff for ratio
  if (
    length(ratio) != 1L ||
    ! is.numeric(ratio) || is.na(ratio) ||
    ratio < 1 || is.infinite(ratio)
  ) {
    stop("`ratio` must be a single finite number, 1 or greater.")
  }
  
  # stuff for threshold
  error_class(threshold, "threshold", c("integer", "numeric"))
  if (threshold < 0) {
    stop(paste("`threshold` must be non-negative, passed value = ", threshold))
  }
  
  # stuff for modulus
  # primality is checked in C++
  error_integer(modulus, "modulus")
}

# make sure parameters for vietoris_rips time series make sense
validate_params_ts_vr <- function(vec_len,
                                  embed_dim,
                                  embed_delay, stride,
                                  method) {
  # embed_dim checks
  error_integer(embed_dim, "embed_dim")
  if (embed_dim < 2) {
    stop(paste("embed_dim parameter must be at least 2, passed value =",
               embed_dim))
  }
  
  # embed_delay checks
  error_integer(embed_delay, "embed_delay")
  if (embed_delay < 1) {
    stop(paste("embed_delay must be a positive integer, passed value =",
               embed_delay))
  } else if (embed_delay > vec_len) {
    stop(paste("embed_delay must be less than the number of elements in the time",
               "series, passed embed_delay =", embed_delay,
               "and time series length =", vec_len))
  }
  
  # stride checks
  error_integer(stride, "stride")
  if (stride < 1) {
    stop(paste("stride must be a positive integer, passed value =",
               stride))
  } else if (stride > vec_len) {
    stop(paste("stride must be less than the number of elements in the",
               "time series, passed stride =", stride,
               "and time series length =", vec_len))
  }
  
  # math checks for combos
  n_rows <- ceiling(vec_len / stride) - (embed_dim - 1) * embed_delay
  if (n_rows < 3) {
    stop(paste0("With the provided parameters, the number of rows in the ",
         "resulting matrix will be ", n_rows, " (less than 2), passed values ",
         "of relevant variables are: time series length = ", vec_len,
         "; stride = ", stride, "; embed_dim = ", embed_dim,
         "; embed_delay = ", embed_delay))
  }
  
  # method checks; only quasi-attractor ("qa") implemented so far
  if (!(method %in% c("qa"))) {
    stop(paste(method, "is not a valid option for the method parameter"))
  }
}

# make sure parameters for cubical make sense
validate_params_cub <- function(threshold) {
  # stuff for threshold
  error_class(threshold, "threshold", c("numeric", "integer"))
}

# make sure valid x is used for cubical
validate_arr_cub <- function(x, top_dim = FALSE) {
  dims <- dim(x)
  
  # make sure correct class (in case generic method manually called)
  error_class(x, "x", "array")
  
  # x should have 1, 2, 3, or 4 dimensions (only ones supported)
  if (!(length(dims) %in% seq(4))) {
    stop(paste("x parameter must have at most 4 dimensions,",
               "passed argument has", length(dims), "dimensions"))
  }
  
  # ensure array contains numeric values
  if (!is.numeric(x)) {
    stop(paste("x parameter must contain numeric values, passed",
               "argument does not (per `base::is.numeric`)"))
  }
  
  # make sure x contains at least 1 value
  if (prod(dims) == 0) {
    stop(paste("x parameter must contain at least 1 value"))
  }
  
  # # make sure x is not too large (when planar fast path is not used):
  # # reject axes the C++ 15-bit coordinate encoding cannot represent
  # CUBE_MAX_AXIS <- 32760L
  # ndim <- length(dims)
  # full_dims <- c(dims, rep(1L, 4L - ndim))
  # alexander <- isTRUE(top_dim) && ndim > 1L && all(dims > 1L)
  # planar_fast <- ndim <= 2L && ! alexander
  # if (! planar_fast) {
  #   too_long <- which(full_dims > CUBE_MAX_AXIS)
  #   if (length(too_long) > 0L) {
  #     axis <- too_long[1L]
  #     stop("input axis ", axis, " of length ", full_dims[axis],
  #          " exceeds the maximum ", CUBE_MAX_AXIS, " supported")
  #   }
  # }
  
  # no missing values
  if (!all(stats::complete.cases(x))) {
    stop(paste("x parameter must not have any missing values, passed",
               "argument contains", sum(!stats::complete.cases(x)),
               "missing values"))
  }
}

validate_mat_vr <- function(x) {
  # correct class
  error_class(x, "x", "matrix")
  
  # min size
  if (nrow(x) < 1) {
    stop(paste("x parameter must have at least 1 row, number of rows in",
               "passed x =", nrow(x)))
  } else if (ncol(x) < 2) {
    stop(paste("x parameter must have at least 2 columns, number of",
               "columns in passed x =", ncol(x)))
  }
  
  # no missing elements
  if (!all(stats::complete.cases(x))) {
    stop(paste("x parameter must not have any missing values, rows with",
               "missing values in passed data frame =",
               which(!stats::complete.cases(x))))
  }
  
  # all numeric elements
  if (!is.numeric(x)) {
    stop("x must contain numeric values, passed x has class =",
         class(x))
  }
}

validate_dist_vr <- function(x) {
  # correct class
  error_class(x, "x", "dist")
  
  # min size
  if (attr(x, "Size") < 3) {
    stop("x parameter must contain at least 3 elements, passed dist",
         "object contains", attr(x, "Size"), "elements")
  }
  
  # no missing elements
  if (!all(stats::complete.cases(x))) {
    stop(paste("x parameter must not have any missing values, elements",
               "that are missing values inmissing values in passed dist =",
               which(!stats::complete.cases(x))))
  }
  
  # all numeric elements
  if (!all(is.numeric(x))) {
    stop(paste("x parameter must only contain numeric values, elements",
               "in passed dist object that are not numeric =",
               which(!is.numeric(x))))
  }
}

#####DATA FORMATTING#####

# convert time series to matrix for persistent homology
#   calculation based on quasi-attractor method in:
#     Umeda Y. Time Series Classification via Topological Data Analysis.
#     Transactions of the Japanese Society for Artificial Intelligence. 2017;
#     32(3): DG72 1-12. doi: 10.1527/tjsai.D-G72
numeric_vector_to_quasi_attractor <- function(
    vec, embed_dim, embed_delay, stride
) {
  # sequence of terms to be included in final series
  sample_seq <- seq(from = 1, to = length(vec), by = stride)
  
  # setup matrix
  ans_mat <- matrix(NA,
                    ncol = embed_dim,
                    nrow = length(sample_seq) - embed_delay * (embed_dim - 1))
  
  # fill in matrix column-wise
  for (curr_col in seq_len(ncol(ans_mat))) {
    start_seq <- 1 + embed_delay * (curr_col - 1)
    end_seq <- start_seq + nrow(ans_mat) - 1
    
    curr_seq <- sample_seq[start_seq : end_seq]
    curr_val <- vec[curr_seq]
    
    ans_mat[, curr_col] <- curr_val
  }
  
  # return
  return(ans_mat)
}
numeric_matrix_to_quasi_attractor <- function(
    mat, embed_dim, embed_delay, stride
) {
  # convert vector to single-column matrix
  mat <- as.matrix(mat)
  
  # initialize matrix
  sample_seq <- seq(from = 1, to = nrow(mat), by = stride)
  ans_mat <- matrix(
    NA_real_,
    nrow = length(sample_seq) - embed_delay * (embed_dim - 1L),
    ncol = ncol(mat) * embed_dim
  )
  
  # fill in matrix window-wise
  for (col_c in seq_len(embed_dim)) {
    seq_c <- sample_seq[1 + embed_delay * (col_c - 1L) + seq(nrow(ans_mat)) - 1L]
    val_c <- mat[seq_c, , drop = FALSE]
    ans_mat[, (col_c - 1L) * ncol(mat) + seq(ncol(mat))] <- val_c
  }
  
  # return matrix
  ans_mat
}

# autocorrelation method: first local absolute minimum
delay_autocorrelation <- function(x) {
  ac <- stats::acf(x, plot = FALSE)
  dacf <- diff(abs(ac$acf))
  which(dacf[-1L] > 0 & dacf[-length(dacf)] < 0)[1L]
}
# quarter-period method: maximum spectral density / 4
delay_quarterperiod <- function(x) {
  x <- as.numeric(x)
  spec <- stats::spectrum(x, plot = FALSE)
  nz_freq <- spec$freq > 0
  dom_freq <- spec$freq[nz_freq][which.max(spec$spec[nz_freq])]
  round(1 / dom_freq / 4)
}

resolve_embed_delay <- function(embed_delay, x) {
  if (!is.character(embed_delay)) return(embed_delay)
  choices <- c("autocorrelation", "quarterperiod")
  if (length(embed_delay) != 1L || !(embed_delay %in% choices)) {
    stop("`embed_delay` must be a positive integer or one of: ",
         paste(sprintf("\"%s\"", choices), collapse = ", "), ".",
         call. = FALSE)
  }
  delay_fun <- switch(
    embed_delay,
    autocorrelation = delay_autocorrelation,
    quarterperiod = delay_quarterperiod
  )
  if (is.matrix(x)) {
    delays <- vapply(seq_len(ncol(x)), function(j) delay_fun(x[, j]), 0.)
    embed_delay <- as.integer(round(stats::median(delays, na.rm = TRUE)))
  } else {
    embed_delay <- as.integer(round(delay_fun(as.numeric(x))))
  }
  if (length(embed_delay) != 1L ||
      is.na(embed_delay) ||
      !is.finite(embed_delay) ||
      embed_delay < 1L) {
    stop("Could not select a valid `embed_delay`; choose a positive integer.",
         call. = FALSE)
  }
  embed_delay
}

# convert a list of 2-column matrices to a 3-column data frame
ripser_ans_to_df <- function(x) {
  w <- which(vapply(x, nrow, 0L) > 0L)
  if (length(w) == 0L) {
    return(data.frame(
      dimension = integer(0),
      birth = double(0),
      death = double(0)
    ))
  }
  x <- mapply(cbind, as.list((seq_along(x) - 1L)[w]), x[w], SIMPLIFY = FALSE)
  x <- lapply(x, as.data.frame)
  x <- do.call(rbind, x)
  names(x) <- c("dimension", "birth", "death")
  x
}
