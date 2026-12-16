context("vietoris_rips")

test_that("basic vietoris-rips works", {
  # setup vals (including reproducibility)
  set.seed(42)
  
  dim_range <- seq(2, 4)
  
  # check dimensions 2 through 4
  for (curr_dim in dim_range) {
    curr_data <- runif(50 * curr_dim)
    dim(curr_data) <- c(50, curr_dim)
    
    curr_vr <- vietoris_rips(curr_data, max_dim = curr_dim - 1)
    
    # check df dimensions
    expect_true(nrow(curr_vr) > 0)
    expect_equal(3, ncol(curr_vr))
    
    # make sure there's at least 1 feature from each dimension
    expected <- 0:(curr_dim - 1)
    actual <- sort(unique(curr_vr$dimension))
    expect_equal(expected, actual)
  }
  
})

test_that("degree-0 vietoris-rips agrees with single-linkage", {
  euro_n <- attr(eurodist, "Size")
  euro_sl <- hclust(eurodist, method = "single")
  
  # no (i.e. infinite) threshold
  euro_vr <- vietoris_rips(eurodist, max_dim = 0)
  expect_equal(euro_vr$birth, rep(0, euro_n))
  expect_equal(euro_vr$death, c(euro_sl$height, Inf))
  
  # finite threshold
  euro_vr <- vietoris_rips(eurodist, max_dim = 0, threshold = 600)
  expect_equal(euro_vr$birth, rep(0, euro_n))
  expect_equal(
    euro_vr$death[which(euro_sl$height < 600)],
    euro_sl$height[euro_sl$height < 600]
  )
  expect_equal(
    length(which(is.na(euro_vr$death))),
    length(which(euro_sl$height >= 600))
  )
  expect_equal(length(which(is.infinite(euro_vr$death))), 1L)
  
  # minimum ratio
  euro_loops <- subset(vietoris_rips(eurodist, ratio = 1.), dimension == 1)
  euro_loops_cut <- subset(vietoris_rips(eurodist, ratio = 1.2), dimension == 1)
  expect_equal(nrow(euro_loops), 3L)
  expect_equal(nrow(euro_loops_cut), 1L)
  expect_error(vietoris_rips(eurodist, ratio = Inf))
})

# generate dataset (set seed for reproducibility, altho new one would be fine)
set.seed(42)
angles <- runif(25, min = 0, max = 2 * pi)
circle_mat <- cbind(cos(angles), sin(angles))
circle_df <- as.data.frame(circle_mat)
circle_dist <- dist(circle_mat)

test_that("consistency across generic methods for tidy data", {
  # calculate persistent homology for each class
  mat_phom <- vietoris_rips(circle_mat)
  df_phom <- vietoris_rips(circle_df)
  dist_phom <- vietoris_rips(circle_dist)
  
  # compare persistent homology across classes
  expect_equal(mat_phom, df_phom, check.attributes = FALSE)
  expect_equal(mat_phom, dist_phom, check.attributes = FALSE)
})

test_that("call is retained across generic methods", {
  set.seed(42)
  call_num <- runif(50)
  call_ts <- ts(call_num)
  mat_call <- vietoris_rips(circle_mat, max_dim = 0L)
  df_call <- vietoris_rips(circle_df, max_dim = 0L)
  dist_call <- vietoris_rips(circle_dist, max_dim = 0L)
  num_call <- vietoris_rips(call_num, embed_dim = 2L)
  ts_call <- vietoris_rips(call_ts, embed_dim = 2L)
  expect_equal(attr(mat_call, "call"),
               quote(vietoris_rips(x = circle_mat, max_dim = 0L)))
  expect_equal(attr(df_call, "call"),
               quote(vietoris_rips(x = circle_df, max_dim = 0L)))
  expect_equal(attr(dist_call, "call"),
               quote(vietoris_rips(x = circle_dist, max_dim = 0L)))
  expect_equal(attr(num_call, "call"),
               quote(vietoris_rips(x = call_num, embed_dim = 2L)))
  expect_equal(attr(ts_call, "call"),
               quote(vietoris_rips(x = call_ts, embed_dim = 2L)))
})

test_that("`dataset` is deprecated (but still works)", {
  mat_warned <- NULL
  dist_warned <- NULL
  expect_warning(mat_warned <- vietoris_rips(dataset = circle_mat), "dataset")
  expect_warning(dist_warned <- vietoris_rips(dataset = circle_dist), "dataset")
  expect_equal(mat_warned, vietoris_rips(circle_mat),
               check.attributes = FALSE)
  expect_equal(dist_warned, vietoris_rips(circle_dist),
               check.attributes = FALSE)
})

# BRACE: Merge note for `coefficients`: update its new test-vr-modulus.R from `p
# =` to `modulus =`; replace its `p` validation tests with the new "p now
# errors" test.
test_that("`p` errors and `modulus` replaces it", {
  expect_error(vietoris_rips(circle_mat, p = 5L), "modulus")
  expect_silent(vietoris_rips(circle_mat, modulus = 5L))
})

test_that("consistency across generic methods for time series", {
  # generate dataset (set seed for reproducibility, altho new one would be fine)
  set.seed(42)
  val_num <- runif(50, min = 0, max = 1)
  val_ts <- ts(val_num)
  
  # calculate persistent homology
  num_phom <- vietoris_rips(val_num)
  ts_phom <- vietoris_rips(val_ts)
  
  # compare persistent homology across classes
  expect_equal(num_phom, ts_phom, check.attributes = FALSE)
})

test_that("character `embed_delay` methods are handled", {
  expect_equal(
    vietoris_rips(ldeaths, embed_dim = 12, embed_delay = "autocorrelation"),
    vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L),
    check.attributes = FALSE
  )
  expect_equal(
    vietoris_rips(ldeaths, embed_dim = 12, embed_delay = "quarterperiod"),
    vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L),
    check.attributes = FALSE
  )
})

test_that("deprecated time-series argument names still work", {
  old <- NULL
  expect_warning(
    old <- vietoris_rips(ldeaths, data_dim = 12, dim_lag = 3L, sample_lag = 1L),
    "deprecated"
  )
  expect_equal(
    old,
    vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L, stride = 1L),
    check.attributes = FALSE
  )
})

test_that("sub-float, sup-double differences are detected", {
  # equilateral triangle
  a <- rbind(
    c(0,0),
    c(sqrt(3)/2,.5),
    c(sqrt(3)/2,-.5)
  )
  
  # unrounded distances
  d <- dist(a)
  # persistent homology does not detect rounding (at double-ish tolerance)
  p <- vietoris_rips(d)
  expect_true(max(abs(p$death[1:2] - 1)) < 1e-14)
  
  # distances rounded to precision between float and double
  d <- dist(round(a, digits = 13L))
  # persistent homology detects rounding (fails when Ripser uses floats)
  p <- vietoris_rips(d)
  expect_false(max(abs(p$death[1:2] - 1)) < 1e-14)
})
