# basic vietoris-rips works
set.seed(42)
dim_range <- seq(2, 4)
for (curr_dim in dim_range) {
  curr_data <- runif(50 * curr_dim)
  dim(curr_data) <- c(50, curr_dim)

  curr_vr <- vietoris_rips(curr_data, max_dim = curr_dim - 1)

  expect_true(nrow(curr_vr) > 0)
  expect_equal(3, ncol(curr_vr))

  expected <- 0:(curr_dim - 1)
  actual <- sort(unique(curr_vr$dimension))
  expect_equal(expected, actual)
}

# degree-0 vietoris-rips agrees with single-linkage
euro_n <- attr(eurodist, "Size")
euro_sl <- hclust(eurodist, method = "single")

euro_vr <- vietoris_rips(eurodist, max_dim = 0)
expect_equal(euro_vr$birth, rep(0, euro_n))
expect_equal(euro_vr$death, c(euro_sl$height, Inf))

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

euro_loops <- subset(vietoris_rips(eurodist, min_ratio = 1.), dimension == 1)
euro_loops_cut <-
  subset(vietoris_rips(eurodist, min_ratio = 1.2), dimension == 1)
expect_equal(nrow(euro_loops), 3L)
expect_equal(nrow(euro_loops_cut), 1L)
expect_error(vietoris_rips(eurodist, min_ratio = Inf))

# consistency across generic methods for tidy data
set.seed(42)
angles <- runif(25, min = 0, max = 2 * pi)
circle_mat <- cbind(cos(angles), sin(angles))
circle_df <- as.data.frame(circle_mat)
circle_dist <- dist(circle_mat)

mat_phom <- vietoris_rips(circle_mat)
df_phom <- vietoris_rips(circle_df)
dist_phom <- vietoris_rips(circle_dist)

expect_equivalent(mat_phom, df_phom)
expect_equivalent(mat_phom, dist_phom)

# call is retained across generic methods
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

# `dataset` is deprecated (but still works)
mat_warned <- NULL
dist_warned <- NULL
expect_warning(mat_warned <- vietoris_rips(dataset = circle_mat), "dataset")
expect_warning(dist_warned <- vietoris_rips(dataset = circle_dist), "dataset")
expect_equivalent(mat_warned, vietoris_rips(circle_mat))
expect_equivalent(dist_warned, vietoris_rips(circle_dist))

# `p` errors and `modulus` replaces it
expect_error(vietoris_rips(circle_mat, p = 5L), "modulus")
expect_silent(vietoris_rips(circle_mat, modulus = 5L))

# coefficient field changes projective-plane homology
data(projective_plane)

z2 <- vietoris_rips(
  projective_plane, max_dim = 2L, threshold = 2.5, modulus = 2L
)
z3 <- vietoris_rips(
  projective_plane, max_dim = 2L, threshold = 2.5, modulus = 3L
)

# results differ by modulus
expect_false(identical(z2, z3))

# modulus=2: H1 and H2 contain [1,2)
z2_h1 <- z2[z2$dimension == 1L, ]
z2_h2 <- z2[z2$dimension == 2L, ]
expect_true(all(abs(z2_h1$birth - 1) < 1e-8))
expect_true(all(abs(z2_h1$death - 2) < 1e-8))
expect_true(all(abs(z2_h2$birth - 1) < 1e-8))
expect_true(all(abs(z2_h2$death - 2) < 1e-8))

# modulus=3: H1 and H2 are empty
expect_equal(nrow(z3[z3$dimension == 1L, ]), 0L)
expect_equal(nrow(z3[z3$dimension == 2L, ]), 0L)

# default modulus=2 preserves behavior
expect_equivalent(
  vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5),
  z2
)

# bindings agree at modulus = 2
z2_2 <- ripserr:::ripser_cpp_dist_2_binding(
  projective_plane, dim = 2L, thresh = 2.5, ratio = 1., p = 2L
)
z2_p <- ripserr:::ripser_cpp_dist_p_binding(
  projective_plane, dim = 2L, thresh = 2.5, ratio = 1., p = 2L
)
expect_identical(z2_2, z2_p)
expect_equal(
  ripserr:::ripser_ans_to_df(z2_2),
  as.data.frame(unclass(z2))
)

# modulus is checked
expect_error(vietoris_rips(projective_plane, modulus = 4L), "prime")
expect_error(vietoris_rips(projective_plane, modulus = 0), "positive")
expect_error(vietoris_rips(projective_plane, modulus = -1), "positive")
expect_error(vietoris_rips(projective_plane, modulus = 1.5), "integer")
expect_error(vietoris_rips(projective_plane, modulus = NA))

# consistency across generic methods for time series
set.seed(42)
val_num <- runif(50, min = 0, max = 1)
val_ts <- ts(val_num)
num_phom <- vietoris_rips(val_num)
ts_phom <- vietoris_rips(val_ts)
expect_equivalent(num_phom, ts_phom)

# character `embed_delay` methods are handled
expect_equivalent(
  vietoris_rips(ldeaths, embed_dim = 12, embed_delay = "autocorrelation"),
  vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L)
)
expect_equivalent(
  vietoris_rips(ldeaths, embed_dim = 12, embed_delay = "quarterperiod"),
  vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L)
)

# deprecated time-series argument names still work
old <- NULL
expect_warning(
  old <- vietoris_rips(ldeaths, data_dim = 12, dim_lag = 3L, sample_lag = 1L),
  "deprecated"
)
expect_equivalent(
  old,
  vietoris_rips(ldeaths, embed_dim = 12, embed_delay = 3L, stride = 1L)
)

# sub-float, sup-double differences are detected
a <- rbind(
  c(0, 0),
  c(sqrt(3) / 2, .5),
  c(sqrt(3) / 2, -.5)
)

d <- dist(a)
p <- vietoris_rips(d)
expect_true(max(abs(p$death[1:2] - 1)) < 1e-14)

d <- dist(round(a, digits = 13L))
p <- vietoris_rips(d)
expect_false(max(abs(p$death[1:2] - 1)) < 1e-14)
