context("cubical error-checks")

# make sure error checking is in place
# appropriately increases code coverage
test_that("errors are detected appropriately by cubical", {
  test_data <- rnorm(10 ^ 2)
  dim(test_data) <- rep(10, 2)
  
  # non-numeric threshold
  expect_error(cubical(test_data, threshold = "9999"))
  
  # dataset of type list
  expect_error(cubical(list(test_data)))
  
  # non-numeric matrix dataset
  expect_error(cubical(as.character(test_data)))
  
  # `method` is deprecated and ignored, no error
  expect_warning(cubical(test_data, method = "cp"))
  
  skip_on_cran()
  
  # too small dataset (2-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
  
  # too small dataset (3-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
  
  # too small dataset (4-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
})

test_that("`construction` selects V- vs T-construction", {
  # 2-by-2 checkerboard of 0s and 1s (column-major / Fortran order)
  checkerboard <- matrix(c(0, 1, 1, 0), nrow = 2, ncol = 2)
  
  # case-insensitive `"t"` works; V and T constructions can differ
  res_t <- cubical(checkerboard, construction = "t")
  res_v <- cubical(checkerboard, construction = "V")
  expect_true(!identical(res_t, res_v))
  
  # invalid construction value errors
  expect_error(cubical(checkerboard, construction = "X"))
})

test_that("`max_dim`, `top_dim`, `embedded` behave as documented", {
  set.seed(42)
  test_data_2d <- rnorm(10 ^ 2)
  dim(test_data_2d) <- rep(10, 2)
  
  # max_dim = 0 returns only H0 features
  res_h0 <- cubical(test_data_2d, max_dim = 0L)
  expect_true(all(res_h0$dimension == 0L))
  expect_true(nrow(res_h0) > 0)
  
  # max_dim larger than array dimension - 1 is well-defined (no error)
  expect_silent(cubical(test_data_2d, max_dim = 100L))
  
  # top_dim = TRUE returns only top dimension (dim 1 for 2D)
  res_top <- cubical(test_data_2d, top_dim = TRUE)
  if (nrow(res_top) > 0)
    expect_true(all(res_top$dimension == 1L))
  
  # embedded can differ from non-embedded
  res_emb_true <- cubical(test_data_2d, embedded = TRUE)
  res_emb_false <- cubical(test_data_2d, embedded = FALSE)
  expect_true(!identical(res_emb_true, res_emb_false))
  
  # both max_dim and top_dim supplied -> warning
  expect_warning(cubical(test_data_2d, max_dim = 1L, top_dim = TRUE))
  
  # error cases
  expect_error(cubical(test_data_2d, max_dim = -1L))
  expect_error(cubical(test_data_2d, max_dim = 2.5))
  expect_error(cubical(test_data_2d, top_dim = "yes"))
  expect_error(cubical(test_data_2d, embedded = "yes"))
  
  # 3-dim: top_dim returns only dim 2 features
  set.seed(42)
  test_data_3d <- rnorm(6 ^ 3)
  dim(test_data_3d) <- rep(6, 3)
  res_top3 <- cubical(test_data_3d, top_dim = TRUE)
  if (nrow(res_top3) > 0)
    expect_true(all(res_top3$dimension == 2L))
})

test_that("axis length exceeds `CUBE_MAX_AXIS` limits", {
  data <- rnorm(5 * 8 * 40000)           # values
  dim(data) <- c(5, 8, 40000)            # shape: 5 x 8 x 40000
  expect_error(cubical(data), regexp = "exceeds the maximum 32760")
})

test_that("`CUBE_MAX_AXIS` limit tracks the planar fast path", {
  data_2d <- rnorm(2 * 40000)
  dim(data_2d) <- c(40000, 2)
  expect_silent(cubical(data_2d))
  expect_silent(cubical(data_2d, construction = "T"))
  expect_error(cubical(data_2d, top_dim = TRUE),
               regexp = "exceeds the maximum 32760")
  
  data_1d <- rnorm(40000)
  expect_silent(cubical(data_1d, top_dim = TRUE))
})

test_that("`dataset` is deprecated (but still works)", {
  set.seed(42)
  test_data <- rnorm(10 ^ 2)
  dim(test_data) <- rep(10, 2)
  
  warned <- NULL
  expect_warning(warned <- cubical(dataset = test_data), "dataset")
  expect_equal(warned, cubical(test_data), check.attributes = FALSE)
})

test_that("call is retained across generic methods", {
  set.seed(42)
  test_data <- rnorm(10 ^ 2)
  dim(test_data) <- rep(10, 2)
  arr_call <- cubical(test_data, max_dim = 1L)
  mat_call <- cubical(as.matrix(test_data), max_dim = 1L)
  num_call <- cubical(as.numeric(test_data), max_dim = 1L)
  ts_call <- cubical(ts(as.numeric(test_data)), max_dim = 1L)
  expect_equal(attr(arr_call, "call"),
               quote(cubical(x = test_data, max_dim = 1L)))
  expect_equal(attr(mat_call, "call"),
               quote(cubical(x = as.matrix(test_data), max_dim = 1L)))
  expect_equal(attr(num_call, "call"),
               quote(cubical(x = as.numeric(test_data), max_dim = 1L)))
  expect_equal(attr(ts_call, "call"),
               quote(cubical(x = ts(as.numeric(test_data)), max_dim = 1L)))
})
