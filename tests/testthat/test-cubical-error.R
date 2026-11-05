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
  
  # too large dataset (2-dim)
  test_data_large <- rnorm(1500 ^ 2)
  dim(test_data_large) <- rep(1500, 2)
  expect_error(cubical(test_data_large))
  
  # too small dataset (2-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
  
  # too large dataset (3-dim)
  test_data_large <- rnorm(515 * 10 * 10)
  dim(test_data_large) <- c(515, 10, 10)
  expect_error(cubical(test_data_large))
  
  # too small dataset (3-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
  
  # too large dataset (4-dim)
  test_data_large <- rnorm(75 * 10 * 10 * 10)
  dim(test_data_large) <- c(75, 10, 10, 10)
  expect_error(cubical(test_data_large))
  
  # too small dataset (4-dim)
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
})

test_that("`filtration` selects V- vs T-construction", {
  # 2-by-2 checkerboard of 0s and 1s (column-major / Fortran order)
  checkerboard <- matrix(c(0, 1, 1, 0), nrow = 2, ncol = 2)
  
  # case-insensitive `"t"` works; V and T constructions can differ
  res_t <- cubical(checkerboard, filtration = "t")
  res_v <- cubical(checkerboard, filtration = "V")
  expect_true(!identical(res_t, res_v))
  
  # invalid construction value errors
  expect_error(cubical(checkerboard, filtration = "X"))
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
