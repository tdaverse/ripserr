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

test_that("errors are detected appropriately by cubicalripser_compute", {
  # dims length 0 or > 4
  expect_error(cubicalripser_compute(numeric(), integer()))
  expect_error(cubicalripser_compute(rnorm(16), rep(2L, 5)))
  
  # non-positive dims
  expect_error(cubicalripser_compute(rnorm(4), c(0, 2L)))
  
  # data length != prod(dims)
  expect_error(cubicalripser_compute(rnorm(5), c(2L, 2L)))
  
  # NA or NaN threshold
  expect_error(cubicalripser_compute(rnorm(4), c(2L, 2L), threshold = NA_real_))
  expect_error(cubicalripser_compute(rnorm(4), c(2L, 2L), threshold = NaN))
})
