test_that("`cubical.ts()` agrees with numeric method", {
  data(AirPassengers, package = "datasets")
  expect_equal(
    cubical(AirPassengers),
    cubical(unclass(AirPassengers)),
    check.attributes = FALSE
  )
})
