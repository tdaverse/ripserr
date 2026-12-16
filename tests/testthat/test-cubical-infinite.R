test_that("cubical handles infinite input values (gridDiag cases)", {
  peak <- rbind(c(0, 0, 0), c(0, Inf, 0), c(0, 0, 0))
  trench <- rbind(c(0, 0, 0), c(0, -Inf, 0), c(0, 0, 0))
  both <- rbind(c(0, 0, 0, 0), c(0, Inf, -Inf, 0), c(0, 0, 0, 0))

  expect_equal(
    as.data.frame(cubical(peak)),
    data.frame(dimension = c(0L, 1L), birth = c(0, 0), death = c(Inf, Inf)),
    check.attributes = FALSE
  )
  expect_equal(
    as.data.frame(cubical(trench)),
    data.frame(dimension = 0L, birth = -Inf, death = Inf),
    check.attributes = FALSE
  )
  expect_equal(
    as.data.frame(cubical(both)),
    data.frame(dimension = c(0L, 1L), birth = c(-Inf, 0), death = c(Inf, Inf)),
    check.attributes = FALSE
  )
  expect_equal(
    as.data.frame(cubical(peak, sublevel = FALSE)),
    data.frame(dimension = 0L, birth = Inf, death = -Inf),
    check.attributes = FALSE
  )
  expect_equal(
    as.data.frame(cubical(trench, sublevel = FALSE)),
    data.frame(dimension = c(0L, 1L), birth = c(0, 0), death = c(-Inf, -Inf)),
    check.attributes = FALSE
  )
  expect_equal(
    as.data.frame(cubical(both, sublevel = FALSE)),
    data.frame(dimension = c(0L, 1L), birth = c(Inf, 0), death = c(-Inf, -Inf)),
    check.attributes = FALSE
  )
})
