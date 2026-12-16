context("vietoris_rips modulus")

data(projective_plane)

test_that("coefficient field changes projective-plane homology", {
  z2 <- vietoris_rips(
    projective_plane, max_dim = 2L, threshold = 2.5, modulus = 2L
  )
  z3 <- vietoris_rips(
    projective_plane, max_dim = 2L, threshold = 2.5, modulus = 3L
  )

  # results differ by modulus
  expect_false(identical(z2, z3))

  # no-USE_COEFFICIENTS build: H1 and H2 contain [1,2)
  z2_h1 <- z2[z2$dimension == 1L, ]
  z2_h2 <- z2[z2$dimension == 2L, ]
  expect_true(all(abs(z2_h1$birth - 1) < 1e-8))
  expect_true(all(abs(z2_h1$death - 2) < 1e-8))
  expect_true(all(abs(z2_h2$birth - 1) < 1e-8))
  expect_true(all(abs(z2_h2$death - 2) < 1e-8))

  # USE_COEFFICIENTS build, modulus=3: H1 and H2 are empty
  expect_equal(nrow(z3[z3$dimension == 1L, ]), 0L)
  expect_equal(nrow(z3[z3$dimension == 2L, ]), 0L)

  # default modulus=2 preserves behavior
  expect_equal(
    vietoris_rips(projective_plane, max_dim = 2L, threshold = 2.5),
    z2,
    check.attributes = FALSE
  )
})

test_that("bindings agree at modulus = 2", {
  z2 <- vietoris_rips(
    projective_plane, max_dim = 2L, threshold = 2.5, modulus = 2L
  )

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
})

test_that("modulus is checked", {
  # validation (C++ level)
  expect_error(vietoris_rips(projective_plane, modulus = 4L), "prime")
  # validation (R level)
  expect_error(vietoris_rips(projective_plane, modulus = 0), "positive")
  expect_error(vietoris_rips(projective_plane, modulus = -1), "positive")
  expect_error(vietoris_rips(projective_plane, modulus = 1.5), "integer")
  expect_error(vietoris_rips(projective_plane, modulus = NA))
})
