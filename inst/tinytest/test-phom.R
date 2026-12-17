# basic S3 class functionality
df <- data.frame(dimension = c(0, 0, 1, 1, 1, 2),
                 birth = 0, death = 1)
df_phom <- as.PHom(df)

expect_true(is.PHom(df_phom))
expect_false(is.PHom(df))
expect_equal(df, as.data.frame(df_phom))

# PHom() constructor: default and explicit columns
phom_default <- PHom(data.frame(
  dimension = c(0, 1),
  birth = c(0, 1),
  death = c(2, 3)
))
expect_true(inherits(phom_default, "PHom"))
expect_true(inherits(phom_default, "data.frame"))
expect_equal(class(phom_default$dimension), "integer")
expect_equal(class(phom_default$birth), "numeric")
expect_equal(class(phom_default$death), "numeric")

named <- data.frame(dim = c(0L, 1L), b = c(0.1, 0.2), d = c(0.3, 0.4))
phom_named <- PHom(named, dim_col = "dim", birth_col = "b", death_col = "d")
expect_true(is.PHom(phom_named))
expect_equal(phom_named$dimension, c(0L, 1L))
expect_equal(phom_named$birth, c(0.1, 0.2))
expect_equal(phom_named$death, c(0.3, 0.4))

phom_idx <- PHom(named, dim_col = 1, birth_col = 2, death_col = 3)
expect_equivalent(phom_idx, phom_named)

mat <- cbind(
  dimension = c(0, 1),
  birth = c(0, 1),
  death = c(2, 3)
)
expect_true(is.PHom(PHom(mat)))

# valid_colval()/constructor errors
expect_error(PHom(df, dim_col = 99), "dim_col")
expect_error(PHom(df, birth_col = "nope"), "birth_col")
expect_error(PHom(df, death_col = list(1)), "death_col")

# is.PHom()/validate_PHom false branches
not_phom <- data.frame(dimension = 0L, birth = 0, death = 1)
expect_false(is.PHom(not_phom))

dbl_dim <- as.PHom(df)
dbl_dim$dimension <- as.numeric(dbl_dim$dimension)
class(dbl_dim) <- c("PHom", "data.frame")
expect_false(is.PHom(dbl_dim))

chr_birth <- as.PHom(df)
chr_birth$birth <- as.character(chr_birth$birth)
class(chr_birth) <- c("PHom", "data.frame")
expect_false(is.PHom(chr_birth))

chr_death <- as.PHom(df)
chr_death$death <- as.character(chr_death$death)
class(chr_death) <- c("PHom", "data.frame")
expect_false(is.PHom(chr_death))

# as.PHom() works on matrix and preserves values
mat_phom <- as.PHom(mat)
expect_true(is.PHom(mat_phom))
expect_equal(as.data.frame(mat_phom)$birth, c(0, 1))
expect_equal(as.data.frame(mat_phom)$death, c(2, 3))

# as.PHom() currently ignores column args
df_rev <- data.frame(death = c(2, 3), birth = c(0, 1), dimension = c(0, 1))
phom_rev <- as.PHom(df_rev, dim_col = 3, birth_col = 2, death_col = 1)
expect_equal(phom_rev$dimension, c(0L, 1L))
expect_equal(phom_rev$death, c(2, 3))

# print.PHom() returns PHom invisibly and prints summary
x <- cbind(x = runif(n = 24L), y = runif(n = 24L))
x_vr <- vietoris_rips(x, max_dim = 2L)
expect_stdout(out <- print(x_vr), "PHom object")
expect_equal(class(x_vr), class(out))
expect_equal(x_vr, out)

# print.PHom() empty case (no radius/Inf warning branch)
empty_phom <- PHom(data.frame(
  dimension = integer(),
  birth = double(),
  death = double()
))
expect_stdout(out_empty <- print(empty_phom), "PHom object")
expect_equal(empty_phom, out_empty)

# print.PHom() censored case
censored <- PHom(data.frame(
  dimension = c(0L, 0L),
  birth = c(0, 0),
  death = c(1, NA)
))
expect_stdout(print(censored), "censored")

# head.PHom() and tail.PHom() return plain data frames
h <- head(df_phom, n = 2)
t <- tail(df_phom, n = 2)
expect_equal(class(h), "data.frame")
expect_equal(class(t), "data.frame")
expect_equal(nrow(h), 2)
expect_equal(nrow(t), 2)
expect_equal(h, head(as.data.frame(df_phom), n = 2))
expect_equal(t, tail(as.data.frame(df_phom), n = 2))
