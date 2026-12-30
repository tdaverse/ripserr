# fixture path helper
cubical_fixture <- function(name) {
  p <- system.file("tinytest", name, package = "ripserr")
  if (!nzchar(p)) {
    p <- file.path("inst", "tinytest", name)
    if (!file.exists(p)) p <- file.path("..", "..", "inst", "tinytest", name)
  }
  if (!file.exists(p)) stop("Fixture not found: ", name)
  p
}

# basic 2-dim cubical works
INPUT_SIZE <- 10
DIM <- 2
set.seed(42)
test_data <- rnorm(INPUT_SIZE ^ DIM)
dim(test_data) <- rep(INPUT_SIZE, DIM)

cub_comp <- cubical(test_data)
expect_equal(ncol(cub_comp), 3)
expect_true(nrow(cub_comp) > 0)
counts <- as.numeric(table(cub_comp$dimension))
expect_true(counts[1] > 0)
expect_true(counts[2] > 0)
expect_equal(0, sum(cub_comp$birth > cub_comp$death))

# basic 3-dim cubical works
set.seed(42)
test_data <- rnorm(10 ^ 3)
dim(test_data) <- rep(10, 3)
cub_comp <- cubical(test_data)
expect_equal(ncol(cub_comp), 3)
expect_true(nrow(cub_comp) > 0)
counts <- as.numeric(base::table(cub_comp[, 1]))
expect_true(counts[1] > 0)
expect_true(counts[2] > 0)
expect_true(counts[3] > 0)
expect_equal(0, sum(cub_comp[, 2] > cub_comp[, 3]))

# basic 4-dim cubical works
set.seed(42)
tester <- rnorm(5 ^ 4)
dim(tester) <- rep(5, 4)
cub_comp <- cubical(tester)
expect_equal(ncol(cub_comp), 3)
expect_true(nrow(cub_comp) > 0)
counts <- as.numeric(base::table(cub_comp[, 1]))
expect_true(counts[1] > 0)
expect_true(counts[2] > 0)
expect_true(counts[3] > 0)
expect_true(counts[4] > 0)
expect_equal(0, sum(cub_comp[, 2] > cub_comp[, 3]))

# 2/3/4-dim fixture-validated calculations
THRESH <- .Machine$double.xmax
for (dimn in c(2, 3, 4)) {
  input_data <- readRDS(cubical_fixture(paste0("input-", dimn, "dim.rds")))
  output_data <- readRDS(cubical_fixture(paste0("output-", dimn, "dim.rds")))
  test_output <- cubical(input_data, threshold = THRESH)

  output_data <- subset(output_data, death < THRESH)
  test_output <- subset(test_output, death < THRESH)

  expect_equal(0, sum(is.na(output_data)))
  expect_equal(0, sum(is.na(test_output)))

  if (dimn == 3) {
    expect_equal(nrow(test_output), nrow(output_data))
    expect_equal(mean(test_output$birth), mean(output_data$birth))
    expect_equal(mean(test_output$death), mean(output_data$death))
  } else {
    expect_equal(nrow(test_output), nrow(output_data), tolerance = 5)
    expect_equal(
      mean(test_output$birth), mean(output_data$birth),
      tolerance = 0.025
    )
    expect_equal(
      mean(test_output$death), mean(output_data$death),
      tolerance = 0.025
    )
  }
}

# errors are detected appropriately by cubical
test_data <- rnorm(10 ^ 2)
dim(test_data) <- rep(10, 2)

expect_error(cubical(test_data, threshold = "9999"))
expect_error(cubical(list(test_data)))
expect_error(cubical(as.character(test_data)))
expect_warning(cubical(test_data, method = "cp"))

if (at_home()) {
  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))

  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))

  test_data_small <- numeric()
  dim(test_data_small) <- c(0, 0)
  expect_error(cubical(test_data_small))
}

# `construction` selects vertex vs top-dimension construction
checkerboard <- matrix(c(0, 1, 1, 0), nrow = 2, ncol = 2)
res_t <- cubical(checkerboard, construction = "top")
res_v <- cubical(checkerboard, construction = "vertex")
expect_true(!identical(res_t, res_v))
expect_error(cubical(checkerboard, construction = "edge"))

# `max_dim`, `top_dim`, `embedded` behave as documented
set.seed(42)
test_data_2d <- rnorm(10 ^ 2)
dim(test_data_2d) <- rep(10, 2)

res_h0 <- cubical(test_data_2d, max_dim = 0L)
expect_true(all(res_h0$dimension == 0L))
expect_true(nrow(res_h0) > 0)

expect_silent(cubical(test_data_2d, max_dim = 100L))

res_top <- cubical(test_data_2d, top_dim = TRUE)
if (nrow(res_top) > 0) expect_true(all(res_top$dimension == 1L))

res_emb_true <- cubical(test_data_2d, embedded = TRUE)
res_emb_false <- cubical(test_data_2d, embedded = FALSE)
expect_true(!identical(res_emb_true, res_emb_false))

expect_warning(cubical(test_data_2d, max_dim = 1L, top_dim = TRUE))

expect_error(cubical(test_data_2d, max_dim = -1L))
expect_error(cubical(test_data_2d, max_dim = 2.5))
expect_error(cubical(test_data_2d, top_dim = "yes"))
expect_error(cubical(test_data_2d, embedded = "yes"))

set.seed(42)
test_data_3d <- rnorm(6 ^ 3)
dim(test_data_3d) <- rep(6, 3)
res_top3 <- cubical(test_data_3d, top_dim = TRUE)
if (nrow(res_top3) > 0) expect_true(all(res_top3$dimension == 2L))

# axis length exceeds `CUBE_MAX_AXIS` limits
data <- rnorm(5 * 8 * 40000)
dim(data) <- c(5, 8, 40000)
expect_error(cubical(data), pattern = "exceeds the maximum 32760")

# `CUBE_MAX_AXIS` limit tracks the planar fast path
data_2d <- rnorm(2 * 40000)
dim(data_2d) <- c(40000, 2)
expect_silent(cubical(data_2d))
expect_silent(cubical(data_2d, construction = "T"))
expect_error(cubical(data_2d, top_dim = TRUE),
             pattern = "exceeds the maximum 32760")

data_1d <- rnorm(40000)
expect_silent(cubical(data_1d, top_dim = TRUE))

# `dataset` is deprecated (but still works)
set.seed(42)
test_data <- rnorm(10 ^ 2)
dim(test_data) <- rep(10, 2)
warned <- NULL
expect_warning(warned <- cubical(dataset = test_data), "dataset")
expect_equivalent(warned, cubical(test_data))

# call is retained across generic methods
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

# cubical handles infinite input values (gridDiag cases)
peak <- rbind(c(0, 0, 0), c(0, Inf, 0), c(0, 0, 0))
trench <- rbind(c(0, 0, 0), c(0, -Inf, 0), c(0, 0, 0))
both <- rbind(c(0, 0, 0, 0), c(0, Inf, -Inf, 0), c(0, 0, 0, 0))

expect_equivalent(
  as.data.frame(cubical(peak)),
  data.frame(dimension = c(0L, 1L), birth = c(0, 0), death = c(Inf, Inf))
)
expect_equivalent(
  as.data.frame(cubical(trench)),
  data.frame(dimension = 0L, birth = -Inf, death = Inf)
)
expect_equivalent(
  as.data.frame(cubical(both)),
  data.frame(dimension = c(0L, 1L), birth = c(-Inf, 0), death = c(Inf, Inf))
)
expect_equivalent(
  as.data.frame(cubical(peak, level_set = "superlevel")),
  data.frame(dimension = 0L, birth = Inf, death = -Inf)
)
expect_equivalent(
  as.data.frame(cubical(trench, level_set = "superlevel")),
  data.frame(
    dimension = c(0L, 1L), birth = c(0, 0),
    death = c(-Inf, -Inf)
  )
)
expect_equivalent(
  as.data.frame(cubical(both, level_set = "superlevel")),
  data.frame(
    dimension = c(0L, 1L), birth = c(Inf, 0),
    death = c(-Inf, -Inf)
  )
)

# `level_set` selects sublevel vs superlevel filtration
set.seed(42)
test_data_ls <- rnorm(5 ^ 2)
dim(test_data_ls) <- rep(5, 2)
sub_res <- cubical(test_data_ls, level_set = "sublevel")
sup_res <- cubical(test_data_ls, level_set = "superlevel")
man_sup_res <- cubical(-test_data_ls)
man_sup_res$birth <- -man_sup_res$birth
man_sup_res$death <- -man_sup_res$death
expect_equivalent(sup_res, man_sup_res)

# `cubical.ts()` agrees with numeric method
data(AirPassengers, package = "datasets")
expect_equivalent(
  cubical(AirPassengers),
  cubical(unclass(AirPassengers))
)
