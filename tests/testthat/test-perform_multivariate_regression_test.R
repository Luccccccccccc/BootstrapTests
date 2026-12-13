test_that("residual bootstrap reconstructs the sampled response rows", {
  X <- cbind(c(-2, -1, 0, 1, 2), c(0, 1, -1, 2, 1))
  Y <- matrix(c(8, 11, 9, 14, 12), ncol = 1L)
  a_hat <- 10
  b_hat <- matrix(c(1, 2), ncol = 1L)
  epsilon_hat <- Y - (a_hat + X %*% b_hat)

  set.seed(42)
  rows <- sample.int(nrow(X), size = nrow(X), replace = TRUE)

  set.seed(42)
  result <- generate_multivariate_bootstrap_data(
    X, Y, a_hat, b_hat, epsilon_hat, resampling_type = "res_bs"
  )

  expect_equal(result$X_st, X[rows, , drop = FALSE])
  expect_equal(result$Y_st, Y[rows, , drop = FALSE])
})

test_that("multivariate bootstrap resamples whole rows for indep and NP", {
  X <- cbind(1:10, 11:20)
  Y <- cbind(21:30, 31:40, 41:50)
  n <- nrow(X)

  set.seed(42)
  rows_X <- sample.int(n, replace = TRUE)
  rows_Y <- sample.int(n, replace = TRUE)

  set.seed(42)
  indep <- generate_multivariate_bootstrap_data(X, Y, resampling_type = "indep")
  expect_named(indep, c("X_st", "Y_st"))
  expect_identical(indep$X_st, X[rows_X, , drop = FALSE])
  expect_identical(indep$Y_st, Y[rows_Y, , drop = FALSE])

  set.seed(42)
  NP <- generate_multivariate_bootstrap_data(X, Y, resampling_type = "NP")
  expect_named(NP, c("X_st", "Y_st"))
  expect_identical(NP$X_st, X[rows_X, , drop = FALSE])
  expect_identical(NP$Y_st, Y[rows_X, , drop = FALSE])
})

