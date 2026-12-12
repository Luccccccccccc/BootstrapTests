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
