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

test_that("restricted bootstrap draws satisfy the joint slope restriction", {
  set.seed(11)
  X <- matrix(rnorm(160), ncol = 2L)
  Y <- X %*% matrix(c(1, 2, 3, 4), ncol = 2L) +
    matrix(rnorm(160), ncol = 2L)
  R <- rbind(c(1, 0, 0, 0), c(0, 1, 0, 1))
  q <- c(3, -1)

  fit <- lm.fit(cbind(1, X), Y)
  E <- fit$residuals
  n <- nrow(X)
  set.seed(42)
  rows_X <- sample.int(n, replace = TRUE)
  rows_E <- sample.int(n, replace = TRUE)

  for (method in c("indep", "fixed_design_bs_Hnull", "hybrid_null_bs")) {
    set.seed(42)
    draw <- generate_multivariate_bootstrap_data(X, Y, resampling_type = method,
                                                R = R, q = q)
    expected_X <- if (method == "fixed_design_bs_Hnull") X else X[rows_X, ]
    expected_E <- if (method == "indep") E[rows_E, ] else E[rows_X, ]
    reconstructed <- lm.fit(cbind(1, draw$X_st), draw$Y_st - expected_E)
    expect_equal(draw$X_st, expected_X)
    expect_equal(drop(R %*% as.vector(reconstructed$coefficients[-1L, ])), q)
  }

  set.seed(42)
  draw <- generate_multivariate_bootstrap_data(X, Y, resampling_type = "fixed_design_bs")
  expect_equal(draw$X_st, X)
  expect_equal(draw$Y_st, fit$fitted.values + E[rows_X, ])

  set.seed(42)
  pairs <- generate_multivariate_bootstrap_data(X, Y, resampling_type = "NP")
  set.seed(42)
  residual <- generate_multivariate_bootstrap_data(X, Y, resampling_type = "res_bs")
  expect_equal(residual, pairs)

  set.seed(42)
  result <- perform_multivariate_regression_test(
    X, Y, nBootstrap = 10, bootstrapOptions = "all", R = R, q = q
  )
  expect_setequal(result$type_boot, c("indep", "NP", "res_bs", "fixed_design_bs",
                                      "fixed_design_bs_Hnull", "hybrid_null_bs"))
  expect_true(all(result$theoretically_valid))
  expect_true(all(is.finite(result$pvalues)))
  expect_error(generate_multivariate_bootstrap_data(
    X, Y, resampling_type = "hybrid_null_bs", R = rbind(R[1L, ], R[1L, ]),
    q = c(0, 1)
  ), "inconsistent")
})
