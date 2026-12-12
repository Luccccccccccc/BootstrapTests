generate_bootstrap_data <- function(X, Y, a_hat = NA, b_hat = NA,
                                    epsilon_hat = NA, resampling_type)


{
  X <- as.matrix(X)
  Y <- as.matrix(Y)

  # Checking the validity of the inputs
  if (length(X) != length(Y)){
    stop("X and Y must have the same length. Here the length of X is ",
         length(X), " while the length of Y is ", length(Y))
  }

  # checking that relevant regression model inputs are given for resampling schemes
  if ( (is.na(a_hat) || is.na(b_hat) || (sum(is.na(epsilon_hat))>0) )
       &
       ( resampling_type == "res_bs" || resampling_type == "fixed_design_bs_Hnull"
         || resampling_type == "fixed_design_bs"
         || resampling_type == "hybrid_null_bs" )
  ){
    stop("Resampling scheme", resampling_type," needs a_hat, b_hat,
          epsilon_hat as inputs.")
  }

  # define the sample size
  n = length(X)

  # Bootstrap of Category 1: independence resampling bootstrap
  # Independently resample X* from X and resample Y* from Y. No pairs!
  if (resampling_type == 'indep') {
    # random resampling (X*) from X and (Y*) from (Y)
    permutation_1 = sample.int(n, replace = TRUE)
    X_st = X[permutation_1, ,drop = FALSE]
    permutation_2 = sample.int(n, replace = TRUE)
    Y_st = Y[permutation_2, , drop = FALSE]
  }

  # Bootstrap of Category 2: empirical bootstrap (nonparametric)
  # Resample pairs (X*,Y*) from (X,Y).
  if (resampling_type == 'NP') {
    permutation = sample.int(n, replace = TRUE)
    X_st = X[permutation, ,drop = FALSE]
    Y_st = Y[permutation, ,drop = FALSE]
  }

  # Bootstrap of Category 3: residual bootstrap (should be equal to empirical bs)
  # Resample X*,Y* using the nonparametric bootstrap from pairs (X,epsilon_hat)
  # No use of H0
  if (resampling_type == 'res_bs') {
    permutation = sample.int(n, replace = TRUE)
    X_st = X[permutation, ,drop = FALSE]
    epsilon_st = epsilon_hat[permutation]
    Y_st = a_hat+X_st%*%b_hat+epsilon_st
  }

  # # Bootstrap of Category 4: fixed design residual bootstrap (using H0)
  # # Resample epsilon_1^*,...,epsilon_1^* from \hat{epsilon_hat}_1,..,\hat{epsilon}_n.
  # # Set X_i^*:=X_i for all i=1,...n, i.e. use fixed design and no resampling on the X-values.
  # if (resampling_type == 'fixed_design_bs_Hnull') {
  #   permutation = sample.int(n, replace = TRUE)
  #   epsilon_st = epsilon_hat[permutation]
  #   X_st = X
  #   Y_st = a_hat+epsilon_st
  # }

  # Bootstrap of Category 4: fixed design residual bootstrap (not using H0)
  # Resample epsilon_1^*,...,epsilon_1^* from \hat{epsilon_hat}_1,..,\hat{epsilon}_n.
  # Set X_i^*:=X_i for all i=1,...n, i.e. use fixed design and no resampling on the X-values.
  if (resampling_type == 'fixed_design_bs') {
    permutation = sample.int(n, replace = TRUE)
    epsilon_st = epsilon_hat[permutation]
    X_st = X
    Y_st = a_hat + X_st %*% b_hat + epsilon_st
  }

  # #Bootstrap of Category 5: hybrid null bootstrap
  # #Resample X*,Y* using the nonparametric bootstrap from X,epsilon_hat
  # #Using H0
  # if (resampling_type == 'hybrid_null_bs') {
  #   permutation = sample.int(n, replace = TRUE)
  #   X_st = X[permutation, , drop = FALSE]
  #   epsilon_st = epsilon_hat[permutation]
  #   Y_st = a_hat+epsilon_st
  # }

  bs_data <- list( X_st = X_st, Y_st = Y_st)
  return(bs_data)
}
