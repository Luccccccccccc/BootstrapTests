generate_multivariate_bootstrap_data <- function(X, Y, a_hat = NA, b_hat = NA, b_null = NA, a_null = NA,
                                    epsilon_hat = NA, resampling_type)



{
  X <- as.matrix(X)
  Y <- as.matrix(Y)

  # Checking the validity of the inputs
  if (nrow(X) != nrow(Y)){
    stop("X and Y must have the same number of rows. Here X has ",
         nrow(X), " rows and Y has ", nrow(Y), ".")
  }


  # checking that relevant regression model inputs are given for resampling schemes
  if ( (anyNA(a_hat) || anyNA(b_hat) || anyNA(epsilon_hat))
       &&
       ( resampling_type == "res_bs" || resampling_type == "fixed_design_bs_Hnull"
         || resampling_type == "fixed_design_bs"
         || resampling_type == "hybrid_null_bs" )

  ){
    stop("Resampling scheme", resampling_type," needs a_hat, b_hat,
          epsilon_hat as inputs.")
  }

  if (anyNA(b_null)
      && (resampling_type == "fixed_design_bs_Hnull" || resampling_type == "hybrid_null_bs")

  ){
    stop("Resampling scheme", resampling_type," needs b_null as input.")

      }


  # define the sample size
  n = nrow(X)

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

  # Bootstrap of Category 4: fixed design residual bootstrap (using H0)
  # Resample epsilon_1^*,...,epsilon_1^* from \hat{epsilon_hat}_1,..,\hat{epsilon}_n.
  # Set X_i^*:=X_i for all i=1,...n, i.e. use fixed design and no resampling on the X-values.
  # Generate Y_i^* = a_hat + X_i*b_null + epsilon_i^*
  if (resampling_type == 'fixed_design_bs_Hnull') {
    permutation = sample.int(n, replace = TRUE)
    epsilon_st = epsilon_hat[permutation]
    X_st = X
    Y_st = a_hat+ X_st %*% b_null + epsilon_st
  }

  # Bootstrap of Category 4: fixed design residual bootstrap (not using H0)
  # Resample epsilon_1^*,...,epsilon_1^* from \hat{epsilon_hat}_1,..,\hat{epsilon}_n.
  # Set X_i^*:=X_i for all i=1,...n, i.e. use fixed design and no resampling on the X-values.
  # Generate Y_i^* = a_hat + X_i*b_hat + epsilon_i^*
  if (resampling_type == 'fixed_design_bs') {
    permutation = sample.int(n, replace = TRUE)
    epsilon_st = epsilon_hat[permutation]
    X_st = X
    Y_st = a_hat + X_st %*% b_hat + epsilon_st
  }

  #Bootstrap of Category 5: hybrid null bootstrap
  #Resample X*,Y* using the nonparametric bootstrap from X,epsilon_hat
  #Using H0
  if (resampling_type == 'hybrid_null_bs') {
    permutation = sample.int(n, replace = TRUE)
    X_st = X[permutation, , drop = FALSE]
    epsilon_st = epsilon_hat[permutation]
    Y_st = a_hat + X_st %*% b_null + epsilon_st
  }

  bs_data <- list(X_st = X_st, Y_st = Y_st)
  return(bs_data)
}




perform_multivariate_regression_test <- function(X, Y,
                                    nBootstrap = 100,
                                    show_progress = TRUE,
                                    bootstrapOptions = NULL,
                                    R = NULL,
                                    q = NULL) {

  # Initialize default values for the bootstrap options
  type_boot_user = "indep"
  type_stat_user = "eq"

  # Mapping vector from bootstrap options to the valid test statistics
  map_bootstrap_to_stat = c( indep                   = "eq",
                             NP                      = "cent",
                             res_bs                  = "cent",
                             hybrid_null_bs          = "eq",
                             fixed_design_bs         = "cent",
                             fixed_design_bs_Hnull   = "eq")


  # When a user chooses a valid bootstrap scheme not in list format, but as a single string
  # (ex: bootstrapOptions = "indep"), the right mapping is chosen and assigned.
  if (is.character(bootstrapOptions) &&
      length(bootstrapOptions) == 1L &&
      bootstrapOptions %in% names(map_bootstrap_to_stat)) {
    bootstrapOptions <- list(
      type_boot = bootstrapOptions,
      type_stat = map_bootstrap_to_stat[[bootstrapOptions]]
    )
  }




  # Read in the `bootstrapOptions` and set the user-specified options
  if (is.list(bootstrapOptions) && length(bootstrapOptions) > 0){
    if ("type_boot" %in% names(bootstrapOptions)){
      type_boot_user = bootstrapOptions$type_boot
    }
    if ("type_stat" %in% names(bootstrapOptions)){
      type_stat_user = bootstrapOptions$type_stat
    } else {
      # If user did not specify type_stat, we map it to the valid type_stat.
      type_stat_user = map_bootstrap_to_stat[type_boot_user]
    }
    if ( !all(names(bootstrapOptions) %in% c( "type_boot", "type_stat" )) ){
      stop("Please provide correct argument names for `bootstrapOptions`.
            Valid names are: 'type_boot' and 'type_stat'.")
    }
  } else if (!is.list(bootstrapOptions) &&
             !is.null(bootstrapOptions) &&
             !is.character(bootstrapOptions)){
    stop("Invalid bootstrap options. Please check your inputs.")}


  # Checking the validity of the inputs
  if ( is.numeric(X) == FALSE || is.numeric(Y) == FALSE ){
    stop("X and Y must be numeric vectors or matrices. Please check your input data.")
  }

  # converting potential vectors to matrices.
  X <- as.matrix(X)
  Y <- as.matrix(Y)
  n <- nrow(X)


  # Continuing checking the validity of the inputs
  if (nrow(X) != nrow(Y)){
    stop("The number of rows of X and Y must be the same. Here the row ammount of X is ",
         nrow(X), " while the row ammount of Y is ", nrow(Y))
  }

  if (length(nBootstrap) > 1 || !is.finite(nBootstrap) || nBootstrap <= 0){
    stop("nBootstrap must be a positive integer of length 1.")
  }

  if (nrow(X) < 1 || nrow(Y) < 1 ){
    stop("X and Y must contain at least one entry.")
  }


  bootstrap_names_check <- c("indep", "NP")

  if (type_boot_user %in% bootstrap_names_check == FALSE){
    stop("Choose valid type_boot: either 'indep', 'NP'. Current input is ",
         type_boot_user)
  }

  if (type_stat_user %in% c("eq", "cent") == FALSE){
    stop("Choose valid type_stat: either 'eq' or 'cent'. Current input is",
         type_stat_user)
  }

  if (!is.list(bootstrapOptions) &&
      !is.null(bootstrapOptions) &&
      bootstrapOptions == "all and also invalid"){
    warning("Using 'all and also invalid' as bootstrapOptions is not recommended. ",
            "This will return all theoretically valid and invalid combinations of ",
            "bootstrap resampling schemes, and test statistics. ",
            "Please use with caution.")
  }

  if (is.character(bootstrapOptions) &&
      bootstrapOptions != "all and also invalid"  &&
      bootstrapOptions != "all"){
    warning("Invalid choice for bootstrapOptions. ",
            "Please choose either 'all' or 'all and also invalid'. Current input is",
            bootstrapOptions )
  }

  # Give warning for theoretically invalid bootstrap schemes
  if (is.list(bootstrapOptions) && length(bootstrapOptions) > 0){
    if ( type_stat_user != map_bootstrap_to_stat[type_boot_user] ){
      warning("The combination of type_boot = '", type_boot_user, "'
              and type_stat = '", type_stat_user, "' is theoretically invalid.
              The p-values will not be valid.")
    }
  }

  # Validate ncol(R) == length(b) and length(q) == nrow(R).

  if (!is.null(R)) {
    if  (ncol(R) != ncol(X)) {
      stop("Expected ", ncol(X), " columns in R, got ", ncol(R), ".",
         call. = FALSE)}
    else if (!is.null(q) && (nrow(R) != length(q))) {
      stop("Expected ", nrow(R), " hypothesized values of q got ", length(q), ".")
    }
  }




  # Computation of the original statistics ===============================

  # define the sample size
  n = nrow(X)

  dataframe<- data.frame(X = X, Y = Y)

  # fits the OLS model
  model <- stats::lm.fit(cbind("(Intercept)" = 1, X), Y)
  coefficients <- as.matrix(model$coefficients)
  a_hat <- coefficients[1L, ]
  b_hat <- coefficients[-1L, , drop = FALSE]
  epsilon_hat <- model$residuals

  # Checking if the User inputted q and R.
  if (is.null(R)) R <- diag(ncol(X))
  if (is.null(q)) q <- numeric(nrow(R))

  # requirements: well defined q, R and b hat.
  # Computes b_bull = b_hat + (X'X)-1R'[R(X'X)R']-1(q-Rb_hat)
  b_null <- NA
  a_null <- NA
  requires_bNull <- (type_boot_user %in% list("fixed_design_bs_Hnull","hybrid_null_bs"))

  if (requires_bNull) {
    X_centered <- sweep(X, 2L, colMeans(X), "-")

    G <- crossprod(X_centered)
    A <- solve(G, t(R))
    b_null <- b_hat + A %*% solve(R %*% A, q - drop(R %*% b_hat))

    # Refit the single intercept given the restricted slopes
    a_null <- mean(Y) - drop(colMeans(X) %*% b_null)

    # Check the restriction
    if(!all.equal(drop(R %*% b_null), q, check.attributes = FALSE)) {
        stop("Could not produce the constrained OLS fit with the current restriction,
             remove nearly redundant rows of R and
             make sure that X transpose X is not nearly collinear")}
  }



  # Check for NA
  if (anyNA(a_hat) || anyNA(b_hat) || anyNA(epsilon_hat)) {
    stop("Regression model fitting failed: NA values in estimates or residuals")
  }
  # calculate the original statistic: T_n = sqrt(n) * ||Rb_hat-q||2
  stat_obs <- sqrt(n) * sqrt(sum((R%*%b_hat-q)^2))


  # Bootstrapping ===========================================================

  # Only calculate all combinations of bootstrap resampling schemes if user
  # asks for them.

  if (!is.list(bootstrapOptions) &&
      !is.null(bootstrapOptions) &&
      (bootstrapOptions == "all and also invalid" ||
       bootstrapOptions == "all")
  ) {
    # Progress bar
    # -HERE- #
    # Progress bar

    include_invalid <- identical(bootstrapOptions, "all and also invalid")
    include_b
    list_results <- list()


    for (type_boot in names(map_bootstrap_to_stat)) {
      print(names(map_bootstrap_to_stat))
      # Takes the valid statistic from the mapping
      valid_stat <- map_bootstrap_to_stat[[type_boot]]


      run_eq <- include_invalid || valid_stat == "eq"
      run_cent <- include_invalid || valid_stat == "cent"

      stat_st_eq <- rep(NA_real_, nBootstrap)
      stat_st_cent <- rep(NA_real_, nBootstrap)


      for (iBootstrap in seq_len(nBootstrap)) {

        # Generate the bootstrap sample and fit it here to obtain b_hat_st.
        bootstrap_data = generate_multivariate_bootstrap_data(X, Y, a_hat,
                                                 b_hat, epsilon_hat,
                                                 resampling_type = type_boot)

        X_st = cbind("(Intercept)"=1,bootstrap_data$X_st)
        Y_st = bootstrap_data$Y_st

        # Fit linear regression model on bootstrap data
        bootstrap_model <- stats::lm.fit(X_st,Y_st)
        b_hat_st <- as.matrix(bootstrap_model$coefficients)[-1L, , drop = FALSE]


        # Some validity checking
        # -HERE- #
        # Some validity checking
        if (run_eq) {
          stat_st_eq[iBootstrap] <- sqrt(n) * sqrt(sum((R%*%b_hat_st - q)^2))
        }

        if (run_cent) {
          stat_st_cent[iBootstrap] <- sqrt(n) * sqrt(sum((R%*%(b_hat_st - b_hat))^2))
        }
      }
      # End of bootstrap ======================================================

      # After bootstrapping - add test statistics to the dataframe ============
      stat_st_by_type <- list(eq = stat_st_eq, cent = stat_st_cent)
      type_stats <- if (include_invalid) c("eq", "cent") else valid_stat



      for (type_stat in type_stats) {
        bootstrap_stats <- stat_st_by_type[[type_stat]]

        list_results[[length(list_results) + 1L]] <- data.frame(
          type_boot = type_boot,
          type_stat = type_stat,
          pvalues = mean(bootstrap_stats > stat_obs),
          list_stat_st = I(list(bootstrap_stats)),
          theoretically_valid = type_stat == valid_stat,
          quantile_95 = quantile(bootstrap_stats, probs = 0.95, names = FALSE),
          quantile_99 = quantile(bootstrap_stats, probs = 0.99, names = FALSE)
        )
      }
    } #end of the "all" branch

    pvals_df <- do.call(rbind,list_results)



  } else if( (is.list(bootstrapOptions) && length(bootstrapOptions) > 0) ||
             is.null(bootstrapOptions)){

    stat_st <- rep(NA_real_, nBootstrap)

    for (iBootstrap in seq_len(nBootstrap)) {

      # Generate the bootstrap sample and fit it here to obtain b_hat_st.
      bootstrap_data = generate_multivariate_bootstrap_data(X, Y, a_hat,
                                                            b_hat, epsilon_hat,
                                                            resampling_type = type_boot_user)

      X_st = cbind("(Intercept)"=1,bootstrap_data$X_st)
      Y_st = bootstrap_data$Y_st

      # Fit linear regression model on bootstrap data
      bootstrap_model <- stats::lm.fit(X_st,Y_st)
      b_hat_st <- as.matrix(bootstrap_model$coefficients)[-1L, , drop = FALSE]

      # Some validity checking
      # -HERE- #
      # Some validity checking

      # computes bootstrapped statistic
      delta_st <- if (type_stat_user == "cent") {
        R %*% (b_hat_st - b_hat)
      } else {
        R %*% b_hat_st - q
      }

      stat_st[iBootstrap] <- sqrt(n) * sqrt(sum(delta_st^2))

    }
    print(map_bootstrap_to_stat[type_boot_user])
    print(type_stat_user)

    pvals_df <- data.frame(
      type_boot = type_boot_user,
      type_stat = type_stat_user,
      pvalue = mean(stat_st > stat_obs),
      theoretically_valid = type_stat_user == map_bootstrap_to_stat[[type_boot_user]],
      quantile_95 = quantile(stat_st, probs = 0.95, names = FALSE),
      quantile_99 = quantile(stat_st, probs = 0.99, names = FALSE)
    )
  }
  return (pvals_df)
}








