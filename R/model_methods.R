

calc_ipc_weights <- function(cens_dist_estimator,
                             # cens_status_col, 
                             numerator,
                             min_time_col) {
  ghat_t <- predict(cens_dist_estimator, 
                    times = as.matrix(min_time_col),
                    level.chaos = 2,
                    type = "surv")
                    # type = "risk")
  list(
    # "weights" = (1 - cens_status_col) / ghat_t,
    "weights" = numerator / ghat_t,
    # "weights" = cens_status_col / ghat_t,
    "ghat_t" = ghat_t
  )
}



calc_eta <- function(beta, data) {
  data %*% beta
}

calc_mu <- function(eta) {
  1 / (1 + exp(-eta))
  # exp(eta) / (1 + exp(eta))
}

calc_gprime <- function(mu) {
  mu * (1 - mu)
  # exp(eta) / (1 + exp(eta))^2
}


estimate_sigma_sq <- function(mu,
                              outcome_table,
                              dis = "bernoulli") {
  # Use kernel smoothing to estimate the variance function.
  # epsilon_sq <- (outcome_table$status - mu) ^ 2
  
  if (dis == "bernoulli") {
    sigma_sq <- mu * (1 - mu)
  }
  return(sigma_sq)
  
  # Todo: Determine proper method. Estimate weights and manually compute linear   
  #   combination with epsilon_sq, or fit local regression model using some package
  # Prioritize speed in approach.
  
}

# cumulative baseline hazard
breslow <- function(dat,
                    coef,
                    outcome,
                    eval_time = Inf) {
  ordered_cens_status <- outcome[order(outcome$eventtime), 
                                 c("eventtime", "cens_status")]
  distinct_time <- ordered_cens_status$eventtime
  time_observed <- 1 - ordered_cens_status$cens_status 
  
  # lp_nointercept <- dat %*% coef
  lp_nointercept <- dat[, 2:ncol(dat)] %*% coef[2:length(coef)]
  
  H = rep(0, length(distinct_time))
  for (i in 1:length(distinct_time)) {
    t = distinct_time[i]
    observed = time_observed[i]
    
    eta_t = lp_nointercept[outcome$eventtime >= t] # unordered, for subjects still at risk
    H[i] = observed / sum(exp(eta_t))
  }
  
  tab <- bind_cols(
    eventtime = distinct_time, 
    H_t = cumsum(H),
    cens_status = ordered_cens_status$cens_status
  )
  
  list(
    tab = tab,
    at_eval = tab |> 
      filter(eventtime <= eval_time) |> 
      arrange(desc(eventtime)) |> 
      slice_head(n = 1) |> 
      pull(H_t)
  )
}


calc_D <- function(data_matrix,
                   gprime,
                   sigma_sq,
                   weights,
                   simplify_expression) {
  # print(dim(gprime))
  # print(length(sigma_sq))
  # print(length(weights))
  # wts <- gprime / sqrt(sigma_sq) * weights
  if (simplify_expression) {
    wts <- as.vector(sqrt(gprime) * as.vector(weights))
  } else {
    wts <- as.vector(gprime / sqrt(sigma_sq) * weights)
  }
  
  # print(length(wts))
  data_matrix * rep(wts, times = ncol(data_matrix))
  
  # Alternate approaches below much slower
  
  # data_matrix * rep(gprime, times = ncol(data_matrix)) /
  #   rep(sqrt(sigma_sq), times = ncol(data_matrix)) *
  #   rep(weights, times = ncol(data_matrix)) #/
  #   # nrow(data_matrix)
  
  # diag(c(weights)) %*% diag(1 / c(sqrt(sigma_sq))) %*% 
  #   diag(c(gprime)) %*% data_matrix
}

calc_I_beta <- function(data_matrix,
                   gprime,
                   sigma_sq,
                   weights) {
  # I_beta <- matrix(0, nrow = ncol(data_matrix), ncol = ncol(data_matrix))
  # for (i in 1:nrow(data_matrix)) {
  #   eet <- data_matrix[i, ] %*% t(data_matrix[i, ])
  #   I_beta <- I_beta + 
  #     weights[i] * gprime[i] ^ 2 / sigma_sq[i] / nrow(data_matrix) * 
  #     eet
  # }
  
  I_beta <- t(data_matrix) %*%
    # diag(c(gprime ^ 2 * weights / sigma_sq)) %*%
    Diagonal(x = as.vector(gprime ^ 2 * weights / sigma_sq)) %*%
    data_matrix /
    nrow(data_matrix)
  # 
  # print(I_beta)
  # print(I_beta_alt)
  # print(all.equal(I_beta, I_beta_alt))
  
  return(I_beta)
}

calc_Gamma_beta <- function(data_matrix,
                        gprime,
                        sigma_sq,
                        weights) {
  
  # Gamma_beta <- matrix(0, nrow = ncol(data_matrix), ncol = ncol(data_matrix))
  # for (i in 1:nrow(data_matrix)) {
  #   eet <- data_matrix[i, ] %*% t(data_matrix[i, ])
  #   Gamma_beta <- Gamma_beta + 
  #     weights[i] ^ 2 * gprime[i] ^ 2 / sigma_sq[i] / nrow(data_matrix) * 
  #     eet
  # }
  
  t(data_matrix) %*%
    # diag(c(sigma_sq)) %*%
    # diag(c(gprime ^ 2 * weights ^ 2 / sigma_sq)) %*%
    Diagonal(x = as.vector(gprime ^ 2 * weights ^ 2 / sigma_sq)) %*%
    data_matrix /
    nrow(data_matrix)
  
  # return(Gamma_beta)
}

################################################################################
fit_cens_fglm <- function(design_matrix,
                          outcome_matrix,
                          max_iter = 10000,
                          tol = 1e-8,
                          step = 0.1, # todo optimize step
                          weights = TRUE,
                          dis = "bernoulli",
                          verbose = FALSE) {
  
  if (dis == "bernoulli") {
    simplify_expression = TRUE
  } else {
    simplify_expression = FALSE
  }
  
  X <- as.matrix(design_matrix)
  y <- as.matrix(outcome_matrix) 
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  
  
  if (weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    
    km_est <- prodlim(Hist(eventtime, cens_status) ~ 1, 
                      data = as.data.frame(y))
    weight_obj <- calc_ipc_weights(km_est,
                                   y[, "cens_status"],
                                   y[, "min_time"])
    weights <- weight_obj$weights #[, 1]
    ghat_t <- weight_obj$ghat_t
  } else {
    weights <- rep(1, nrow(y))
    ghat_t <- weights
  }
  
  if (verbose) {
    print("weights")
    print(summary(weights))
  }
  
  n <- nrow(X)
  L <- ncol(X)
  
  # initialize values at starting iteration
  beta_0 <- chol2inv(chol((t(X) %*% X))) %*% t(X) %*% y[, "status"]
  sigma_sq_0 <- rep(1, n)
  eta_0 <- calc_eta(beta_0, X)
  mu_0 <- calc_mu(eta_0)
  gprime_0 <- calc_gprime(mu_0)
  D_0 <- calc_D(X, gprime_0, sigma_sq_0, weights, simplify_expression)
  
  # Values to update during each iteration
  beta_curr <- beta_0
  sigma_sq_curr <- sigma_sq_0
  eta_curr <- eta_0
  mu_curr <- mu_0
  gprime_curr <- gprime_0
  D_curr <- D_0
  Var_est <- matrix(nrow = L, ncol = L)
  Var_inv <- matrix(nrow = L, ncol = L)
  
  diff <- rep(1, L)
  it <- 0
  while (any(diff > tol) && it <= max_iter) {
    # check eta distribution
    it <- it + 1
    # print(it)
    
    
    # Update mean and linear predictor
    eta_curr <- calc_eta(beta_curr, X)
    # print(summary(as.vector(eta_curr)))
    # eta_curr <- pmin(pmax(eta_curr, -50), 50)
    mu_curr <- calc_mu(eta_curr)  
    gprime_curr <- calc_gprime(mu_curr)
    
    # Update sigma_sq (possibly using kernel smoothing)
    sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                       y,
                                       "bernoulli") 
    
    # Update V, D
    D_curr <- calc_D(X, gprime_curr, sigma_sq_curr, weights, simplify_expression)
    
    # # Calculate covariance matrix Theta
    # I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
    # I_beta_inv <- chol2inv(chol(I_beta))
    # Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
    # Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
    # 
    # Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
    # Theta_inv <- chol2inv(chol(Theta))
    
    # print(Theta_inv)
    
    
    if (verbose) {
      print(it)
      print("beta")
      print(beta_curr)
      print('mu')
      print(summary(as.vector(mu_curr)))
      print('gprime')
      print(summary(as.vector(gprime_curr)))
      
      
      # print(gprime_curr[1:5, ])
      # print(sigma_sq_curr[1:5, ])
      # print(weights[1:5])
      
      # print(
      #   bind_cols(
      #   mu = as.vector(mu_curr),
      #   status = y[, "status"]
      # ) |> 
      #   ggplot() +
      #   geom_point(aes(x = mu, y = status))
      # )
    }
    
    ###########
    # wts <- as.vector(weights * gprime_curr ^ 2 / sigma_sq_curr)
    if (simplify_expression) {
      wts <- as.vector(weights * gprime_curr)
    } else {
      wts <- as.vector(weights * gprime_curr^ 2 / sigma_sq_curr)
    }
    # wts <- as.vector(weights * gprime_curr) # ^ 2 / sigma_sq_curr) # simplifies
    # print(summary(as.vector(sigma_sq_curr)))
    # print(summary(wts))
    
    W <- Diagonal(x = wts)
    # print(W)
    Var_inv <- t(X) %*% W %*% X
    # print(Var_inv)
    Var_est <- chol2inv(chol(Var_inv))
    
    # Update beta
    ###########
    # Approach 1
    # beta_diff <- Theta %*%
    # beta_diff <- (Theta_inv / n) %*%          # should be same as Var_est
    # beta_diff <- Gamma_beta_inv %*%
    # beta_diff <- n * I_beta_inv %*%
    # beta_diff <- (1 / n) * Var_est %*%        # always takes max iterations
    beta_diff <- Var_est %*%
      t(D_curr) %*% Diagonal(x = as.vector(1 / sqrt(sigma_sq_curr))) %*%
      (y[, "status"] - mu_curr)
    beta <- beta_curr + step * beta_diff
    
    ############
    # Approach 2
    # wts_inv <- 1 / wts
    # wts_inv[is.infinite(wts_inv)] <- 0
    # z_curr <- eta_curr + step * (y[, "status"] - mu_curr) * wts_inv
    # beta <- Var_inv %*% t(X) %*% W %*% z_curr
    
    ############
    # Difference
    diff <- abs(beta - beta_curr) / beta
    # print(diff)
    beta_curr <- beta
    # print(beta_curr)
  }
  
  rownames(beta_curr) <- colnames(X)
  
  #############
  # If Theta is not used in updates of beta, calculate only once
  # Calculate covariance matrix Theta
  I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
  I_beta_inv <- chol2inv(chol(I_beta))
  Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
  Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
  
  Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
  Theta_inv <- chol2inv(chol(Theta))
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "status"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * weights)) + 
    2 * L
  
  ############
  results <- list(
    "coef" = as.matrix(beta_curr),
    "mu" = as.matrix(mu_curr),
    "sigma_sq" = as.matrix(sigma_sq_curr),
    "Theta" = as.matrix(Theta),
    "Var_est" = as.matrix(Var_est),
    "weights" = weights,
    "ghat_t" = ghat_t,
    # "Var_inv" = Var_inv,
    # "I_beta" = I_beta,
    "I_beta_inv" = I_beta_inv,
    "Gamma_beta_inv" = Gamma_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    )
  )
}

################################################################################
# Updated implementation where creation of functional basis given dimension is 
# done within the function
fit_cens_fglm.with_basis.orig <- function(scalar_design_matrix = NA, 
                                     functional_design_matrix = NA,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     func_dim = 0,
                                     dis = "bernoulli",
                                     basis_type = "sin",
                                     verbose = FALSE) {
  #############
  # PARAMS:
  # scalar_design_matrix: one column per scalar predictor, with or without intercept
  # functional_design_matrix: functional data in long format with equally-spaced times
  #     and cols `time` and `value`
  # outcome_matrix: needs a `status` column. If using IPCW, also need `eventtime`, 
  #     `cens_status`, and `min_time` cols
  #############
  
  # Determine whether to simplify expressions, depends on link function
  if (dis == "bernoulli") {
    simplify_expression = TRUE
  } else {
    simplify_expression = FALSE
  }
  
  # If func_dim >= 1, then functional data needs to be processed
  if (func_dim < 1) {
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    # functional predictors are precomputed or not needed
  } else {
    # functional predictors need to be computed given functional basis type and dimension
    f_times <- unique(functional_design_matrix$time)
    f_basis <- create_basis(func_dim, 
                            f_times,
                            basis_type)
    f_preds <- process_functional_data(functional_design_matrix$ID,
                                       functional_design_matrix$time,
                                       functional_design_matrix$value,
                                       f_basis)
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        f_preds |> select(-id)
      )
    )
  }
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix) 
  
  if (use_weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    
    # km_est <- prodlim(Hist(eventtime, weight_numerator) ~ 1,
    km_est <- prodlim(Hist(eventtime, cens_status) ~ 1, # cens_status = 1 - Delta_i
                      data = as.data.frame(y))
    weight_obj <- calc_ipc_weights(km_est,
                                   # y[, "cens_status"],
                                   y[, "weight_numerator"],
                                   y[, "min_time"])
    weights <- weight_obj$weights #[, 1]
    ghat_t <- weight_obj$ghat_t
  } else {
    weights <- rep(1, nrow(y))
    ghat_t <- weights
  }
  
  if (verbose) {
    print("weights")
    print(summary(weights))
  }
  
  n <- nrow(X)
  npred <- ncol(X)
  
  # initialize values at starting iteration
  beta_0 <- chol2inv(chol((t(X) %*% X))) %*% t(X) %*% y[, "status"]
  sigma_sq_0 <- rep(1, n)
  eta_0 <- calc_eta(beta_0, X)
  mu_0 <- calc_mu(eta_0)
  gprime_0 <- calc_gprime(mu_0)
  D_0 <- calc_D(X, gprime_0, sigma_sq_0, weights, simplify_expression)
  
  # Values to update during each iteration
  beta_curr <- beta_0
  sigma_sq_curr <- sigma_sq_0
  eta_curr <- eta_0
  mu_curr <- mu_0
  gprime_curr <- gprime_0
  D_curr <- D_0
  Var_est <- matrix(nrow = npred, ncol = npred)
  Var_inv <- matrix(nrow = npred, ncol = npred)
  
  diff <- rep(1, npred)
  it <- 0
  while (any(diff > tol) && it <= max_iter) {
    # check eta distribution
    it <- it + 1
    # print(it)
    
    
    # Update mean and linear predictor
    eta_curr <- calc_eta(beta_curr, X)
    # eta_curr <- pmin(pmax(eta_curr, -50), 50)
    mu_curr <- calc_mu(eta_curr)  
    gprime_curr <- calc_gprime(mu_curr)
    
    # Update sigma_sq (possibly using kernel smoothing)
    sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                       y,
                                       "bernoulli") 
    
    # Update V, D
    D_curr <- calc_D(X, gprime_curr, sigma_sq_curr, weights, simplify_expression)
    
    # # Calculate covariance matrix Theta
    # I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
    # I_beta_inv <- chol2inv(chol(I_beta))
    # Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
    # Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
    # 
    # Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
    # Theta_inv <- chol2inv(chol(Theta))
    
    # print(Theta_inv)
    
    
    if (verbose) {
      print(it)
      print("beta")
      print(beta_curr)
      print('mu')
      print(summary(as.vector(mu_curr)))
      print('gprime')
      print(summary(as.vector(gprime_curr)))
      print("eta")
      print(summary(as.vector(eta_curr)))
      
      
      # print(gprime_curr[1:5, ])
      # print(sigma_sq_curr[1:5, ])
      # print(weights[1:5])
      
      # print(
      #   bind_cols(
      #   mu = as.vector(mu_curr),
      #   status = y[, "status"]
      # ) |> 
      #   ggplot() +
      #   geom_point(aes(x = mu, y = status))
      # )
    }
    
    ###########
    # wts <- as.vector(weights * gprime_curr ^ 2 / sigma_sq_curr)
    if (simplify_expression) {
      wts <- as.vector(weights * gprime_curr)
    } else {
      wts <- as.vector(weights * gprime_curr ^ 2 / sigma_sq_curr)
    }
    # wts <- as.vector(weights * gprime_curr) # ^ 2 / sigma_sq_curr) # simplifies
    # print(summary(as.vector(sigma_sq_curr)))
    # print("wts")
    # print(summary(wts))
    
    W <- Diagonal(x = wts)
    # print(W)
    Var_inv <- t(X) %*% W %*% X
    # Var_inv <- t(D_curr) %*% D_curr
    # print(Var_inv)
    Var_est <- chol2inv(chol(Var_inv))
    
    # Update beta
    ###########
    # Approach 1
    # beta_diff <- Theta %*%
    # beta_diff <- (Theta_inv / n) %*%          # should be same as Var_est
    # beta_diff <- Gamma_beta_inv %*%
    # beta_diff <- n * I_beta_inv %*%
    # beta_diff <- (1 / n) * Var_est %*%        # always takes max iterations
    beta_diff <- Var_est %*%
      t(D_curr) %*% Diagonal(x = as.vector(1 / sqrt(sigma_sq_curr))) %*%
      (y[, "status"] - mu_curr) 
    beta <- beta_curr + step * beta_diff
    
    ############
    # Approach 2
    # wts_inv <- 1 / wts
    # wts_inv[is.infinite(wts_inv)] <- 0
    # z_curr <- eta_curr + step * (y[, "status"] - mu_curr) * wts_inv
    # beta <- Var_inv %*% t(X) %*% W %*% z_curr
    
    ############
    # Difference
    diff <- abs(beta - beta_curr) / beta
    # print(diff)
    beta_curr <- beta
    # print(beta_curr)
  }
  
  rownames(beta_curr) <- colnames(X)
  
  #############
  # If Theta is not used in updates of beta, calculate only once
  # Calculate covariance matrix Theta
  I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
  I_beta_inv <- chol2inv(chol(I_beta))
  Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
  Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
  
  Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
  Theta_inv <- chol2inv(chol(Theta))
  
  ############
  # Beta+t
  if (func_dim > 0) {
    beta_t <- bind_cols(
      times = f_times,
      beta = f_basis %*% beta_curr[(npred - func_dim + 1):npred]
    )
  } else {
    beta_t = NA
  }
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "status"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * weights)) + 
    2 * npred
  
  ############
  results <- list(
    "coef" = as.matrix(beta_curr),
    "beta_t" = beta_t,
    "mu" = as.matrix(mu_curr),
    "sigma_sq" = as.matrix(sigma_sq_curr),
    "Theta" = as.matrix(Theta),
    "Var_est" = as.matrix(Var_est),
    "weights" = weights,
    "ghat_t" = ghat_t,
    "f_basis" = f_basis,
    # "Var_inv" = Var_inv,
    # "I_beta" = I_beta,
    # "I_beta_inv" = I_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    )
  )
}

################################################################################
fit_cens_fglm.with_basis <- function(scalar_design_matrix = NA, 
                                     functional_design_matrix = NA,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     func_dim = 0,
                                     dis = "bernoulli",
                                     basis_type = "sin",
                                     verbose = FALSE) {
  #############
  # PARAMS:
  # scalar_design_matrix: one column per scalar predictor, with or without intercept
  # functional_design_matrix: functional data in long format with equally-spaced times
  #     and cols `time` and `value`
  # outcome_matrix: needs a `status` column. If using IPCW, also need `eventtime`, 
  #     `cens_status`, and `min_time` cols
  #############
  
  # Determine whether to simplify expressions, depends on link function
  if (dis == "bernoulli") {
    simplify_expression = TRUE
  } else {
    simplify_expression = FALSE
  }
  
  # If func_dim >= 1, then functional data needs to be processed
  if (func_dim < 1) {
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    # functional predictors are precomputed or not needed
  } else {
    # functional predictors need to be computed given functional basis type and dimension
    f_times <- unique(functional_design_matrix$time)
    f_basis <- create_basis(func_dim, 
                            f_times,
                            basis_type)
    f_preds <- process_functional_data(functional_design_matrix$ID,
                                       functional_design_matrix$time,
                                       functional_design_matrix$value,
                                       f_basis)
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        f_preds |> select(-id)
      )
    )
  }
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix) 
  
  if (use_weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    
    # km_est <- prodlim(Hist(eventtime, weight_numerator) ~ 1,
    km_est <- prodlim(Hist(eventtime, cens_status) ~ 1, # cens_status = 1 - Delta_i
                      data = as.data.frame(y))
    weight_obj <- calc_ipc_weights(km_est,
                                   # y[, "cens_status"],
                                   y[, "weight_numerator"],
                                   y[, "min_time"])
    weights <- weight_obj$weights #[, 1]
    ghat_t <- weight_obj$ghat_t
  } else {
    weights <- rep(1, nrow(y))
    ghat_t <- weights
  }
  
  if (verbose) {
    print("weights")
    print(summary(weights))
  }
  
  n <- nrow(X)
  npred <- ncol(X)
  
  ###########
  # gee_data <- bind_cols(
  #   id = 1:n,
  #   status = y[, "status"],
  #   X
  # ) |> 
  #   as.data.frame()
  
  beta_0 <- chol2inv(chol((t(X) %*% X))) %*% t(X) %*% y[, "status"]
  
  # Use external package
  obj <- function(beta) {
    eta <- calc_eta(beta, X)
    mu <- calc_mu(eta)
    loglik <- sum(w * ( y[, "status"] * log(mu) + (1 -  y[, "status"]) * log(1 - mu)))
    Dloglik <- t(X) %*% (( y[, "status"] - mu) * weights)
    D2loglik <- t(X) %*% Diagonal(x = weights * mu * (1 - mu)) %*% X
    
    structure(-loglik, gradient = -Dloglik, hessian = D2loglik)
  }
  
  opt <- NR(beta_0, obj)
  
  beta_curr <- as.matrix(opt$par)
  rownames(beta_curr) <- colnames(X)
  
  eta_curr <- calc_eta(beta_curr, X)
  mu_curr <- calc_mu(eta_curr) 
  gprime_curr <- calc_gprime(mu_curr)
  sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                     y,
                                     "bernoulli") 
  # sigma_sq_curr <- mu_curr * (1 - mu_curr)
  InvHessian <- -opt$iH
  # Theta <- solve(-opt$iH) #fit$geese$vbeta
  Var_est <- chol2inv(chol(
      t(X) %*% 
        Diagonal(x = weights * gprime_curr ^ 2 / sigma_sq_curr) %*% 
        X
      ))
  it <- opt$iterations
  
  #############
  # If Theta is not used in updates of beta, calculate only once
  # Calculate covariance matrix Theta
  I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
  I_beta_inv <- chol2inv(chol(I_beta))
  Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
  Gamma_beta_inv <- chol2inv(chol(Gamma_beta))

  Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
  Theta_inv <- chol2inv(chol(Theta))
  
  ############
  # Beta+t
  if (func_dim > 0) {
    beta_t <- bind_cols(
      times = f_times,
      beta = f_basis %*% beta_curr[(npred - func_dim + 1):npred]
    )
  } else {
    beta_t = NA
  }
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "status"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * weights)) + 
    2 * npred
  
  ############
  results <- list(
    "coef" = as.matrix(beta_curr),
    "beta_t" = beta_t,
    "mu" = as.matrix(mu_curr),
    "sigma_sq" = as.matrix(sigma_sq_curr),
    "Theta" = as.matrix(Theta),
    "Var_est" = as.matrix(Var_est),
    "InvHessian" = as.matrix(InvHessian),
    "weights" = weights,
    "ghat_t" = ghat_t,
    "f_basis" = f_basis,
    # "Var_inv" = Var_inv,
    # "I_beta" = I_beta,
    # "I_beta_inv" = I_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    )
  )
}


################################################################################
# Updated implementation where creation of functional basis given dimension is 
# done within the function
fit_cens_fglm.with_basis.geeglm <- function(scalar_design_matrix = NA, 
                                     functional_design_matrix = NA,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     func_dim = 0,
                                     dis = "bernoulli",
                                     basis_type = "sin",
                                     verbose = FALSE) {
  #############
  # PARAMS:
  # scalar_design_matrix: one column per scalar predictor, with or without intercept
  # functional_design_matrix: functional data in long format with equally-spaced times
  #     and cols `time` and `value`
  # outcome_matrix: needs a `status` column. If using IPCW, also need `eventtime`, 
  #     `cens_status`, and `min_time` cols
  #############
  
  # Determine whether to simplify expressions, depends on link function
  if (dis == "bernoulli") {
    simplify_expression = TRUE
  } else {
    simplify_expression = FALSE
  }
  
  # If func_dim >= 1, then functional data needs to be processed
  if (func_dim < 1) {
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    # functional predictors are precomputed or not needed
  } else {
    # functional predictors need to be computed given functional basis type and dimension
    f_times <- unique(functional_design_matrix$time)
    f_basis <- create_basis(func_dim, 
                            f_times,
                            basis_type)
    f_preds <- process_functional_data(functional_design_matrix$ID,
                                       functional_design_matrix$time,
                                       functional_design_matrix$value,
                                       f_basis)
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        f_preds |> select(-id)
      )
    )
  }
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix |> select(-any_of(c("id", "ID")))) 
  
  if (use_weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    
    km_est <- prodlim(Hist(eventtime, cens_status) ~ 1, 
                      data = as.data.frame(y))
    weight_obj <- calc_ipc_weights(km_est,
                                   y[, "cens_status"],
                                   # y[, "weight_numerator"],
                                   y[, "min_time"])
    weights <- weight_obj$weights #[, 1]
    ghat_t <- weight_obj$ghat_t
  } else {
    weights <- rep(1, nrow(y))
    ghat_t <- weights
  }
  
  if (verbose) {
    print("weights")
    print(summary(weights))
  }
  
  n <- nrow(X)
  npred <- ncol(X)
  
  ###########
  gee_data <- bind_cols(
    id = 1:n,
    status = y[, "status"],
    X
  ) |> 
    as.data.frame()
  
  # print(gee_data)
  
  # Use external package
  fit <- geeglm(status ~ 0 + . - id, 
         family = binomial, 
         data = gee_data, 
         id = id,
         )
  beta_curr <- as.matrix(fit$coefficients)
  rownames(beta_curr) <- colnames(X)
  mu_curr <- fit$fitted.values
  sigma_sq_curr <- mu_curr * (1 - mu_curr)
  Theta <- fit$geese$vbeta
  Var_est <- fit$geese$vbeta
  it <- 0
  
  ############
  # Beta+t
  if (func_dim > 0) {
    beta_t <- bind_cols(
      times = f_times,
      beta = f_basis %*% beta_curr[(npred - func_dim + 1):npred]
    )
  } else {
    beta_t = NA
  }
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "status"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * weights)) + 
    2 * npred
  
  ############
  results <- list(
    "fit" = fit,
    "coef" = beta_curr,
    "beta_t" = beta_t,
    "mu" = as.matrix(mu_curr),
    "sigma_sq" = as.matrix(sigma_sq_curr),
    "Theta" = as.matrix(Theta),
    "Var_est" = as.matrix(Var_est),
    "weights" = weights,
    "ghat_t" = ghat_t,
    "f_basis" = f_basis,
    # "Var_inv" = Var_inv,
    # "I_beta" = I_beta,
    # "I_beta_inv" = I_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    )
  )
}


################################################################################
predict_fglm <- function(object,
                         newdata) {
  calc_mu(as.matrix(newdata) %*% as.vector(object$coef))
}


confint_fglm <- function(object, 
                         parm = "beta",
                         func_basis = NA,
                         level = 0.95) {
  Theta <- object$Var_est
  # Theta <- object$Theta
  X <- object$fitdata$X
  betahat <- object$coef
  if (all(is.na(func_basis)) & parm == "beta") {
    func_basis <- object$f_basis
  }
  
  
  nfunc <- ncol(func_basis)
  npred <- ncol(X)
  n <- nrow(X)
  
  c_alpha <- (npred + sqrt(2 * npred) * -qnorm((1 - level) / 2)) / n
  decomp <- eigen(Theta, symmetric = TRUE)
  
  if (parm == "mu") {
    muhat <- predict_fglm(object, X)
    gprime <- calc_gprime(muhat)
    
    epsilon_star_squared <- (X %*% decomp$vectors) ^ 2
    summand <- epsilon_star_squared %*% diag(1 /decomp$values)
    
    interval <- list(
      "lower" = muhat - abs(gprime) * sqrt(c_alpha * rowSums(summand)),
      "upper" =  muhat + abs(gprime) * sqrt(c_alpha * rowSums(summand))
    )
  } else if (parm == "eta") {
    # same as for mu, except omitting gprime
    etahat <- as.matrix(X) %*% as.vector(object$beta)
    
    epsilon_star_squared <- (X %*% decomp$vectors) ^ 2
    summand <- epsilon_star_squared %*% diag(1 /decomp$values)
    
    interval <- list(
      "lower" = etahat - sqrt(c_alpha * rowSums(summand)),
      "upper" =  etahat + sqrt(c_alpha * rowSums(summand))
    )
  } else if (parm == "beta") {
    # betahat <- object$beta
    
    # nparm <- length(object$beta)
    
    basis_mat <- cbind(
      matrix(0, nrow = nrow(func_basis), ncol = npred - ncol(func_basis)),
      func_basis
    )
    
    # beta_t_hat <- object$beta_t
    beta_t_hat <- func_basis %*% betahat[(npred - nfunc + 1):npred]
    
    
    omega_star_squared <- (basis_mat %*% decomp$vectors) ^ 2
    summand <- omega_star_squared %*% diag(1 /decomp$values)
    
    interval <- list(
      "lower" = beta_t_hat - sqrt(c_alpha * rowSums(summand)),
      "upper" =  beta_t_hat + sqrt(c_alpha * rowSums(summand))
    )
  }
  

  return(interval)
}




