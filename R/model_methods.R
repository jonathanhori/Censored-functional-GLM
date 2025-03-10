

calc_ipc_weights <- function(cens_dist_estimator,
                             numerator,
                             min_time_col) {
  ghat_t <- predict(cens_dist_estimator, 
                    times = as.matrix(min_time_col),
                    level.chaos = 2,
                    type = "surv")
                    # type = "risk")
  list(
    "weights" = numerator / ghat_t,
    "ghat_t" = ghat_t
  )
}

# cumu_baseline <- function(t, scale, shape) {
#   scale * t ^ shape
# }

# coresponding to the intercept term, should change from propositional odds setting to fine-gray setting
cumu_baseline <- function(my_pi, t, scale, shape) {
  my_pi * (1 - exp(-scale * t ^ shape))
}



calc_eta <- function(beta, data) {
  data %*% beta
}

calc_mu <- function(eta, link = "logit") {
  if (link == "logit") {
    1 / (1 + exp(-eta))
  } else if (link == "cloglog") {
    1 - exp(-exp(eta))
  }
  
  # exp(eta) / (1 + exp(eta))
}

calc_gprime <- function(mu, eta, link = "logit") {
  if (link == "logit") {
    mu * (1 - mu)
  } else if (link == "cloglog") {
    exp(eta - exp(eta))
  }
  # exp(eta) / (1 + exp(eta))^2
}


estimate_sigma_sq <- function(mu,
                              outcome_table,
                              # dis = "bernoulli",
                              link = "logit") {
  # Use kernel smoothing to estimate the variance function.
  # epsilon_sq <- (outcome_table$status - mu) ^ 2
  
  # if (link == "logit") {
  # # if (dis == "bernoulli") {
  #   sigma_sq <- mu * (1 - mu)
  # } else if (link == "cloglog") {
  #   sigma_sq <- ((1 - mu) / mu) * log(1 - mu)^2
  # }
  
  sigma_sq <- mu * (1 - mu)
  
  sigma_sq <- ifelse(sigma_sq == 0, sigma_sq + 0.0001, sigma_sq)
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


calc_eigenbasis <- function(ids, times, values, trunc_dim) {
  fpca_input <- MakeFPCAInputs(ids, 
                               times, 
                               values)
  
  # print(fpca_input$Ly)
  # print(fpca_input$Lt)
  fpca_obj <- FPCA(fpca_input$Ly, fpca_input$Lt,
                   list(methodSelectK = trunc_dim))
  # print(ncol(fpca_obj$phi))
  f_basis <- fpca_obj$phi
  colnames(f_basis) = paste0("rho", 1:trunc_dim)
  
  return(f_basis)
}



################################################################################
predict_fglm <- function(object,
                         newdata_scalar,
                         newdata_functional) {
  # func_basis <- object$f_basis
  func_basis_list <- object$f_basis_list
  
  if (is.null(dim(func_basis_list[[1]]))) {
    newdata <- newdata_scalar
  } else {
    newdata <- assemble_final_design_matrix(func_basis_list, 
                                            newdata_scalar,
                                            newdata_functional) 
    # f_preds <- process_functional_data(nrow(newdata_scalar),
    #                                    newdata_functional$time,
    #                                    newdata_functional$value,
    #                                    func_basis)
    # newdata <- as.matrix(
    #   cbind(
    #     newdata_scalar,
    #     f_preds |> select(-id)
    #   )
    # )
  }
  
  
  # print(dim(newdata))
  # print(colnames(newdata))
  # print(length(object$coef))
  
  
  calc_mu(as.matrix(newdata) %*% as.vector(object$coef), object$link)
}


compute_interval <- function(beta_t_hat,
                             alpha,
                             basis,
                             decomp,
                             trunc_dim) {
  beta_t_hat <- beta_t_hat$beta
  
  if (trunc_dim == 1) {
    value_inv <- 1 / decomp$values
  } else {
    value_inv <- diag(1 /decomp$values)
  }
  omega_squared <- (basis %*% decomp$vectors) ^ 2
  summand <- omega_squared %*% value_inv
  
  interval <- list(
    "lower" = beta_t_hat - sqrt(alpha * rowSums(summand)),
    "upper" =  beta_t_hat + sqrt(alpha * rowSums(summand))
  )
}


confint_fglm <- function(object, 
                         parm = "beta",
                         func_basis = NA,
                         level = 0.95,
                         covar = "Theta") {
  # Theta <- object$Var_est
  if (covar == "Theta") {
    Theta <- object$Theta
  } else if (covar == "invHessian") {
    Theta <- solve(object$Var_est)
  }
  
  
  X <- object$fitdata$X
  betahat <- object$coef
  link <- object$link
  
  
  nfunc <- object$dims$nfunc #ncol(func_basis)
  nscalar <- object$dims$nscalar
  npred <- ncol(X)
  n <- nrow(X)
  
  # Theta_diags <- split_matrix_by_length(Theta, nfunc)
  
  # array of c_alphas
  c_alpha <- (npred + sqrt(2 * npred) * qnorm(level)) / n
  # c_alpha <- lapply(npred, 
  #                   function(p) (p + sqrt(2 * p) * qnorm(level)) / n) |> 
  #   unlist()
  decomp <- eigen(Theta, symmetric = TRUE)
  
  if (parm == "mu") {
    muhat <- object$mu #predict_fglm(object, X)
    # calc_eta()
    eta <- calc_eta(betahat, X)
    gprime <- calc_gprime(muhat, eta, link)
    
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
    if (all(is.na(func_basis))) {
      func_basis <- object$f_basis_list
    }
    
    Theta_inv <- chol2inv(chol(Theta))
    
    # Extract block diagonal elements of Theta corresponding to covariance 
    # matrices of beta_k(t)
    Theta_inv_diags <- split_matrix_by_length(
      Theta_inv[(nscalar + 1):npred, (nscalar + 1):npred],
      nfunc)
    Theta_kk <- lapply(Theta_inv_diags, function(Mat) chol2inv(chol(Mat)))
    c1_alpha <- lapply(nfunc, 
           function(p) (p + sqrt(2 * p) * qnorm(level)) / n) |> 
      unlist()
    decomp_kk <- lapply(Theta_kk, function(Mat) eigen(Mat, symmetric = TRUE))
    
    # For one functional trajectory only
    # Theta_22_inv <- Theta_inv[(npred - nfunc + 1):npred, (npred - nfunc + 1):npred]
    # Theta_22 <- chol2inv(chol(Theta_22_inv))
    # c1_alpha <- (nfunc + sqrt(2 * nfunc) * qnorm(level)) / n
    # decomp_22 <- eigen(Theta_22, symmetric = TRUE)
    
    beta_t_hat <- object$beta_t
    beta_t_hat_list <- named_group_split(beta_t_hat, traj)
    # beta_t_hat <- func_basis %*% betahat[(npred - nfunc + 1):npred]
    
    interval <- lapply(1:length(beta_t_hat_list),
                       function(i) {
                         compute_interval(beta_t_hat_list[[i]],
                                          c1_alpha[[i]],
                                          func_basis[[i]],
                                          decomp_kk[[i]],
                                          nfunc[[i]])
                       })
    names(interval) = names(beta_t_hat_list)
    
    
  } else if (parm == "theta") { # scalar predictors
    theta_hat <- betahat[1:nscalar]
    Theta_inv <- chol2inv(chol(Theta))
    Theta_11_inv <- Theta_inv[1:nscalar, 1:nscalar]
    
    z_alpha <- qnorm(1 - (1 - level) / 2)
    
    interval <- list(
      "lower" = theta_hat - z_alpha * sqrt(diag(Theta_11_inv) / n),
      "upper" =  theta_hat + z_alpha * sqrt(diag(Theta_11_inv) / n)
    )
    
  }
  

  return(interval)
}


se_fglm <- function(object) {
  Theta_inv <- chol2inv(chol(object$Theta))
  sqrt(diag(Theta_inv) / nrow(object$fitdata$y))
}


