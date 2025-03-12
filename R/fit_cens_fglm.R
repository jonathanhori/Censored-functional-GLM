################################################################################
# Updated implementation where creation of functional basis given dimension is 
# done within the function
fit_cens_fglm.with_basis.single <- function(scalar_design_matrix, 
                                     functional_design_obj,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     func_dim = 0,
                                     dis = "bernoulli",
                                     link = "logit",
                                     basis_type = "eigen",
                                     calc_covar = TRUE,
                                     f_basis = NA,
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
  
  ########################
  # Process functional input
  #
  # Accept either a matrix (useful if one or multiple trajectories on same time grid)
  #   or list of matrices (useful if trajectory grids do not align)
  # If only one trajectory is considered, pass as named list with one element. 
  # For example, if EGV is considered, pass as list(egv = df |> rename(value = COL_NAME))
  # Also determine trajectory names and time grid
  if (is.matrix(functional_design_obj) | is_tibble(functional_design_obj)) {
    functional_design_list <- functional_design_obj |> 
      pivot_longer(cols = -any_of(c("id", "ID", "time")), 
                   names_to = "series", values_to = "value") |> 
      named_group_split(series)
  } else if (is.list(functional_design_obj)) {
    functional_design_list <- functional_design_obj
  }
  
  trajectory_names <- names(functional_design_list)
  f_time_list <- lapply(trajectory_names, function(x) functional_design_list[[x]]$time)
  
  # rename column `value` with the name of the series if present
  functional_design_list <- lapply(1:length(functional_design_list),
                                   function(i) {
                                     if ("value" %in% names(functional_design_list[[i]])) {
                                       # print(trajectory_names[[i]])
                                       functional_design_list[[i]] |> 
                                         rename(!!sym(trajectory_names[[i]]) := value)
                                     }
                                   })
  
  
  if (length(func_dim) == 1) { # only 1 int is provided, all trajectories trunctated at the same p
    func_dim <- rep(func_dim, length(trajectory_names))
  } 
  num_func_preds <- sum(func_dim)
  
  # ensure each trajectory has its own truncation param
  stopifnot(length(func_dim) == length(trajectory_names))
  
  ########################
  # Process functional predictors
  if (num_func_preds == 0) { # functional predictors are precomputed or not needed
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    f_basis_list <- NA
    
  } else { # If func_dim >= 1, then functional data needs to be processed
    
    # f_times <- unique(functional_design_matrix$time)
    
    if (is.null(dim(f_basis))) { # functional basis is not provided
      # functional predictors need to be computed given functional basis type and dimension
      if (basis_type == "eigen") {
        
        # Perform FPCA for each trajectory
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 name <- trajectory_names[[i]]
                                 dim <- func_dim[[i]]
                                 series <- functional_design_list[[i]]
                                 
                                 f_basis <- calc_eigenbasis(
                                   series |> 
                                     select(any_of(c("id", "ID"))) |> 
                                     pull(),
                                   series$time,
                                   series[[name]],
                                   dim
                                 )
                                 colnames(f_basis) <- paste0(name, "_", 
                                                             colnames(f_basis))
                                 return(f_basis)
                               })
        names(f_basis_list) <- trajectory_names
        
        
      } else {
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 dim <- func_dim[[i]]
                                 times <- unique(f_time_list[[i]])
                                 f_basis <- create_basis(dim, 
                                                         times,
                                                         basis_type)
                               })
        names(f_basis_list) <- trajectory_names
        
      }
    }
    
    
    X <- assemble_final_design_matrix(f_basis_list, 
                                      scalar_design_matrix,
                                      functional_design_list) 
                                      # functional_design_matrix)
    
  }
  
  if (!exists("fpca_obj")) {fpca_obj <- NA}
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix) 
  
  ########################
  # Process weights
  if (use_weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    # print(y)
    
    # km_est <- prodlim(Hist(eventtime, weight_numerator) ~ 1,
    km_est <- prodlim(Hist(eventtime, cens_status) ~ 1, # cens_status = 1 - Delta_i
                      data = as.data.frame(y))
    weight_obj <- calc_ipc_weights(km_est,
                                   # y[, "cens_status"],
                                   y[, "weight_numerator"],
                                   y[, "min_time"])
    ipc_weights <- weight_obj$weights #[, 1]
    ghat_t <- weight_obj$ghat_t
  } else {
    ipc_weights <- rep(1, nrow(y))
    ghat_t <- ipc_weights
  }
  
  if (verbose) {
    print("weights")
    print(summary(ipc_weights))
  }
  
  n <- nrow(X)
  npred <- ncol(X)
  nscalar <- ncol(scalar_design_matrix |> select(-any_of(c("id", "ID", "time"))))
  
  
  ###############
  # Optimize
  beta_0 <- chol2inv(chol((t(X) %*% X))) %*% t(X) %*% y[, "status"]
  
  # Use external package
  obj <- function(beta) {
    eta <- calc_eta(beta, X)
    mu <- calc_mu(eta, link)
    gprime <- calc_gprime(mu, eta, link)
    sigma_sq <- estimate_sigma_sq(mu,
                                  y,
                                  link)
    # fisher_weights <- ipc_weights * gprime ^ 2 / sigma_sq
    
    if (link == "logit") {
      # previously used
      loglik <- sum(ipc_weights * ( y[, "status"] * log(mu) +
                                      (1 -  y[, "status"]) * log(1 - mu)))
      Dloglik <- t(X) %*% (( y[, "status"] - mu) * ipc_weights)
      D2loglik <- t(X) %*% Diagonal(x = ipc_weights * mu * (1 - mu)) %*% X
    } else {
      loglik <- sum(ipc_weights * ( y[, "status"] * log(mu) + 
                                      (1 -  y[, "status"]) * log(1 - mu)))
      Dloglik <- t(X) %*% Diagonal(x = ipc_weights * gprime / sigma_sq) %*% (y[, "status"] - mu)
      D2loglik <- t(X) %*% Diagonal(x = ipc_weights * gprime ^ 2 / sigma_sq) %*% X
    }
    
    structure(-loglik, gradient = -Dloglik, hessian = D2loglik)
  }
  
  opt <- lava::NR(beta_0, obj)
  
  beta_curr <- as.matrix(opt$par)
  rownames(beta_curr) <- colnames(X)
  
  eta_curr <- calc_eta(beta_curr, X)
  mu_curr <- calc_mu(eta_curr, link) 
  gprime_curr <- calc_gprime(mu_curr, eta_curr, link)
  sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                     y,
                                     # "bernoulli",
                                     link) 
  # sigma_sq_curr <- mu_curr * (1 - mu_curr)
  InvHessian <- -opt$iH
  # Theta <- solve(-opt$iH) #fit$geese$vbeta
  
  it <- opt$iterations
  
  #############
  if (calc_covar) {
    # Calc Var_est
    # Calc I_beta
    # Calc Gamma_beta
    # Calc Theta
    tryCatch({
      # Calc inv(X'WX)
      Var_est <- chol2inv(chol(
        t(X) %*% 
          Diagonal(x = ipc_weights * gprime_curr ^ 2 / sigma_sq_curr) %*% 
          X
      ))
    },
    error = function(e) {
      print(e)
      print("Returning NA Var_est")
      Var_est <<- NA
    }
    )
    tryCatch({
      # Calculate covariance matrix Theta
      I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, ipc_weights)
      # I_beta_inv <- chol2inv(chol(I_beta))
    },
    error = function(e) {
      print(e)
      print("Returning NA I_beta")
      I_beta <<- NA
    }
    )
    tryCatch({
      Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, ipc_weights)
      Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
    },
    error = function(e) {
      print(e)
      print("Returning NA Gamma_beta")
      Gamma_beta <<- Gamma_beta_inv <<- NA
    }
    )
    tryCatch({
      Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
      # print(Theta)
      # Theta_inv <- chol2inv(chol(Theta))
    },
    error = function(e) {
      print(e)
      print("Returning NA Theta")
      Theta <<- NA
    }
    )
  } else {
    Var_est <- I_beta <- Gamma_beta <- Theta <- NA
  }
  
  ############
  # Beta_k(t)
  if (num_func_preds > 0) {
    beta_jk.split <- split_vector_by_length(beta_curr[(nscalar + 1):length(beta_curr)],
                                            func_dim)
    beta_t <- lapply(1:length(f_basis_list),
                     function(i) {
                       beta_k <- bind_cols(
                         times = unique(f_time_list[[i]]),
                         beta = f_basis_list[[i]] %*% beta_jk.split[[i]],
                         traj = trajectory_names[[i]]
                       )
                     }
    ) |> 
      bind_rows()
  } else {
    beta_t = NA
  }
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "status"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * ipc_weights) / n) + 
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
    "weights" = ipc_weights,
    "ghat_t" = ghat_t,
    # "nfunc" = func_dim,
    "f_basis" = f_basis_list[[1]], # only here for backward compatability
    "f_basis_list" = f_basis_list,
    # "f_basis_joined" = f_basis_joined,
    # "Var_inv" = Var_inv,
    "Gamma_beta" = Gamma_beta,
    "I_beta" = I_beta,
    # "I_beta_inv" = I_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    ),
    "dims" = list(
      "nfunc" = func_dim,
      "nscalar" = nscalar
    ),
    "fpca_obj" = fpca_obj,
    "link" = link
  )
}


################################################################################
# compare to your above code, the differences are: 1. y[,"status"] -> y[,""fstate_modified"]; 2. AIC
fit_cens_fglm.with_basis <- function(scalar_design_matrix, 
                                     functional_design_obj,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     func_dim = 0,
                                     dis = "bernoulli",
                                     link = "logit",
                                     basis_type = "eigen",
                                     calc_covar = TRUE,
                                     f_basis = NA,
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
  
  ########################
  # Process functional input
  #
  # Accept either a matrix (useful if one or multiple trajectories on same time grid)
  #   or list of matrices (useful if trajectory grids do not align)
  # If only one trajectory is considered, pass as named list with one element. 
  # For example, if EGV is considered, pass as list(egv = df |> rename(value = COL_NAME))
  # Also determine trajectory names and time grid
  if (is.matrix(functional_design_obj) | is_tibble(functional_design_obj)) {
    functional_design_list <- functional_design_obj |> 
      pivot_longer(cols = -any_of(c("id", "ID", "time")), 
                   names_to = "series", values_to = "value") |> 
      named_group_split(series)
  } else if (is.list(functional_design_obj)) {
    functional_design_list <- functional_design_obj
  }
  
  trajectory_names <- names(functional_design_list)
  f_time_list <- lapply(trajectory_names, function(x) functional_design_list[[x]]$time)
  
  # rename column `value` with the name of the series if present
  functional_design_list <- lapply(1:length(functional_design_list),
                                   function(i) {
                                     if ("value" %in% names(functional_design_list[[i]])) {
                                       # print(trajectory_names[[i]])
                                       functional_design_list[[i]] |> 
                                         rename(!!sym(trajectory_names[[i]]) := value)
                                     }
                                   })
  
  
  if (length(func_dim) == 1) { # only 1 int is provided, all trajectories trunctated at the same p
    func_dim <- rep(func_dim, length(trajectory_names))
  } 
  num_func_preds <- sum(func_dim)
  
  # ensure each trajectory has its own truncation param
  stopifnot(length(func_dim) == length(trajectory_names))
  
  ########################
  # Process functional predictors
  if (num_func_preds == 0) { # functional predictors are precomputed or not needed
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    f_basis_list <- NA
    
  } else { # If func_dim >= 1, then functional data needs to be processed
    
    # f_times <- unique(functional_design_matrix$time)
    
    if (is.null(dim(f_basis))) { # functional basis is not provided
      # functional predictors need to be computed given functional basis type and dimension
      if (basis_type == "eigen") {
        
        # Perform FPCA for each trajectory
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 name <- trajectory_names[[i]]
                                 dim <- func_dim[[i]]
                                 series <- functional_design_list[[i]]
                                 
                                 f_basis <- calc_eigenbasis(
                                   series |> 
                                     select(any_of(c("id", "ID"))) |> 
                                     pull(),
                                   series$time,
                                   series[[name]],
                                   dim
                                 )
                                 colnames(f_basis) <- paste0(name, "_", 
                                                             colnames(f_basis))
                                 return(f_basis)
                               })
        names(f_basis_list) <- trajectory_names
        
        
      } else {
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 dim <- func_dim[[i]]
                                 times <- unique(f_time_list[[i]])
                                 f_basis <- create_basis(dim, 
                                                         times,
                                                         basis_type)
                               })
        names(f_basis_list) <- trajectory_names
        
      }
    }
    
    
    X <- assemble_final_design_matrix(f_basis_list, 
                                      scalar_design_matrix,
                                      functional_design_list) 
    # functional_design_matrix)
    
  }
  
  if (!exists("fpca_obj")) {fpca_obj <- NA}
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix) 
  
  ########################
  # Process weights
  if (use_weights) {
    # Estimate KM 
    missing_rows <- is.na(y[, "eventtime"])
    X <- X[!missing_rows, ]
    y <- y[!missing_rows, ]
    # print(y)
    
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
  nscalar <- ncol(scalar_design_matrix |> select(-any_of(c("id", "ID", "time"))))
  
  
  ###############
  # gee_data <- bind_cols(
  #   id = 1:n,
  #   status = y[, "status"],
  #   X
  # ) |> 
  #   as.data.frame()
  y <- as.data.frame(y)
  y$fstate_modified <- ifelse(y$fstatus == 2, 0, y$fstatus)
  y <- as.matrix(y)
  beta_0 <- chol2inv(chol((t(X) %*% X))) %*% t(X) %*% y[, "fstate_modified"]
  
  # Use external package
  # obj <- function(beta) {
  #   eta <- calc_eta(beta, X)
  #   mu <- calc_mu(eta)
  #   loglik <- sum(weights * ( y[, "fstate_modified"] * log(mu) + 
  #                               (1 -  y[, "fstate_modified"]) * log(1 - mu)))
  #   Dloglik <- t(X) %*% (( y[, "fstate_modified"] - mu) * weights)
  #   D2loglik <- t(X) %*% Diagonal(x = weights * mu * (1 - mu)) %*% X
  #   
  #   structure(-loglik, gradient = -Dloglik, hessian = D2loglik)
  # }
  obj_loglog <- function(beta) {     
    eta <- calc_eta(beta, X)
    mu <- calc_mu(eta, link)
    # mu <- 1 - exp(-exp(eta))
    gprime <- calc_gprime(eta, mu, link)
    sigma_sq <- estimate_sigma_sq(mu,
                                  y,
                                  link)
                                  # "bernoulli")
    loglik <- sum(weights * ( y[, "fstate_modified"] * log(mu) + 
                                    (1 -  y[, "fstate_modified"]) * log(1 - mu)))
    Dloglik <- t(X) %*% Diagonal(x = weights * gprime / sigma_sq) %*% (y[, "fstate_modified"] - mu)
    D2loglik <- t(X) %*% Diagonal(x = weights * gprime ^ 2 / sigma_sq) %*% X
    # 
    # loglik <- sum(weights * ( y[, "fstate_modified"] * log(mu) + 
    #                             (1 - y[, "fstate_modified"]) * log(1 - mu) ))
    # Dloglik <- t(X) %*% ((y[, "fstate_modified"] - mu) * weights * exp(eta) / mu)
    # W <- Diagonal(x = weights * exp(eta) / mu)
    # D2loglik <- t(X) %*% W %*% X
    structure(-loglik, gradient = -Dloglik, hessian = D2loglik)
  }
  
  
  opt <- lava::NR(beta_0, obj_loglog)
  
  beta_curr <- as.matrix(opt$par)
  rownames(beta_curr) <- colnames(X)
  
  eta_curr <- calc_eta(beta_curr, X)
  mu_curr <- calc_mu(eta_curr, link) 
  gprime_curr <- calc_gprime(eta_curr, mu_curr, link)
  sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                     y,
                                     link)
                                     # "bernoulli") 
  # sigma_sq_curr <- mu_curr * (1 - mu_curr)
  InvHessian <- -opt$iH
  # Theta <- solve(-opt$iH) #fit$geese$vbeta
  
  it <- opt$iterations
  
  #############
  if (calc_covar) {
    # Calc Var_est
    # Calc I_beta
    # Calc Gamma_beta
    # Calc Theta
    tryCatch({
      # Calc inv(X'WX)
      Var_est <- chol2inv(chol(
        t(X) %*% 
          Diagonal(x = weights * gprime_curr ^ 2 / sigma_sq_curr) %*% 
          X
      ))
    },
    error = function(e) {
      print(e)
      print("Returning NA Var_est")
      Var_est <<- NA
    }
    )
    tryCatch({
      # Calculate covariance matrix Theta
      I_beta <- calc_I_beta(X, gprime_curr, sigma_sq_curr, weights)
      # I_beta_inv <- chol2inv(chol(I_beta))
    },
    error = function(e) {
      print(e)
      print("Returning NA I_beta")
      I_beta <<- NA
    }
    )
    tryCatch({
      Gamma_beta <- calc_Gamma_beta(X, gprime_curr, sigma_sq_curr, weights)
      Gamma_beta_inv <- chol2inv(chol(Gamma_beta))
    },
    error = function(e) {
      print(e)
      print("Returning NA Gamma_beta")
      Gamma_beta <<- Gamma_beta_inv <<- NA
    }
    )
    tryCatch({
      Theta <- I_beta %*% Gamma_beta_inv %*% I_beta
      # print(Theta)
      # Theta_inv <- chol2inv(chol(Theta))
    },
    error = function(e) {
      print(e)
      print("Returning NA Theta")
      Theta <<- NA
    }
    )
  } else {
    Var_est <- I_beta <- Gamma_beta <- Theta <- NA
  }
  
  ############
  # Beta_k(t)
  if (num_func_preds > 0) {
    beta_jk.split <- split_vector_by_length(beta_curr[(nscalar + 1):length(beta_curr)],
                                            func_dim)
    beta_t <- lapply(1:length(f_basis_list),
                     function(i) {
                       beta_k <- bind_cols(
                         times = unique(f_time_list[[i]]),
                         beta = f_basis_list[[i]] %*% beta_jk.split[[i]],
                         traj = trajectory_names[[i]]
                       )
                     }
    ) |> 
      bind_rows()
  } else {
    beta_t = NA
  }
  
  ############
  # AIC
  aic <- n * log(sum(((y[, "fstate_modified"] - mu_curr) / 
                        sqrt(sigma_sq_curr)) ^ 2 * weights * exp(eta_curr) / mu_curr) / n) + 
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
    # "nfunc" = func_dim,
    "f_basis" = f_basis_list[[1]], # only here for backward compatability
    "f_basis_list" = f_basis_list,
    # "f_basis_joined" = f_basis_joined,
    # "Var_inv" = Var_inv,
    "Gamma_beta" = Gamma_beta,
    "I_beta" = I_beta,
    # "I_beta_inv" = I_beta_inv,
    "n_iter" = it,
    "aic" = aic,
    "fitdata" = list(
      "X" = X,
      "y" = y
    ),
    "dims" = list(
      "nfunc" = func_dim,
      "nscalar" = nscalar
    ),
    "fpca_obj" = fpca_obj,
    "link" = link
  )
}


###############################################################################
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
                                       # "bernoulli",
                                       "logit")
    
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
    f_preds <- process_functional_data(nrow(scalar_design_matrix), #functional_design_matrix$ID,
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
                weights = weights,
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
