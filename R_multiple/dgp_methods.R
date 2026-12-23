calc_mu <- function(eta1) {
  1 - exp(-exp(eta1)) #log-log link
}

calc_gprime <- function(eta1, mu1) {
  exp(eta1) * (1 - mu1) # log-log link
  # exp(eta) / (1 + exp(eta))^2
}

process_functional_data <- function(nsubj, #ids,
                                    fdata_time, 
                                    fdata_vals, 
                                    basis) {
  # nsubj = 
  ids = rep(1:nsubj, each = nrow(basis))
  
  data_wide <- bind_cols(id = ids,
                         time_scaled = fdata_time,
                         values = fdata_vals) %>% 
    pivot_wider(names_from = time_scaled,
                values_from = values) 
  suppressMessages(
    functional_preds <- map(colnames(basis),
                            function(x) {
                              working_data <- data_wide[, 2:ncol(data_wide)] * 
                                # basis[, x]
                                rep(basis[, x], each = nrow(data_wide))
                              bind_cols("id" = data_wide$id, 
                                        working_data) %>% 
                                pivot_longer(cols = -id,
                                             names_to = "time_scaled",
                                             values_to = x) %>% 
                                mutate(time_scaled = as.numeric(time_scaled)) %>% 
                                group_by(id) %>% 
                                # print() %>% 
                                group_map(., 
                                          ~ trapz(.x$time_scaled, pull(.x, x))) %>% 
                                unlist()
                            }
    ) %>% 
      bind_cols(unique(ids), .)
  )
  
  
  names(functional_preds) <- c("id", colnames(basis))
  
  return(functional_preds)
  
}


assemble_final_design_matrix <- function(f_basis_list,
                                         scalar_design_matrix,
                                         functional_design_list) {
  # functional_design_matrix) {
  # accomodates multiple functional trajectories
  
  # Calculate functional predictors from bases
  f_pred_list <- lapply(1:length(f_basis_list),
                        function(i) {
                          name <- names(f_basis_list)[[i]]
                          # print(name)
                          series <- functional_design_list[[i]]
                          # print(series)
                          
                          # rename a column `value` if the `name` is not in the trajectory table
                          if (!(name %in% names(series))) {
                            series <- series |>
                              rename(!!sym := value)
                          }
                          
                          
                          f_preds <- process_functional_data(
                            nsubj = nrow(scalar_design_matrix),
                            fdata_time = series$time,
                            fdata_vals = series[[name]],
                            basis = f_basis_list[[i]])
                          colnames(f_preds) <- c("id",
                                                 paste0(name, "_",
                                                        colnames(f_preds[2:ncol(f_preds)]))
                          )
                          return(f_preds)
                        }
  )
  names(f_pred_list) <- names(f_basis_list)
  # combine all basis columns across functional predictors
  # f_basis_joined <- do.call(cbind, f_basis_list)
  
  if (length(f_pred_list) == 1) { # only one trajectory
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        f_pred_list[[1]] |> select(-any_of(c("id", "ID")))
      )
    )
  } else { # multiple trajectories
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        reduce(f_pred_list, left_join, by = "id") |> select(-any_of(c("id", "ID")))
      )
    )
    
  }
  
}




fit_cens_fglm.with_basis <- function(scalar_design_matrix = NA, 
                                     functional_design_matrix = NA,
                                     outcome_matrix,
                                     max_iter = 10000,
                                     tol = 1e-8,
                                     step = 0.1, # todo optimize step
                                     use_weights = TRUE,
                                     dis = "bernoulli",
                                     func_dim = c(1,1,1),
                                     basis_type = c("sin", "sin","sin"),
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
  
  
  trajectory_names <- colnames(functional_design_matrix[[1]] |> 
                                 select(-any_of(c("id", "ID", "time"))))
  
  trajectory_names <- rep(trajectory_names, length(functional_design_matrix))
  
  if (length(func_dim) == 1) { # only 1 int is provided, all trajectories trunctated at the same p
    func_dim <- rep(func_dim, length(trajectory_names))
  } else {
    func_dim <- func_dim
  }
  num_func_preds <- sum(func_dim)
  
  # ensure each trajectory has its own truncation param
  stopifnot(length(func_dim) == length(trajectory_names))
  
  if ((func_dim[[1]] == 0)) { # functional predictors are precomputed or not needed
    X <- as.matrix(scalar_design_matrix)
    f_basis = NA
    f_basis_list <- NA
    # f_basis_joined <- NA
    
  } else { # If func_dim >= 1, then functional data needs to be processed
    
    f_times <- unique(functional_design_matrix[[1]]$time)
    
    if (is.null(dim(f_basis))) { # functional basis is not provided
      # functional predictors need to be computed given functional basis type and dimension
      if (all(basis_type == "eigen")) {
        
        # Perform FPCA for each trajectory
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 name <- trajectory_names[[i]]
                                 dim <- func_dim[[i]]
                                 f_basis <- calc_eigenbasis(
                                   functional_design_matrix |> 
                                     select(any_of(c("id", "ID"))) |> 
                                     pull(),
                                   functional_design_matrix$time,
                                   functional_design_matrix[[name]],
                                   dim
                                 )
                                 colnames(f_basis) <- paste0(name, "_", 
                                                             colnames(f_basis))
                                 # c("id", 
                                 #                      paste0(name, "_", 
                                 #                             colnames(f_basis))#[2:ncol(f_basis)]))
                                 # )
                                 return(f_basis)
                               })
        names(f_basis_list) <- trajectory_names
        
        
      } else {
        f_basis_list <- lapply(1:length(trajectory_names),
                               function(i) {
                                 dim <- func_dim[[i]]
                                 f_basis <- create_basis(dim, 
                                                         f_times,
                                                         basis_type[i])
                               })
        names(f_basis_list) <- trajectory_names
        
      }
    }
    
    
    X <- assemble_final_design_matrix(f_basis_list, 
                                      scalar_design_matrix,
                                      functional_design_matrix)
    
  }
  
  if (!exists("fpca_obj")) {fpca_obj <- NA}
  
  # y needs "status", "eventtime", "cens_status", "min_time" cols
  y <- as.matrix(outcome_matrix) 
  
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
    mu <- 1 - exp(-exp(eta))
    gprime <- calc_gprime(eta, mu)
    sigma_sq <- estimate_sigma_sq(mu,
                                  y,
                                  "bernoulli")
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
  mu_curr <- calc_mu(eta_curr) 
  gprime_curr <- calc_gprime(eta_curr, mu_curr)
  sigma_sq_curr <- estimate_sigma_sq(mu_curr,
                                     y,
                                     "bernoulli") 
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
  # Beta(t)
  # print(beta_curr)
  if (num_func_preds > 0) {
    # if (length(f_basis_list) > 1) {
    #   # list of coefficients by trajectory
    #   beta_jk.split <- split_by_length(beta_curr[(nscalar + 1):length(beta_curr)])
    #   beta_t <- lapply(1:length(f_basis_list),
    #          function(i) {
    #            beta_k <- bind_cols(
    #              times = f_times,
    #              beta = f_basis_list[[i]] %*% beta_jk.split[[i]],
    #              traj = trajectory_names[[i]]
    #            )
    #          }
    #          ) |> 
    #     bind_rows()
    #   
    # } else {
    #   beta_t <- bind_cols(
    #     times = f_times,
    #     beta = f_basis_list[[1]] %*% beta_curr[(npred - func_dim[[1]] + 1):npred],
    #     traj = trajectory_names[[1]]
    #   )
    # }
    beta_jk.split <- split_vector_by_length(beta_curr[(nscalar + 1):length(beta_curr)],
                                            func_dim)
    beta_t <- lapply(1:length(f_basis_list),
                     function(i) {
                       beta_k <- bind_cols(
                         times = f_times,
                         beta = f_basis_list[[i]] %*% beta_jk.split[[i]],
                         traj = trajectory_names[[i]]
                       )
                     }
    ) |> 
      bind_rows()
    
    # print(beta_t)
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
    "fpca_obj" = fpca_obj
  )
}



my_pi <- 0.9

po_time_type1 <- function(eta1, my_pi, shape, scale) {
  u1 <- runif(length(eta1))
  t1 <- (-(1/scale)*log(1 - (1 - (1 - u1 * (1 - (1 - my_pi)^exp(eta1)))^(1 / exp(eta1))) / my_pi))^(1/shape)
  return (t1)
}

po_time_type2 <- function(eta2) {
  t2 <- rweibull(length(eta2), 1, scale = exp(-eta2))
  return (t2)
}

sim_surv_outcomes <- function(my_pi = 0.9, beta1, beta2, data, 
                              shape = 1.5, 
                              scale = 1, 
                              # cens_scale_diff = 1,
                              cens_exp_rate = 0.1,
                              time_cutoff = Inf, # defines y
                              time_max = Inf,
                              cens_method = "random") {
  Z <- as.matrix(data)
  event_type <- 1 + rbinom(nrow(Z), 1, prob = (1 - my_pi)^exp(Z %*% beta1))
  eta1 <- Z[event_type == 1, ] %*% beta1 #linear predictor for cause on interest
  eta2 <- Z[event_type == 2, ] %*% beta2 #linear predictor for competing risk
  
  time_sim_type1 <- po_time_type1(eta1, my_pi, shape, scale)
  time_sim_type2 <- po_time_type2(eta2)
  times_actual <- numeric(nrow(Z))
  times_actual[event_type == 1] <- time_sim_type1
  times_actual[event_type == 2] <- time_sim_type2
  
  if (cens_method == "none") {
    # print("No censoring applied, time_obs = times_actual")
    time_cens <- rep(time_cutoff, nrow(Z))
    time_obs <- times_actual
    
    status <- as.numeric(times_actual <= time_cutoff)
    cens_status <- as.numeric(time_max <= times_actual)
    
    fstatus <- status * event_type # 1 if cause 1, 2 if cause 2, 0 censored
    
  } else if (cens_method == "random") {
    # C_i from exponential distribution
    time_cens <- rexp(nrow(Z), rate = cens_exp_rate)
    time_obs <- pmin(times_actual, time_cens) # T_i tilde
    
    # T_i <= C_i
    outcome_observed <- as.numeric(times_actual <= time_cens) # Delta_i
    
    # observe status: Delta_i * (T_i tilde <= t0 <==> delta_i)
    status <- as.numeric(time_obs <= time_cutoff &
                           outcome_observed == 1)
    
    cens_status <-  1 - status
    
    fstatus <- status * event_type # 1 if cause 1, 2 if cause 2
    # cens_status <- 1 - outcome_observed # 1 - Delta_i
    
  } 
  # else if (cens_method == "fixed") {
  #   time_cens <- rep(time_cutoff, n)
  #   time_obs <- pmin(times_actual, time_cens)
  #   
  #   status <- as.numeric(times_actual <= time_cutoff)
  #   cens_status <- as.numeric(time_max <= times_actual)
  #   
  # } else {
  #   print("Censoring not supported")
  # }
  
  bind_cols(id = 1:nrow(Z),
            eventtime = time_obs,
            realtime = times_actual,
            # censtime = time_cens,
            status = status,
            fstatus = fstatus, 
            # by cause 1 or cause 2
            # old_cens_status = old_cens_status,
            cens_status = cens_status#,
            # outcome_observed = outcome_observed,
            # weight_numerator = weight_numerator
  )
}
