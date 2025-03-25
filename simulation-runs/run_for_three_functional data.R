source("/Users/zhengsijie/Documents/Postdoc/functional_regression_time_to_event_outcome/Censored-functional-GLM-main/R_multiple/model_methods.R")
source("/Users/zhengsijie/Documents/Postdoc/functional_regression_time_to_event_outcome/Censored-functional-GLM-main/R_multiple/data_methods.R")
source("/Users/zhengsijie/Documents/Postdoc/functional_regression_time_to_event_outcome/Censored-functional-GLM-main/R_multiple/sim_methods.R")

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



my_pi <- 0.5

po_time_type1 <- function(eta1, my_pi, shape, scale) {
  u1 <- runif(length(eta1))
  t1 <- (-(1/scale)*log(1 - (1 - (1 - u1 * (1 - (1 - my_pi)^exp(eta1)))^(1 / exp(eta1))) / my_pi))^(1/shape)
  return (t1)
}

po_time_type2 <- function(eta2) {
  t2 <- rweibull(length(eta2), 1, scale = exp(-eta2))
  return (t2)
}

sim_surv_outcomes <- function(my_pi = 0.5, beta1, beta2, data, 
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



k <- 100
n = 1000
p_sim = 20
p_sim_2 <- p_sim
p_sim_3 <- p_sim
p0 = 3
p0_2 = 2
p0_3 = 1
times <- seq(0, 1, by = 0.05)
t0 = 5

# Beta
# First functional coefficient
func_beta_real <- 1 / (1:p_sim)
func_beta_real[4:p_sim] <- 0

# Second functional coefficient
func_beta_real_2 <- rep(0, p_sim)
func_beta_real_2[1:2] <- c(0.5, 0.5)

# Third functional coefficient
func_beta_real_3 <- rep(0, p_sim)
func_beta_real_3[1] <- 1

# beta_0 <- 1
# c(beta_0, func_beta_real)
scalar_beta_real <- c(0.5, -0.2, 0.2)


# Basis elements for creation of real data
func_basis_sim <- create_basis(p_sim, 
                               times,
                               "sin") 

# Basis elements for true dimension = 3 (number of nonzero functional coefficients)
# func_basis_0 <- create_basis(p0, 
#                              times,
#                              "sin")

# True beta(t) - from 20 basis elements, final 17 are given no weight
func_basis_sim_2 <- func_basis_sim
func_basis_sim_3 <- func_basis_sim
beta_t <- func_basis_sim %*% func_beta_real
beta_t_2 <- func_basis_sim_2 %*% func_beta_real_2
beta_t_3 <- func_basis_sim_3 %*% func_beta_real_3

# no intercept
beta_sim <- c(scalar_beta_real, func_beta_real, func_beta_real_2, func_beta_real_3)
beta_sim


###########################
# Simulate true X(t), Z, status given real betas and true basis dimension
cens_scale <- 0.05
scale <- c(0.1, 0.2, 1) #c(0.1, 0.2, 0.5, 0.8, 1) #c(0.005, 0.0147, 0.05, 0.1, 0.5)
# event rates (5%, 12%, 30%, 50%, 70%)

sizes <- c(500, 1000, 5000)
sim_shape <- 1.0

combs <- expand.grid(
  scale = scale,
  cens_scale = cens_scale,
  sizes = sizes
)


simulate_full_data_with_reps <- function(reps,
                                         n, 
                                         func_times,
                                         func_trunc,
                                         func_basis,
                                         sim_coefs,
                                         event_shape,
                                         event_scale,
                                         cens_scale,
                                         t0) {
  data <- lapply(
    1:reps,
    function(x) {
      # Generate X(t)
      func_data <- simulate_functional_dataset(n,
                                               func_trunc[1],
                                               func_times,
                                               func_basis[[1]]
      )
      func_data_2 <- simulate_functional_dataset_2(n,
                                               func_trunc[2],
                                               func_times,
                                               func_basis[[2]]
      )
      func_data_3 <- simulate_functional_dataset_3(n,
                                                   func_trunc[3],
                                                   func_times,
                                                   func_basis[[3]]
      )
      
      # Generate Z
      scalar_data <- simulate_binomial_dataset(n)
      
      dat <- cbind(
        scalar_data,
        func_data$epsilon,
        func_data_2$epsilon,
        func_data_3$epsilon
      ) 
      # Fix duplicated column names
      colnames(dat) <- make.names(colnames(dat), unique = TRUE)
      
      dat <- dat |> 
        select(-any_of(c("id", "ID")))
      
      
      # dat <- cbind(
      #   scalar_data,
      #   func_data$epsilon,
      #   func_data_2$epsilon,
      #   func_data_3$epsilon
      # ) |> 
      #   select(-any_of(c("id", "ID")))
      
      # Generate T, y
      outcomes <- sim_surv_outcomes(
        my_pi = 0.5, beta1 = sim_coefs, beta2 = -sim_coefs, dat, 
        shape = event_shape, 
        scale = event_scale,
        cens_exp_rate = cens_scale,
        time_cutoff = t0
      ) |> 
        process_surv_outcomes(time_cutoff = t0)
      
      return(
        list(
          X = list(func_data$X, func_data_2$X, func_data_3$X),
          epsilon = list(func_data$epsilon, func_data_2$epsilon, func_data_3$epsilon),
          Z = scalar_data,
          y = outcomes
        )
      )
    }
  )
  
  lapply(data,
         function(dat) {
           list(
             event_type1 = mean(dat$y$fstatus == 1),  # Proportion of 1s in fstatus
             event = mean(dat$y$status),
             cens = mean(dat$y$cens_status)
           )
         }
  ) |>
    bind_rows() |>
    colMeans() |>
    print()
  # 
  return(data)
}


# # Determine scale parameter that results in desired event and censoring rates
# size = 500
# scale = 0.1 #0.0055
# # data[[1]]$y$
# data <- simulate_full_data_with_reps(reps = k,
#                                      n = size, 
#                                      func_times = times,
#                                      func_trunc = c(p_sim, p_sim_2, p_sim_3),
#                                      func_basis = list(
#                                        "basis" = func_basis_sim,
#                                        "basis_2" = func_basis_sim_2,
#                                        "basis_3" = func_basis_sim_3
#                                      ),
#                                      sim_coefs = beta_sim,
#                                      event_shape = sim_shape,
#                                      event_scale = scale,
#                                      cens_scale = cens_scale,
#                                      t0 = t0)
# map over scales for Weibull baseline hazard, and exponentital scale param for censoring
grid_data_bysize <- map2(
  combs$sizes,
  combs$scale,
  function(size,
           scale) {
    # Simulate k-many datasets
    data <- simulate_full_data_with_reps(reps = k,
                                         n = size, 
                                         func_times = times,
                                         func_trunc = c(p_sim, p_sim_2, p_sim_3),
                                         func_basis = list(
                                           "basis" = func_basis_sim,
                                           "basis_2" = func_basis_sim_2,
                                           "basis_3" = func_basis_sim_3
                                         ),
                                         sim_coefs = beta_sim,
                                         event_shape = sim_shape,
                                         event_scale = scale,
                                         cens_scale = cens_scale,
                                         t0 = t0)
    
    list(
      size = size,
      scale = scale,
      cens_scale = cens_scale,
      data = data
    )
  }
)


summary_list <- lapply(grid_data_bysize,
                       function(x) {
                         print(paste0("Sample size: ", x$size))
                         print(paste0("Scale: ", x$scale))
                         print(paste0("Cens_scale: ", x$cens_scale))
                         
                         rbind(
                           # fstatus = 
                           #   lapply(x$data,
                           #          function(dat) dat$y$fstatus |> mean()) |> 
                           #   unlist() |> 
                           #   summary(),
                           fstatus = 
                             lapply(x$data, function(dat) mean(dat$y$fstatus == 1)) |>  # Compute proportion of 1s
                             unlist() |> 
                             summary(),
                           status = 
                             lapply(x$data,
                                    function(dat) dat$y$status |> mean()) |> 
                             unlist() |> 
                             summary(),
                           eventtime = 
                             lapply(x$data,
                                    function(dat) dat$y$eventtime |> summary()) |> 
                             bind_rows() |> 
                             colMeans(),
                           cens_rate = 
                             lapply(x$data,
                                    function(dat) dat$y$cens_status |> mean()) |> 
                             unlist() |> 
                             summary()
                         ) |> 
                           cbind(
                             scale = x$scale,
                             cens_scale = x$cens_scale,
                             size = x$size
                           ) |> print()
                       })


summary_list


# summary_labels
summary_labels <- lapply(summary_list, function(x) as.data.frame(x) |>
                           rownames_to_column()) |> 
  bind_rows() |> 
  select(rowname, size, Mean, scale, cens_scale) |>
  pivot_wider(id_cols = c(scale, size), names_from = c(rowname), values_from = Mean) |>
  # print() |> 
  mutate(scale = as.factor(scale),
         cens_scale = as.factor(cens_scale)
         ,
         label = paste0("Type1 Event rate: ",  round(fstatus, 2),
                        "\\\n Event rate: ",  round(status, 2),
                        "\\\n Cens rate: ", round(cens_rate, 2))
  ) |>
  pivot_longer(-c(scale, cens_scale, label), names_to = "rowname", values_to = "Mean") #|>
# group_by(cens_scale)

labels_header <- summary_labels |> 
  # filter(rowname == status)
  distinct(scale, label) |> 
  head(3) |> 
  as.vector()

lapply(labels_header$label, print)


### Fit models
system.time(
  grid_est_list.bysize <- lapply(grid_data_bysize,
                                 function(x) {
                                   print(paste0("sample size ", x$size))
                                   print(paste0("scale ", x$scale))
                                   
                                   est_list.tte <- lapply(
                                     1:k,
                                     function(i) {
                                       data_for_params <- x$data[[i]]
                                       
                                       scalar_data <- cbind(
                                         intercept = rep(1, nrow(data_for_params$Z)),
                                         data_for_params$Z |> select(-ID)
                                       )
                                       
                                       tryCatch(
                                         mod_results <- fit_cens_fglm.with_basis(
                                           scalar_design_matrix = scalar_data,
                                           functional_design_matrix = data_for_params$X,
                                           outcome_matrix = data_for_params$y,
                                           use_weights = TRUE,
                                           func_dim = c(p0, p0_2, p0_3),
                                           basis_type = c("sin", "sin", "sin"),
                                           verbose = FALSE
                                         ),
                                         error = function(e) {
                                           print(e)
                                           mod_results <- NA
                                         }
                                       )
                                       
                                       return(mod_results)
                                     }
                                   )
                                   return(est_list.tte)
                                 }
  )
)

se_fglm <- function(object) {
  Theta_inv <- chol2inv(chol(object$Theta))
  sqrt(diag(Theta_inv) / nrow(object$fitdata$y))
}

cumu_baseline <- function(my_pi, t, scale, shape) {
  my_pi * (1 - exp(-scale * t ^ shape))
}


calc_bias_frame_withsize <- function(est_list_grid,
                                     data_list_grid) {
  bias_frame_grid <- data.frame()
  
  for (i in 1:length(est_list_grid)) {
    print(i)
    est_list.tte <- est_list_grid[[i]]
    data_list <- data_list_grid[[i]]
    
    # betas <- lapply(est_list.tte, function(x) x$coef)
    #特殊情况
    betas <- lapply(est_list.tte, function(x) {
      beta <- x$coef
      # 如果长度不匹配，补上最后的值为 1
      if (!"value_sin1" %in% rownames(beta)) {
        beta <- rbind(beta, "value_sin1" = 1)
      }
      beta
    })
    
    beta_frame <- as.data.frame(do.call(cbind, betas)) |> t()
    
    colnames(beta_frame) <- names(beta_sim)
    
    log_lambdas = rep(log(-log(1-cumu_baseline(my_pi, t0, data_list$scale, sim_shape))),
                      length(data_list$data)
    )
    
    subtract_frame <- rep(c(0, beta_sim[1:(p0 + 3)], beta_sim[(p_sim + 3+1):(p_sim+3+1+p0_2-1)],
                            beta_sim[(2*p_sim + 3+1):(2*p_sim+3+1+p0_3-1)]), 
                          each = nrow(beta_frame)) |> 
      matrix(ncol = ncol(beta_frame))
    
    subtract_frame[, 1] <- subtract_frame[, 1] + log_lambdas
    
    se <- lapply(est_list.tte, function(x) se_fglm(x))
    se_frame <- as.data.frame(do.call(cbind, se)) |> t()
    colnames(se_frame) <- names(beta_sim)
   
    bias_frame <- left_join(
      beta_frame |>
        as_tibble() |>
        pivot_longer(everything(),
                     names_to = "predictor",
                     values_to = "estimate") |> 
        mutate(reps = rep(1:length(data_list$data), each = ncol(beta_frame))),
      subtract_frame |>
        as_tibble() |>
        pivot_longer(everything(),
                     names_to = "predictor",
                     values_to = "value") |> 
        mutate(reps = rep(1:length(data_list$data), each = ncol(beta_frame))),
      by = c("predictor", "reps")
    ) |>
      left_join(
        se_frame |> 
          as_tibble() |> 
          pivot_longer(everything(),
                       names_to = "predictor",
                       values_to = "se") |> 
          mutate(reps = rep(1:length(data_list$data), each = ncol(beta_frame))),
        by = c("predictor", "reps")
      ) |> 
      mutate(
        # bias = estimate - value,
        scale = data_list$scale,
        size = data_list$size,
        cens_scale = data_list$cens_scale,
        predictor = factor(predictor, levels = unique(predictor))
      )
    
    bias_frame_grid <- rbind(bias_frame_grid, bias_frame)
  }
  bias_frame_grid
}

bias_frame_grid <- calc_bias_frame_withsize(
  grid_est_list.bysize,
  grid_data_bysize
)

bias_frame_grid


se_fglm(grid_est_list.bysize[[1]][[1]])

mse_frame <- bias_frame_grid |> 
  group_by(predictor, size, scale, cens_scale) |> 
  mutate(
    mean_est = mean(estimate),
    error = value - estimate,
    value_m_mean_est = value - mean_est,
    est_m_mean_est = estimate - mean_est,
    count = n(),
    bias_sq = value_m_mean_est ^ 2,
    est_m_mean_est_sq = est_m_mean_est ^ 2
  ) |> 
  summarise(
    mse = mean(error ^ 2),
    bias_sq = mean(bias_sq),
    variance_est = mean(est_m_mean_est_sq)
    # mean_var = mean(se ^ 2)   # ❌ Remove this line
  ) |> 
  ungroup() |> 
  mutate(
    bias = sqrt(bias_sq),
    se_est = sqrt(variance_est),
    size = factor(size),
    scale = factor(scale),
    cens_scale = factor(cens_scale)
  ) |> 
  select(-bias_sq, -variance_est) |>  # ❌ Remove mean_var from select
  print()



mse_frame_arrange <- mse_frame |> 
  select(-cens_scale) |> 
  # pivot_wider(names_from = c(size, scale), values_from = mse, 
  #             names_glue = "size{size}_scale{scale}")
  pivot_wider(names_from = scale, values_from = c(mse, bias, se_est),
              names_sort = FALSE) |> 
  select(-predictor) |> 
  print()
# mse_frame



new_order <- c("size", 
               mse_frame_arrange |> 
                 select(-size) |> 
                 names() |> 
                 tibble() |> 
                 select(colname = "names(select(mse_frame_arrange, -size))") |> 
                 mutate(
                   num = str_extract(colname, "[^_]+$"),
                   metric = str_remove(colname, "_[^_]+$"),
                   metric = factor(metric, levels = c("mse", "bias", "se_est")) 
                 ) |> 
                 arrange(num, metric) |> 
                 pull(colname) 
)

mse_frame_arrange <- mse_frame_arrange |> 
  select(new_order) |> 
  print()

mse_frame_arrange

# row_header$label
# header_label_list <- as.list(labels_header$label)
vals = rep(3, length(labels_header$label))
# 
names(vals) <- labels_header$label
# vals

# rows are ordered by predictor
row_header = c("Intercept" = 3,
               "Scalar 1" = 3,
               "Scalar 2" = 3,
               "Scalar 3" = 3,
               "Functional 1" = 3,
               "Functional 2" = 3,
               "Functional 3" = 3,
               "Functional_2 1" = 3,
               "Functional_2 2" = 3,
               "Functional_3 1" = 3)
mse_table.latex <- kable(mse_frame_arrange |> mutate(across(where(is.numeric), ~round(.x, 3))), 
                         format = "latex",
                         booktabs = TRUE, align = "c"#,
                         # col.names = col_names
) |> 
  pack_rows(index = row_header) |> 
  add_header_above(c(" " = 1, vals))
mse_table.latex

cat(mse_table.latex, file = "MSE_sim_multiple.tex")
