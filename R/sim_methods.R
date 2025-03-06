


# po_time <- function(eta, shape, scale) {
#   # simulating times from proportional odds model with weibull baseline hazard
#   n <- length(eta)
#   u <- runif(n)
#   q <- (1 - u) / u
#   t <- (q / scale * exp(-eta)) ^ (1 / shape)
#   # (- log(u) / (scale * exp(eta))) ^ (1 / shape)
#   # return(t)
#   return(
#     list(
#       time = t,
#       u = u
#     )
#   )
# }

# T_i for Cause 1, releted to https://arxiv.org/pdf/1905.07438 page 16
po_time_type1 <- function(eta1, my_pi, shape, scale) {
  u1 <- runif(length(eta1))
  t1 <- (-(1/scale)*log(1 - (1 - (1 - u1 * (1 - (1 - my_pi)^exp(eta1)))^(1 / exp(eta1))) / my_pi))^(1/shape)
  return (t1)
}
# T_i for Cause 2
po_time_type2 <- function(eta2, shape) {
  t2 <- rweibull(length(eta2), shape, scale = exp(-eta2))
  return (t2)
}

# sim_surv_outcomes <- function(betas_real, data, 
#                               shape = 1.5, 
#                               scale = 1, 
#                               # cens_scale_diff = 1,
#                               cens_exp_rate = 0.1,
#                               time_cutoff = Inf, # defines y
#                               time_max = Inf,
#                               cens_method = "random") {
#   eta <- as.matrix(data) %*% betas_real
#   n <- length(eta)
  
#   time_sim <- po_time(eta, shape, scale)
#   times_actual <- time_sim$time[, 1]
#   unif_var <- time_sim$u
  
#   if (cens_method == "none") {
#     # print("No censoring applied, time_obs = times_actual")
#     time_cens <- rep(time_cutoff, n)
#     time_obs <- times_actual

#     status <- as.numeric(times_actual <= time_cutoff)
#     cens_status <- as.numeric(time_max <= times_actual)

#   } else if (cens_method == "random") {
#     # C_i from exponential distribution
#     time_cens <- rexp(n, rate = cens_exp_rate)
#     time_obs <- pmin(times_actual, time_cens) # T_i tilde
    
#     # T_i <= C_i
#     outcome_observed <- as.numeric(times_actual <= time_cens) # Delta_i
    
#     # observe status: Delta_i * (T_i tilde <= t0 <==> delta_i)
#     status <- as.numeric(time_obs <= time_cutoff &
#                          outcome_observed == 1)
    
#     cens_status <-  1 - status
#     # cens_status <- 1 - outcome_observed # 1 - Delta_i

#   } 
#   # else if (cens_method == "fixed") {
#   #   time_cens <- rep(time_cutoff, n)
#   #   time_obs <- pmin(times_actual, time_cens)
#   #   
#   #   status <- as.numeric(times_actual <= time_cutoff)
#   #   cens_status <- as.numeric(time_max <= times_actual)
#   #   
#   # } else {
#   #   print("Censoring not supported")
#   # }
  
#   bind_cols(id = 1:n,
#             eventtime = time_obs,
#             unif_var = unif_var,
#             realtime = times_actual,
#             # censtime = time_cens,
#             status = status,
#             # old_cens_status = old_cens_status,
#             cens_status = cens_status#,
#             # outcome_observed = outcome_observed,
#             # weight_numerator = weight_numerator
#             )
# }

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
  time_sim_type2 <- po_time_type2(eta2, shape)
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



simulate_functional_outcomes <- function(num, data, betas_real,
                                         shape = 2,
                                         scale = 1,
                                         cens_exp_rate = 0.05) {
  lapply(1:num, function(i) {
    sim_surv_outcomes(betas_real, data, 
                      shape = shape, 
                      scale = scale, 
                      cens_exp_rate = cens_exp_rate,
                      time_cutoff = 5, 
                      cens_method = "random") |> 
      mutate(min_time = pmin(eventtime, rep(5, times = nrow(data))))
  })
}

# todo: combine with below function, omit generation of outcome
simulate_functional_dataset.binom <- function(n, dim, times, fbasis,
                                        beta,
                                        outcome = "binomial") {
  suppressMessages(
    # return epsilon j with times along rows and observations along columns
    epsilon_j <- lapply(
      1:dim,
      function(j) rnorm(n, mean = 0, sd = 1 / j)
    ) |>
      bind_cols() |>
      t() |>
      as.data.frame()
  )

  X_t <- fbasis %*% as.matrix(epsilon_j) |>
    t() |>
    as.data.frame()
  
  # print(X_t)
  names(X_t) <- paste0(times)

  X_t <- X_t |>
    rownames_to_column("ID") |>
    mutate(ID = 1:nrow(X_t)) |>
    pivot_longer(-ID, names_to = "time", values_to = "value") |>
    mutate(time = as.numeric(time))

  # Generate outcomes
  dat <- t(as.matrix(epsilon_j))

  if (outcome == "binomial") {
    # print(dim(dat))
    # print(length(beta[2:length(beta)]))
    eta <- beta[1] + dat %*% beta[2:length(beta)]
    prob <- calc_mu(eta)
    binom_outcome <- rbinom(nrow(dat), 1, prob)
    outcome_frame <- data.frame(status = as.numeric(binom_outcome)) |>
      rownames_to_column("ID") |>
      mutate(ID = as.numeric(ID))
  }

  return(list(
    "X" = X_t,
    "epsilon" = epsilon_j |> t(),
    "y" = outcome_frame
    )
  )

}

simulate_functional_dataset <- function(n, dim, times, fbasis) {
                                        # beta,
                                        # outcome = "binomial"
  suppressMessages(
    # return epsilon j with times along rows and observations along columns
    epsilon_j <- lapply(
      1:dim,
      function(j) rnorm(n, mean = 0, sd = 1 / j)
    ) |> 
      bind_cols() |> 
      t() |> 
      as.data.frame()
  )
  
  X_t <- fbasis %*% as.matrix(epsilon_j) |> 
    t() |> 
    as.data.frame()
  names(X_t) <- paste0(times)
  
  X_t <- X_t |> 
    rownames_to_column("ID") |> 
    mutate(ID = 1:nrow(X_t)) |> 
    pivot_longer(-ID, names_to = "time", values_to = "value") |> 
    mutate(time = as.numeric(time))
  
  # # Generate outcomes
  # dat <- t(as.matrix(epsilon_j))
  
  return(list(
    "X" = X_t,
    "epsilon" = epsilon_j |> t()
  )
  )
  
}

################################################################################
# simulate_binomial_dataset <- function(n, betas_real) {
#   p1 <- 0.75
#   p2 <- 0.1
#   
#   x1 <- rbinom(n, 1, p1)
#   x2 <- rbinom(n, 1, p2)
#   x3 <- rnorm(n)
#   
#   mod_data <- bind_cols(
#     # intercept = rep(1, n),
#     x1 = x1,
#     x2 = x2,
#     x3 = x3
#   ) |> 
#     as.data.frame()
#   
#   
#   eta <- as.matrix(mod_data) %*% betas_real
#   p <- calc_mu(eta)
#   outcome <- rbinom(n, 1, p)
# 
#   mod_data <- bind_cols(
#     status = outcome,
#     mod_data
#   ) |>
#     mutate(id = row_number()) |>
#     as.data.frame()
#   
#   return(mod_data)
#   
# }

simulate_binomial_dataset <- function(n) {
  p1 <- 0.75
  p2 <- 0.1
  
  x1 <- rbinom(n, 1, p1)
  x2 <- rbinom(n, 1, p2)
  x3 <- rnorm(n)
  
  mod_data <- bind_cols(
    ID = 1:n,
    x1 = x1,
    x2 = x2,
    x3 = x3
  ) |> 
    as.data.frame()
  
  return(mod_data)
  
}


simulate_binomial_outcomes <- function(n, data, betas_real) {
  eta <- as.matrix(data) %*% betas_real
  p <- calc_mu(eta)
  outcome <- rbinom(n, 1, p)
  return(data.frame(status = outcome))
}

simulate_binomial_datasets <- function(num, n, betas_real) {
  lapply(1:num, function(x) simulate_binomial_dataset(n, betas_real))
}
