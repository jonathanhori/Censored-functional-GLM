


weib_time <- function(eta, shape, scale) {
  # simulating times from proportional odds model with weibull baseline hazard
  n <- length(eta)
  u <- runif(n)
  q <- (1 - u) / u
  (q / scale * exp(-eta)) ^ (1 / shape)
  # (- log(u) / (scale * exp(eta))) ^ (1 / shape)
}

sim_surv_outcomes <- function(betas_real, data, 
                              shape = 1.5, 
                              scale = 1, 
                              # cens_scale_diff = 1,
                              cens_exp_rate = 0.1,
                              time_cutoff = Inf,
                              time_max = Inf,
                              cens_method = "None") {
  eta <- as.matrix(data) %*% betas_real
  n <- length(eta)
  times_actual <- weib_time(eta, shape, scale)[, 1]
  # time_cens <- weib_time(eta, shape, scale + cens_scale_diff)[, 1]
  # print(times_actual)
  
  if (cens_method == "None") {
    print("No censoring applied, time_obs = times_actual")
    time_cens <- rep(time_cutoff, n)
    time_obs <- times_actual
    
    status <- as.numeric(times_actual <= time_cutoff)
    cens_status <- as.numeric(time_max <= times_actual)
    
  } else if (cens_method == "random") {
    time_cens <- rexp(n, rate = cens_exp_rate)
    # time_cens <- pmax(times_actual, time_cens)
    time_obs <- pmin(times_actual, time_cens)
    
    status <- as.numeric(times_actual <= time_cutoff & 
                           times_actual <= time_cens)
    cens_status <- as.numeric(time_cens <= times_actual & 
                                time_cens <= time_cutoff)
    
  } else if (cens_method == "fixed") {
    time_cens <- rep(time_cutoff, n)
    time_obs <- pmin(times_actual, time_cens)
    
    status <- as.numeric(times_actual <= time_cutoff)
    cens_status <- as.numeric(time_max <= times_actual)
    
  } else {
    print("Censoring not supported")
  }
  
  bind_cols(id = 1:n,
            eventtime = time_obs,
            # realtime = times_actual,
            # censtime = time_cens,
            status = status,
            cens_status = cens_status)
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


simulate_functional_dataset <- function(n, dim, times) {
  fbasis <- create_basis(dim, 
                         times,
                         "sin") 
  suppressMessages(
    epsilon_j <- lapply(
      1:dim,
      function(j) rnorm(n, mean = 0, sd = 1 / j^2)
    ) |> 
      bind_cols() |> 
      t() |> 
      as.data.frame()
  )
  
  X_i <- fbasis %*% as.matrix(epsilon_j) |> 
    t() |> 
    as.data.frame()
  names(X_i) <- paste0(times)
  
  X_i <- X_i |> 
    rownames_to_column("ID") |> 
    pivot_longer(-ID, names_to = "time", values_to = "value") |> 
    mutate(time = as.numeric(time))
  
  return(X_i)
  
}

################################################################################
simulate_binomial_dataset <- function(n, betas_real) {
  p1 <- 0.75
  p2 <- 0.1
  
  x1 <- rbinom(n, 1, p1)
  x2 <- rbinom(n, 1, p2)
  x3 <- rnorm(n)
  
  mod_data <- bind_cols(
    intercept = rep(1, n),
    x1 = x1,
    x2 = x2,
    x3 = x3
  ) |> 
    as.data.frame()
  
  
  eta <- as.matrix(mod_data) %*% betas_real
  p <- calc_mu(eta)
  outcome <- rbinom(n, 1, p)
  
  mod_data <- bind_cols(
    status = outcome,
    mod_data
  ) |> 
    mutate(id = row_number()) |> 
    as.data.frame()
  
  return(mod_data)
  
}

simulate_binomial_datasets <- function(num, n, betas_real) {
  lapply(1:num, function(x) simulate_binomial_dataset(n, betas_real))
}
