


# Create functional basis
create_basis <- function(dim, times, type) {
  if (type == "fourier") {
    func_basis <- fourier(times, nbasis = dim)
  }
  return(func_basis)
}

# Input functional data with the times they are measured and ids. The number of 
# rows in ids and time should be the same as the total number of functional observations
# across the entire dataset in fdata_vals. 
# Calculate and output the varepsilon values per subject per functional dimension given 
# an orthonormal basis.
process_functional_data <- function(ids,
                                    fdata_time, 
                                    fdata_vals, 
                                    basis) {
  data_wide <- bind_cols(id = ids,
                         time_scaled = fdata_time,
                         values = fdata_vals) %>% 
    pivot_wider(names_from = time_scaled,
                values_from = values) 
  
  functional_preds <- map(colnames(basis),
                          function(x) {
                            working_data <- data_wide[, 2:ncol(data_wide)] * 
                              basis[, x]
                            bind_cols("id" = unique(ids), working_data) %>% 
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
  
  names(functional_preds) <- c("id", colnames(basis))
  
  return(functional_preds)
  
}


weib_time <- function(eta, shape, scale) {
  n <- length(eta)
  u <- runif(n)
  (- log(u) / (scale * exp(eta))) ^ (1 / shape)
}

sim_surv_outcomes <- function(betas_real, data, 
                              shape = 1.5, 
                              scale = 0.1, 
                              cens_exp_rate = 0.1, 
                              time_cutoff = Inf,
                              time_max = Inf,
                              cens_method = "None") {
  eta <- as.matrix(data) %*% betas_real
  n <- length(eta)
  times_actual <- weib_time(eta, shape, scale)[, 1]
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
    
    status <- as.numeric(times_actual <= time_cutoff)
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


calc_ipc_weights <- function(cens_dist_estimator,
                             cens_status_col, 
                             min_time_col) {
  (1 - cens_status_col) / 
    predict(cens_dist_estimator, times = as.matrix(min_time_col),
            level.chaos = 2,
            type = "surv")
}



calc_eta <- function(beta, data) {
  data %*% beta
}

calc_mu <- function(eta) {
  # 1 / (1 + exp(-eta))
  exp(eta) / (1 + exp(eta))
}

calc_gprime <- function(mu) {
  mu * (1 - mu)
  # exp(eta) / (1 + exp(eta))^2
}


estimate_sigma_sq <- function(mu,
                              outcome_table,
                              dis) {
  # Use kernel smoothing to estimate the variance function.
  # epsilon_sq <- (outcome_table$status - mu) ^ 2
  
  mu * (1 - mu)
  
  # if (dis == "bernoulli") {
  #   sigma_sq <- mu * (1 - mu)
  # }
  # return(sigma_sq)
  
  # Todo: Determine proper method. Estimate weights and manually compute linear   
  #   combination with epsilon_sq, or fit local regression model using some package
  # Prioritize speed in approach.
  
}


calc_D <- function(data_matrix,
                   gprime,
                   sigma_sq,
                   weights) {
  data_matrix * rep(gprime, times = ncol(data_matrix)) / 
    rep(sqrt(sigma_sq), times = ncol(data_matrix)) * 
    rep(weights, times = ncol(data_matrix)) #/ 
    # nrow(data_matrix)
}

calc_I_beta <- function(data_matrix,
                   gprime,
                   sigma_sq,
                   weights) {
  I_beta <- matrix(0, nrow = ncol(data_matrix), ncol = ncol(data_matrix))
  for (i in 1:nrow(data_matrix)) {
    eet <- data_matrix[i, ] %*% t(data_matrix[i, ])
    I_beta <- I_beta + 
      weights[i] * gprime[i] ^ 2 / sigma_sq[i] / nrow(data_matrix) * 
      eet
  }
  
  # I_beta_alt <- t(data_matrix) %*%
  #   diag(c(gprime ^ 2 * weights / sigma_sq)) %*%
  #   data_matrix /
  #   nrow(data_matrix)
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
    diag(c(sigma_sq)) %*%
    # diag(c(gprime ^ 2 * weights ^ 2 / sigma_sq)) %*%
    data_matrix /
    nrow(data_matrix)
  
  # return(Gamma_beta)
}




