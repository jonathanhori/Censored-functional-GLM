func_basis_0 <- create_basis(p0, 
                             times,
                             "sin")
func_basis_0_2 <- create_basis(p0_2, 
                             times,
                             "sin")
func_basis_0_3 <- create_basis(p0_3, 
                             times,
                             "sin")
beta_t <- func_basis_sim %*% func_beta_real
beta_t_2 <- func_basis_sim_2 %*% func_beta_real_2
beta_t_3 <- func_basis_sim_3 %*% func_beta_real_3

func_basis = list(func_basis_0, func_basis_0_2, func_basis_0_3) #different from difinition in MSE
  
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
    # handle special case
    if (nrow(beta_t_hat) == 42) {
      beta_t_hat_list <- named_group_split(
        beta_t_hat, 
        c(rep("value", 21), 
          rep("value_2", 21))
      )
    } else {
      # group beta_t_hat
      beta_t_hat_list <- named_group_split(
        beta_t_hat, 
        c(rep("value", 21), 
          rep("value_2", 21), 
          rep("value_3", 21))
      )
    }
    
    #beta_t_hat_list <- named_group_split(beta_t_hat, c(rep("value", 21), rep("value_2", 21), rep("value_3", 21)))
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


cumu_baseline <- function(my_pi, t, scale, shape) {
  my_pi * (1 - exp(-scale * t ^ shape))
}

calc_ci_frame_withsize <- function(est_list,
                                   data_list) {
  
  nfunc <- ncol(func_basis_0) + ncol(func_basis_0_2) + ncol(func_basis_0_3)
  npred <- nfunc + 3 + 1
  n_theta <- length(scalar_beta_real) + 1
  
  theta_ci_frame_grid <- data.frame()
  beta_ci_frame_grid <- data.frame()
  beta_ci_frame_grid_2 <- data.frame()
  beta_ci_frame_grid_3 <- data.frame()
  
  for (i in 1:length(est_list)) {
    est_list.tte <- est_list[[i]]
    data_list.tte <- data_list[[i]]
    
    theta_ci_frame <- lapply(1:length(est_list.tte),
                             function(i) {
                               x = est_list.tte[[i]]
                               
                               ci_theta <- confint_fglm(x, parm = "theta") 
                               
                               bind_cols(
                                 index = rep(i, times = n_theta),
                                 param_num = 1:n_theta,
                                 theta_real = c(0, scalar_beta_real),
                                 theta_est = x$coef[1:(npred - nfunc)],
                                 ci_theta_l = ci_theta$lower,
                                 ci_theta_u = ci_theta$upper
                               )
                               
                             }
    ) |> 
      bind_rows() |> 
      mutate(
        scale = data_list.tte$scale,
        cens_scale = data_list.tte$cens_scale,
        size = data_list.tte$size,
        log_lambda = log(-log(1-cumu_baseline(my_pi, t0, scale, sim_shape))), #log(cumu_baseline(t0, scale, sim_shape)),
        theta_real = ifelse(param_num == 1, log_lambda, theta_real)
      )
    
    
    beta_ci_frame <- lapply(1:length(est_list.tte),
                            function(i) {
                              x = est_list.tte[[i]]
                              
                              ci_beta <- confint_fglm(x)
                              
                              bind_cols(
                                  index = rep(i, times = length(times)),
                                  time = times,
                                  beta_t_real = beta_t,
                                  beta_t_est = func_basis_0 %*% x$coef[5:7],
                                  #cbind(func_basis_0, func_basis_0_2, func_basis_0_3) %*% 
                                  #x$coef[(npred - sum(nfunc) + 1):npred],
                                  ci_beta_l = rbind(ci_beta$value$lower),
                                  ci_beta_u = rbind(ci_beta$value$upper)
                                )
                              
                            }
    ) |> 
      bind_rows() |> 
      mutate(
        scale = data_list.tte$scale,
        cens_scale = data_list.tte$cens_scale,
        size = data_list.tte$size
      )
    
    beta_ci_frame_2 <- lapply(1:length(est_list.tte),
                            function(i) {
                              x = est_list.tte[[i]]
                              
                              ci_beta <- confint_fglm(x)
                              
                              bind_cols(
                                index = rep(i, times = length(times)),
                                time = times,
                                beta_t_real = beta_t_2,
                                beta_t_est = func_basis_0_2 %*% x$coef[8:9],
                                #cbind(func_basis_0, func_basis_0_2, func_basis_0_3) %*% 
                                #x$coef[(npred - sum(nfunc) + 1):npred],
                                ci_beta_l = rbind(ci_beta$value_2$lower),
                                ci_beta_u = rbind(ci_beta$value_2$upper)
                              )
                              
                            }
    ) |> 
      bind_rows() |> 
      mutate(
        scale = data_list.tte$scale,
        cens_scale = data_list.tte$cens_scale,
        size = data_list.tte$size
      )
    
    beta_ci_frame_3 <- lapply(1:length(est_list.tte),
                            function(i) {
                              x = est_list.tte[[i]]
                              
                              ci_beta <- confint_fglm(x)
                              
                              bind_cols(
                                index = rep(i, times = length(times)),
                                time = times,
                                beta_t_real = beta_t_3,
                                beta_t_est = func_basis_0_3 %*% x$coef[10],
                                #cbind(func_basis_0, func_basis_0_2, func_basis_0_3) %*% 
                                #x$coef[(npred - sum(nfunc) + 1):npred],
                                ci_beta_l = rbind(ci_beta$value_3$lower),
                                ci_beta_u = rbind(ci_beta$value_3$upper)
                              )
                              
                            }
    ) |> 
      bind_rows() |> 
      mutate(
        scale = data_list.tte$scale,
        cens_scale = data_list.tte$cens_scale,
        size = data_list.tte$size
      )
    
    theta_ci_frame_grid <- rbind(theta_ci_frame_grid, theta_ci_frame)
    beta_ci_frame_grid <- rbind(beta_ci_frame_grid, beta_ci_frame)
    beta_ci_frame_grid_2 <- rbind(beta_ci_frame_grid_2, beta_ci_frame_2)
    beta_ci_frame_grid_3 <- rbind(beta_ci_frame_grid_3, beta_ci_frame_3)
  }
  list(
    theta = theta_ci_frame_grid,
    beta = beta_ci_frame_grid,
    beta_2 = beta_ci_frame_grid_2,
    beta_3 = beta_ci_frame_grid_3
  )
}


ci_frame_grid <- calc_ci_frame_withsize(
  grid_est_list.bysize,
  grid_data_bysize
)

ci_frame_grid

theta_coverage <- ci_frame_grid$theta |> 
  mutate(covers = as.numeric(theta_real <= ci_theta_u & theta_real >= ci_theta_l)) |> 
  select(scale, cens_scale, size, index, param_num, covers) |> 
  print()

beta_t_coverage <- ci_frame_grid$beta |> 
  mutate(
    covers = as.numeric(beta_t_real >= ci_beta_l & 
                          beta_t_real <= ci_beta_u)
    # covers = sum(coverage) / length(coverage)
  ) |> 
  select(scale, cens_scale, size, index, param_num = time, covers) |> 
  print()

beta_t_coverage_2 <- ci_frame_grid$beta_2 |> 
  mutate(
    covers = as.numeric(beta_t_real >= ci_beta_l & 
                          beta_t_real <= ci_beta_u)
    # covers = sum(coverage) / length(coverage)
  ) |> 
  select(scale, cens_scale, size, index, param_num = time, covers) |> 
  print()

beta_t_coverage_3 <- ci_frame_grid$beta_3 |> 
  mutate(
    covers = as.numeric(beta_t_real >= ci_beta_l & 
                          beta_t_real <= ci_beta_u)
    # covers = sum(coverage) / length(coverage)
  ) |> 
  select(scale, cens_scale, size, index, param_num = time, covers) |> 
  print()

theta_coverage_summary <- theta_coverage |> 
  group_by(scale, cens_scale, size, param_num) |> 
  summarise(coverage_prob = mean(covers)) |> 
  print()

beta_t_coverage_summary <- beta_t_coverage |> 
  group_by(scale, cens_scale, size, index) |> 
  summarise(covers_all_t = as.numeric(sum(covers) == length(covers))) |> 
  group_by(scale, cens_scale, size) |> 
  summarise(coverage_prob = mean(covers_all_t)) |> 
  print()

beta_t_coverage_summary_2 <- beta_t_coverage_2 |> 
  group_by(scale, cens_scale, size, index) |> 
  summarise(covers_all_t = as.numeric(sum(covers) == length(covers))) |> 
  group_by(scale, cens_scale, size) |> 
  summarise(coverage_prob = mean(covers_all_t)) |> 
  print()

beta_t_coverage_summary_3 <- beta_t_coverage_3 |> 
  group_by(scale, cens_scale, size, index) |> 
  summarise(covers_all_t = as.numeric(sum(covers) == length(covers))) |> 
  group_by(scale, cens_scale, size) |> 
  summarise(coverage_prob = mean(covers_all_t)) |> 
  print()

bind_rows(
  theta_coverage_summary |> 
    pivot_wider(id_cols = c(param_num, size), names_from = scale, values_from = coverage_prob) |> 
    arrange(param_num, size) |> 
    select(-param_num),
  beta_t_coverage_summary |> 
    pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob),
  beta_t_coverage_summary_2 |> 
    pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob),
  beta_t_coverage_summary_3 |> 
    pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)
)

beta_t_coverage_summary |> 
  pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)

beta_t_coverage_summary_2 |> 
  pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)

beta_t_coverage_summary_3 |> 
  pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)

row_header = c("Intercept" = 3,
               "S1" = 3,
               "S2" = 3,
               "S3" = 3,
               "beta_t" = 3,
               "beta_t_2" = 3,
               "beta_t_3" = 3)
coverage_table.latex <- kable(
  bind_rows(
    theta_coverage_summary |> 
      pivot_wider(id_cols = c(param_num, size), names_from = scale, values_from = coverage_prob) |> 
      arrange(param_num, size) |> 
      select(-param_num),
    beta_t_coverage_summary |> 
      pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob),
    beta_t_coverage_summary_2 |> 
      pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob),
    beta_t_coverage_summary_3 |> 
      pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)
  ), 
  format = "latex",
  booktabs = TRUE, align = "c"#,
  # col.names = col_names
) |> 
  pack_rows(index = row_header) |> 
  add_header_above(c(" " = 1, labels_header$label))

coverage_table.latex
