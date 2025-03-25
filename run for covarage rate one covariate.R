calc_ci_frame_withsize <- function(est_list,
                                   data_list) {
  
  nfunc <- ncol(func_basis_0)
  npred <- ncol(func_basis_0) + 3 + 1
  n_theta <- length(scalar_beta_real) + 1
  
  theta_ci_frame_grid <- data.frame()
  beta_ci_frame_grid <- data.frame()
  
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
        log_lambda =  log(-log(1-cumu_baseline(my_pi, t0, scale, sim_shape))), #log(cumu_baseline(t0, scale, sim_shape)),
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
                                beta_t_est = func_basis_0 %*% 
                                  x$coef[(npred - nfunc + 1):npred],
                                ci_beta_l = ci_beta$value$lower,
                                ci_beta_u = ci_beta$value$upper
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
  }
  list(
    theta = theta_ci_frame_grid,
    beta = beta_ci_frame_grid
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

bind_rows(
  theta_coverage_summary |> 
    pivot_wider(id_cols = c(param_num, size), names_from = scale, values_from = coverage_prob) |> 
    arrange(param_num, size) |> 
    select(-param_num),
  beta_t_coverage_summary |> 
    pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)
)

beta_t_coverage_summary |> 
  pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)

row_header = c("Intercept" = 3,
               "S1" = 3,
               "S2" = 3,
               "S3" = 3,
               "beta_t" = 3)
coverage_table.latex <- kable(
  bind_rows(
    theta_coverage_summary |> 
      pivot_wider(id_cols = c(param_num, size), names_from = scale, values_from = coverage_prob) |> 
      arrange(param_num, size) |> 
      select(-param_num),
    beta_t_coverage_summary |> 
      pivot_wider(id_cols = size, names_from = scale, values_from = coverage_prob)
  ), 
  format = "latex",
  booktabs = TRUE, align = "c"#,
  # col.names = col_names
) |> 
  pack_rows(index = row_header) |> 
  add_header_above(c(" " = 1, labels_header$label))

coverage_table.latex

cat(coverage_table.latex, file = "/Users/zhengsijie/Documents/Postdoc/functional_regression_time_to_event_outcome/Censored-functional-GLM-main/coverage_sim.tex")
