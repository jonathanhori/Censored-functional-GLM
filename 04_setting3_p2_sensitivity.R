# Setting 3 sensitivity analysis with working dimension p = 2.

script_path <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_path)) {
  root <- dirname(normalizePath(sub("^--file=", "", script_path[[1]])))
} else {
  root <- normalizePath(getwd())
}
source(file.path(root, "R", "revision_helpers.R"))
load_single_function_dependencies(root)

n_rep <- as.integer(Sys.getenv("SIM_N_REP", "500"))
sizes <- as.integer(strsplit(Sys.getenv("SIM_SIZES", "500,1000,5000"), ",", fixed = TRUE)[[1]])
scales <- as.numeric(strsplit(Sys.getenv("SIM_SCALES", "0.02,0.1,0.3"), ",", fixed = TRUE)[[1]])
if (is.na(n_rep) || n_rep < 1L || anyNA(sizes) || any(sizes < 1L) ||
    anyNA(scales) || any(scales <= 0)) stop("Invalid simulation environment variables.")
cens_scale <- 0.05
p_sim <- 20L
t0 <- 5
sim_shape <- 1
base_seed <- 20260910L
times <- seq(0, 1, by = 0.05)
representative_s <- c(0.25, 0.50, 0.75)

# Fixed working sieve dimension for the revised Setting 3. This is not a
# true truncation level: the full 20-term truth retains a nonzero residual.
p_working <- function(n, scale) 2L
out_root <- file.path(root, "outputs", "setting3_p2_sensitivity")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

basis_full <- create_basis(p_sim, times, "sin")
beta_functional_true <- 1 / (1:p_sim)^2
beta_event <- c(0.5, -0.2, 0.2, beta_functional_true)
beta_true_grid <- as.vector(basis_full %*% beta_functional_true)
theta_truth <- c(alpha = NA_real_, theta_1 = 0.5, theta_2 = -0.2, theta_3 = 0.2)

config_id <- function(n, scale) {
  paste0("n", n, "_lambda", format(scale, scientific = FALSE, trim = TRUE))
}
rep_seed <- function(n, scale, r) {
  as.integer(base_seed + n * 10000L + round(scale * 100) * 100L + r)
}
alpha_truth <- function(scale) {
  # This is the local driver convention: cumu_baseline(my_pi, t, scale, shape)
  # equals my_pi * {1 - exp(-scale * t^shape)}.  We spell it out here because
  # R/model_methods.R defines another helper with the same name/signature.
  log(-log(1 - .9 * (1 - exp(-scale * t0^sim_shape))))
}
is_completed <- function(x, p) {
  is.list(x) && x$completion_status %in% c("success", "failed") &&
    identical(as.integer(x$p_working), as.integer(p))
}

fit_one_replication <- function(n, scale, p, r) {
  seed <- rep_seed(n, scale, r)
  dat <- generate_single_function_data(n, p_sim, times, basis_full, beta_event,
    sim_shape, scale, cens_scale, t0, seed)
  fit <- fit_single_function_data(dat, dat$Z$ID, p)
  if (!valid_single_function_fit(fit, p))
    stop(if (inherits(fit, "error")) conditionMessage(fit) else "Invalid fitted object.")

  covariance <- tryCatch(chol2inv(chol(fit$Theta)) / n,
    error = function(e) stop("Theta Cholesky/inversion failure: ", conditionMessage(e)))
  if (!is.matrix(covariance) || any(!is.finite(covariance)))
    stop("Non-finite or malformed covariance matrix.")
  n_scalar <- fit$dims$nscalar
  fidx <- (n_scalar + 1L):(n_scalar + p)
  if (nrow(fit$coef) != n_scalar + p || length(fidx) != p)
    stop("Coefficient-dimension mismatch for working sieve dimension.")
  if (is.null(rownames(fit$coef)) || length(rownames(fit$coef)) != nrow(fit$coef))
    stop("Coefficient-name mismatch.")

  beta_hat <- as.vector(fit$beta_t$beta)
  if (length(beta_hat) != length(times) || any(!is.finite(beta_hat)))
    stop("Non-finite or basis-dimension-mismatched beta_hat grid.")
  rho_rep <- create_basis(p, representative_s, "sin")
  beta_hat_rep <- as.vector(rho_rep %*% as.vector(fit$coef[fidx, , drop = FALSE]))
  if (length(beta_hat_rep) != length(representative_s) || any(!is.finite(beta_hat_rep)))
    stop("Invalid representative beta estimate.")
  ise <- pracma::trapz(times, (beta_hat - beta_true_grid)^2)
  if (!is.finite(ise)) stop("Non-finite ISE.")

  list(
    configuration_id = config_id(n, scale), replication_id = r, seed = seed,
    n = n, lambda = scale, censoring_scale = cens_scale, p_working = p,
    completion_status = "success", error_message = NA_character_,
    times = times, representative_s = representative_s,
    beta_true_full = beta_true_grid, n_scalar = n_scalar,
    cause1_event_rate = mean(dat$y$fstatus == 1),
    cause2_event_rate = mean(dat$y$fstatus == 2),
    censoring_noevent_rate = mean(dat$y$fstatus == 0),
    fitted_coefficient_names = rownames(fit$coef),
    fitted_coefficients = as.vector(fit$coef),
    fitted_functional_coefficients = as.vector(fit$coef[fidx, , drop = FALSE]),
    Theta = fit$Theta, covariance = covariance,
    beta_hat = beta_hat, beta_hat_representative = beta_hat_rep,
    ISE = ise
  )
}

scb_halfwidth <- function(x) {
  p <- x$p_working
  theta_inv <- chol2inv(chol(x$Theta))
  fidx <- x$n_scalar + seq_len(p)
  theta_kk <- chol2inv(chol(theta_inv[fidx, fidx, drop = FALSE]))
  decomp <- eigen(theta_kk, symmetric = TRUE)
  if (any(!is.finite(decomp$values)) || any(decomp$values <= 0))
    stop("Invalid SCB eigenvalues.")
  b <- create_basis(p, x$times, "sin")
  c1_alpha <- (p + sqrt(2 * p) * qnorm(0.95)) / x$n
  sqrt(c1_alpha * rowSums((b %*% decomp$vectors)^2 %*% diag(1 / decomp$values)))
}

metric_row <- function(n, lambda, quantity, s, truth, est, model_se = NULL,
                       coverage = NULL, n_failed = 0L) {
  m <- length(est)
  data.frame(
    setting = "Setting 3 revised", n = n, lambda = lambda, quantity = quantity,
    s = s, truth = truth, mean_estimate = mean(est),
    MSE = mean((est - truth)^2), Bias = abs(mean(est) - truth),
    EmpSE = sqrt(mean((est - mean(est))^2)),
    AvgModelSE = if (is.null(model_se)) NA_real_ else mean(model_se),
    CR = if (is.null(coverage)) NA_real_ else mean(coverage),
    n_success = m, n_failed = n_failed, stringsAsFactors = FALSE
  )
}

write_summaries <- function(results, n, lambda, p, out_dir) {
  ordered <- results[order(as.integer(names(results)))]
  good <- Filter(function(x) identical(x$completion_status, "success"), ordered)
  failed <- Filter(function(x) identical(x$completion_status, "failed"), ordered)
  failure_table <- if (length(failed)) do.call(rbind, lapply(failed, function(x) data.frame(
    replication_id = x$replication_id, seed = x$seed, error_message = x$error_message,
    stringsAsFactors = FALSE))) else data.frame(replication_id = integer(), seed = integer(), error_message = character())
  write.csv(failure_table, file.path(out_dir, "failures.csv"), row.names = FALSE)
  if (!length(good)) return(invisible(NULL))

  coef_mat <- do.call(rbind, lapply(good, `[[`, "fitted_coefficients"))
  covs <- lapply(good, `[[`, "covariance")
  rows <- list()
  scalar_truth <- c(alpha_truth(lambda), theta_truth[-1])
  scalar_names <- c("alpha", "theta_1", "theta_2", "theta_3")
  for (j in seq_along(scalar_names)) {
    est <- coef_mat[, j]
    se <- vapply(covs, function(v) sqrt(v[j, j]), numeric(1))
    rows[[length(rows) + 1L]] <- metric_row(n, lambda, scalar_names[j], NA_real_, scalar_truth[j], est,
      se, abs(est - scalar_truth[j]) <= 1.96 * se, length(failed))
  }
  for (j in seq_len(p)) {
    est <- vapply(good, function(x) x$fitted_functional_coefficients[j], numeric(1))
    rows[[length(rows) + 1L]] <- metric_row(n, lambda, paste0("beta_", j), NA_real_, 1 / j^2, est,
      NULL, NULL, length(failed))
  }
  for (j in seq_along(representative_s)) {
    s <- representative_s[j]
    truth <- beta_true_grid[match(s, times)]
    est <- vapply(good, function(x) x$beta_hat_representative[j], numeric(1))
    se <- vapply(seq_along(good), function(i) {
      x <- good[[i]]; fi <- x$n_scalar + seq_len(x$p_working)
      rho <- create_basis(x$p_working, s, "sin")
      sqrt(pmax(0, as.numeric(rho %*% x$covariance[fi, fi, drop = FALSE] %*% t(rho))))
    }, numeric(1))
    rows[[length(rows) + 1L]] <- metric_row(n, lambda, paste0("beta(", format(s, nsmall = 2), ")"), s,
      truth, est, se, abs(est - truth) <= 1.96 * se, length(failed))
  }
  bands <- lapply(good, scb_halfwidth)
  covered <- vapply(seq_along(good), function(i) all(abs(good[[i]]$beta_hat - beta_true_grid) <= bands[[i]]), logical(1))
  rows[[length(rows) + 1L]] <- data.frame(setting = "Setting 3 revised", n = n, lambda = lambda,
    quantity = "beta(s) (SCB)", s = NA_real_, truth = NA_real_, mean_estimate = NA_real_,
    MSE = NA_real_, Bias = NA_real_, EmpSE = NA_real_, AvgModelSE = NA_real_, CR = mean(covered),
    n_success = length(good), n_failed = length(failed), stringsAsFactors = FALSE)
  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(out_dir, "setting3_revised_summary.csv"), row.names = FALSE)

  beta_proj <- as.vector(create_basis(p, times, "sin") %*% (1 / (1:p)^2))
  truncation <- data.frame(n = n, lambda = lambda, p_working = p,
    sup_abs_full_minus_working = max(abs(beta_true_grid - beta_proj)),
    n_success = length(good), n_failed = length(failed))
  write.csv(truncation, file.path(out_dir, "truncation_residual_summary.csv"), row.names = FALSE)
  mise <- data.frame(n = n, lambda = lambda, p_working = p, MISE = mean(vapply(good, `[[`, numeric(1), "ISE")),
    n_success = length(good), n_failed = length(failed))
  write.csv(mise, file.path(out_dir, "mise_summary.csv"), row.names = FALSE)
  invisible(NULL)
}

for (n in sizes) for (lambda in scales) {
  p <- p_working(n, lambda)
  id <- config_id(n, lambda)
  out_dir <- file.path(out_root, id)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint <- file.path(out_dir, "replications.rds")
  results <- if (file.exists(checkpoint)) readRDS(checkpoint) else list()
  if (!is.list(results)) stop("Invalid checkpoint: ", checkpoint)
  for (r in seq_len(n_rep)) {
    key <- as.character(r)
    if (is_completed(results[[key]], p)) {
      cat("SKIP", id, "rep", r, "\n")
      next
    }
    cat("RUN", id, "rep", r, "of", n_rep, "p", p, "\n")
    started <- proc.time()[["elapsed"]]
    ans <- tryCatch(fit_one_replication(n, lambda, p, r), error = function(e) list(
      configuration_id = id, replication_id = r, seed = rep_seed(n, lambda, r), n = n,
      lambda = lambda, censoring_scale = cens_scale, p_working = p,
      completion_status = "failed", error_message = conditionMessage(e),
      times = times, representative_s = representative_s, beta_true_full = beta_true_grid,
      ISE = NA_real_))
    ans$runtime_seconds <- proc.time()[["elapsed"]] - started
    results[[key]] <- ans
    saveRDS(results, checkpoint)
    cat("DONE", id, "rep", r, ans$completion_status, "seconds", round(ans$runtime_seconds, 2), "\n")
  }
  write_summaries(results, n, lambda, p, out_dir)
}

# Combine completed configuration summaries for convenient review.
cfg_dirs <- list.dirs(out_root, recursive = FALSE, full.names = TRUE)
summary_files <- file.path(cfg_dirs, "setting3_revised_summary.csv")
if (all(file.exists(summary_files))) write.csv(do.call(rbind, lapply(summary_files, read.csv)),
  file.path(out_root, "setting3_revised_all_configurations_summary.csv"), row.names = FALSE)
mise_files <- file.path(cfg_dirs, "mise_summary.csv")
if (all(file.exists(mise_files))) write.csv(do.call(rbind, lapply(mise_files, read.csv)),
  file.path(out_root, "setting3_revised_all_configurations_mise.csv"), row.names = FALSE)
trunc_files <- file.path(cfg_dirs, "truncation_residual_summary.csv")
if (all(file.exists(trunc_files))) write.csv(do.call(rbind, lapply(trunc_files, read.csv)),
  file.path(out_root, "setting3_revised_all_configurations_truncation.csv"), row.names = FALSE)
