# AE3 Stage 2 only: original three-functional-covariate Setting 2 plus
# pointwise summaries for beta_1(s), beta_2(s), and beta_3(s). No CV.

script_path <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_path)) {
  root <- dirname(normalizePath(sub("^--file=", "", script_path[[1]])))
} else {
  root <- normalizePath(getwd())
}
source(file.path(root, "R_multiple", "revision_helpers.R"))
load_multiple_function_dependencies(root)

# Approved formal grid; the DGP and fitting constants reproduce Setting 2.
n_rep <- as.integer(Sys.getenv("SIM_N_REP", "500"))
sizes <- as.integer(strsplit(Sys.getenv("SIM_SIZES", "500,1000,5000"), ",", fixed = TRUE)[[1]])
scales <- as.numeric(strsplit(Sys.getenv("SIM_SCALES", "0.02,0.1,0.3"), ",", fixed = TRUE)[[1]])
if (is.na(n_rep) || n_rep < 1L || anyNA(sizes) || any(sizes < 1L) ||
    anyNA(scales) || any(scales <= 0)) stop("Invalid simulation environment variables.")
cens_scale <- 0.05
p_sim <- 20L
func_dim <- c(3L, 2L, 1L)
t0 <- 5
sim_shape <- 1.0
base_seed <- 20260821L
times <- seq(0, 1, by = 0.05)
representative_s <- c(0.25, 0.50, 0.75)

# Exact Setting-2 coefficient sequences and scalar coefficients.
beta1_true_coef <- c(1, 1 / 2, 1 / 3, rep(0, p_sim - 3L))
beta2_true_coef <- c(0.5, 0.5, rep(0, p_sim - 2L))
beta3_true_coef <- c(1, rep(0, p_sim - 1L))
beta_event <- c(0.5, -0.2, 0.2, beta1_true_coef, beta2_true_coef, beta3_true_coef)
bases_sim <- replicate(3L, create_basis(p_sim, times, "sin"), simplify = FALSE)
bases_representative <- lapply(func_dim, create_basis, times = representative_s, type = "sin")
beta_true_grid <- list(
  beta_1 = as.vector(bases_sim[[1]] %*% beta1_true_coef),
  beta_2 = as.vector(bases_sim[[2]] %*% beta2_true_coef),
  beta_3 = as.vector(bases_sim[[3]] %*% beta3_true_coef)
)
beta_true_representative <- list(
  beta_1 = as.vector(bases_representative[[1]] %*% beta1_true_coef[seq_len(func_dim[1])]),
  beta_2 = as.vector(bases_representative[[2]] %*% beta2_true_coef[seq_len(func_dim[2])]),
  beta_3 = as.vector(bases_representative[[3]] %*% beta3_true_coef[seq_len(func_dim[3])])
)

out_root <- file.path(root, "outputs", "setting2")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

config_id <- function(n, scale) {
  paste0("n", n, "_scale", format(scale, scientific = FALSE, trim = TRUE))
}
rep_seed <- function(n, scale, r) {
  as.integer(base_seed + n * 10000L + round(scale * 100) * 100L + r)
}
is_completed_replication <- function(x) {
  is.list(x) && identical(as.integer(x$func_dim), func_dim) &&
    x$completion_status %in% c("success", "failed")
}
failure_record <- function(n, scale, r, seed, message) {
  list(configuration_id = config_id(n, scale), replication_id = r, seed = seed,
    n = n, scale = scale, censoring_scale = cens_scale, func_dim = func_dim,
    completion_status = "failed", error_message = message,
    times = times, representative_s = representative_s,
    beta_true_grid = beta_true_grid, beta_true_representative = beta_true_representative,
    cause1_event_rate = NA_real_, overall_event_rate = NA_real_, censoring_rate = NA_real_,
    coefficient_names = NA_character_, fitted_coefficients = NA_real_, Theta = NA,
    covariance_hat = NA, functional_blocks = NULL, covariance_blocks = NULL,
    beta_hat_grid = NULL, beta_hat_representative = NULL,
    model_se_representative = NULL, ci_lower = NULL, ci_upper = NULL)
}

fit_one_replication <- function(n, scale, r) {
  seed <- rep_seed(n, scale, r)
  # Uses all original Setting-2 trajectory simulators (SD 1/j, 1/sqrt(j), 1)
  # and the local competing-risk generator extracted from the reference driver.
  dat <- generate_multiple_function_data(n, p_sim, times, bases_sim, beta_event,
    sim_shape, scale, cens_scale, t0, seed)
  fit <- fit_multiple_function_data(dat, func_dim)
  if (!valid_multiple_function_fit(fit, func_dim))
    stop(if (inherits(fit, "error")) conditionMessage(fit) else "Invalid fitted object.")
  nscalar <- fit$dims$nscalar
  if (!is.finite(nscalar) || nscalar < 1L || nrow(fit$coef) != nscalar + sum(func_dim))
    stop("Coefficient-dimension mismatch.")
  coefficient_names <- rownames(fit$coef)
  if (is.null(coefficient_names) || length(coefficient_names) != nrow(fit$coef))
    stop("Coefficient-name mismatch.")
  covariance_hat <- tryCatch(chol2inv(chol(fit$Theta)) / nrow(fit$fitdata$y),
    error = function(e) stop("Theta Cholesky/inversion failure: ", conditionMessage(e)))
  if (!is.matrix(covariance_hat) || any(!is.finite(covariance_hat)) ||
      nrow(covariance_hat) != nrow(fit$coef) || ncol(covariance_hat) != nrow(fit$coef))
    stop("Non-finite or dimension-mismatched covariance matrix.")
  ends <- nscalar + cumsum(func_dim)
  starts <- c(nscalar + 1L, head(ends + 1L, -1L))
  blocks <- Map(function(a, b) a:b, starts, ends)
  if (!identical(vapply(blocks, length, integer(1)), func_dim))
    stop("Functional-block extraction mismatch.")
  coefficient_blocks <- lapply(blocks, function(i) as.vector(fit$coef[i, , drop = FALSE]))
  covariance_blocks <- lapply(blocks, function(i) covariance_hat[i, i, drop = FALSE])
  beta_hat_representative <- Map(function(rho, coef) as.vector(rho %*% coef),
    bases_representative, coefficient_blocks)
  model_se_representative <- Map(function(rho, covar)
    sqrt(pmax(0, diag(rho %*% covar %*% t(rho)))),
    bases_representative, covariance_blocks)
  if (any(!is.finite(unlist(beta_hat_representative))) ||
      any(!is.finite(unlist(model_se_representative))))
    stop("Non-finite pointwise estimate or pointwise SE.")
  beta_hat_grid <- Map(function(dim, coef) as.vector(create_basis(dim, times, "sin") %*% coef),
    func_dim, coefficient_blocks)
  if (any(!is.finite(unlist(beta_hat_grid)))) stop("Non-finite reconstructed beta grid.")
  names(coefficient_blocks) <- names(covariance_blocks) <- names(beta_hat_grid) <-
    names(beta_hat_representative) <- names(model_se_representative) <-
    c("beta_1", "beta_2", "beta_3")
  list(configuration_id = config_id(n, scale), replication_id = r, seed = seed,
    n = n, scale = scale, censoring_scale = cens_scale, func_dim = func_dim,
    completion_status = "success", error_message = NA_character_,
    times = times, representative_s = representative_s,
    beta_true_grid = beta_true_grid, beta_true_representative = beta_true_representative,
    cause1_event_rate = mean(dat$y$fstatus == 1),
    overall_event_rate = mean(dat$y$status), censoring_rate = mean(dat$y$cens_status),
    coefficient_names = coefficient_names, fitted_coefficients = as.vector(fit$coef),
    Theta = fit$Theta, covariance_hat = covariance_hat,
    functional_blocks = coefficient_blocks, covariance_blocks = covariance_blocks,
    beta_hat_grid = beta_hat_grid, beta_hat_representative = beta_hat_representative,
    model_se_representative = model_se_representative,
    ci_lower = Map(function(h, se) h - 1.96 * se, beta_hat_representative, model_se_representative),
    ci_upper = Map(function(h, se) h + 1.96 * se, beta_hat_representative, model_se_representative))
}

write_configuration_summaries <- function(results, n, scale, out_dir) {
  ordered <- results[order(as.integer(names(results)))]
  good <- Filter(function(x) identical(x$completion_status, "success"), ordered)
  failed <- Filter(function(x) identical(x$completion_status, "failed"), ordered)
  failures <- if (length(failed)) do.call(rbind, lapply(failed, function(x)
    data.frame(replication_id = x$replication_id, seed = x$seed,
      error_message = x$error_message, stringsAsFactors = FALSE))) else
    data.frame(replication_id = integer(), seed = integer(), error_message = character())
  write.csv(failures, file.path(out_dir, "AE3_setting2_failures.csv"), row.names = FALSE)
  rows <- list(); row_id <- 0L
  for (k in seq_along(func_dim)) for (j in seq_along(representative_s)) {
    label <- paste0("beta_", k)
    hats <- vapply(good, function(x) x$beta_hat_representative[[label]][j], numeric(1))
    ses <- vapply(good, function(x) x$model_se_representative[[label]][j], numeric(1))
    lower <- vapply(good, function(x) x$ci_lower[[label]][j], numeric(1))
    upper <- vapply(good, function(x) x$ci_upper[[label]][j], numeric(1))
    truth <- beta_true_representative[[label]][j]
    row_id <- row_id + 1L
    rows[[row_id]] <- data.frame(n = n, scale = scale, censoring_scale = cens_scale,
      functional_coefficient = label, fitted_dimension = func_dim[k],
      s_location = representative_s[j], beta_true = truth,
      mc_mean_beta_hat = if (length(hats)) mean(hats) else NA_real_,
      MSE = if (length(hats)) mean((hats - truth)^2) else NA_real_,
      absolute_Bias = if (length(hats)) abs(mean(hats) - truth) else NA_real_,
      empirical_SE = if (length(hats)) sqrt(mean((hats - mean(hats))^2)) else NA_real_,
      average_model_based_SE = if (length(ses)) mean(ses) else NA_real_,
      pointwise_95_coverage = if (length(hats)) mean(lower <= truth & truth <= upper) else NA_real_,
      successful_replications = length(good), failed_replications = length(failed))
  }
  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(out_dir, "AE3_setting2_pointwise_summary.csv"), row.names = FALSE)
  summary
}

all_summaries <- list()
for (n in sizes) for (scale in scales) {
  out_dir <- file.path(out_root, config_id(n, scale))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint <- file.path(out_dir, "AE3_setting2_replications.rds")
  results <- if (file.exists(checkpoint)) readRDS(checkpoint) else list()
  if (!is.list(results)) stop("Corrupted AE3 Setting-2 checkpoint: ", checkpoint)
  for (r in seq_len(n_rep)) {
    key <- as.character(r)
    if (is_completed_replication(results[[key]])) {
      cat("SKIP", config_id(n, scale), "rep", r, "\n")
      next
    }
    seed <- rep_seed(n, scale, r)
    cat("RUN", config_id(n, scale), "rep", r, "of", n_rep, "\n")
    started <- proc.time()[["elapsed"]]
    result <- tryCatch(fit_one_replication(n, scale, r),
      error = function(e) failure_record(n, scale, r, seed, conditionMessage(e)))
    result$runtime_seconds <- proc.time()[["elapsed"]] - started
    results[[key]] <- result
    saveRDS(results, checkpoint) # Always checkpoint success or failure.
    cat("DONE", config_id(n, scale), "rep", r, result$completion_status,
      "seconds", round(result$runtime_seconds, 2), "\n")
  }
  all_summaries[[config_id(n, scale)]] <- tryCatch(
    write_configuration_summaries(results, n, scale, out_dir),
    error = function(e) {
      writeLines(conditionMessage(e), file.path(out_dir, "AE3_setting2_summary_error.txt"))
      warning("Summary failure for ", config_id(n, scale), ": ", conditionMessage(e))
      NULL
    })
}
combined <- Filter(Negate(is.null), all_summaries)
if (length(combined)) write.csv(do.call(rbind, combined),
  file.path(out_root, "AE3_setting2_all_pointwise_summaries.csv"), row.names = FALSE)
