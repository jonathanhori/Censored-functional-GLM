# AE3 Stage 1 only: original one-functional-covariate Setting 1 plus
# pointwise beta(s) summaries. This script deliberately does not use R_multiple
# and performs no cross-validation.

script_path <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_path)) {
  root <- dirname(normalizePath(sub("^--file=", "", script_path[[1]])))
} else {
  root <- normalizePath(getwd())
}
source(file.path(root, "R", "revision_helpers.R"))
load_single_function_dependencies(root)

# Original Setting 1 grid and constants.
n_rep <- as.integer(Sys.getenv("SIM_N_REP", "500"))
sizes <- as.integer(strsplit(Sys.getenv("SIM_SIZES", "500,1000,5000"), ",", fixed = TRUE)[[1]])
scales <- as.numeric(strsplit(Sys.getenv("SIM_SCALES", "0.02,0.1,0.3"), ",", fixed = TRUE)[[1]])
if (is.na(n_rep) || n_rep < 1L || anyNA(sizes) || any(sizes < 1L) ||
    anyNA(scales) || any(scales <= 0)) stop("Invalid simulation environment variables.")
cens_scale <- 0.05
p_sim <- 20L
p0 <- 3L
t0 <- 5
sim_shape <- 1.0
base_seed <- 20260820L
times <- seq(0, 1, by = 0.05)
representative_s <- c(0.25, 0.50, 0.75)

# Exactly the original Setting 1 truth: beta_j=1/j for j=1,2,3 and zero
# for j=4,...,20. beta_event preserves the original scalar coefficients.
functional_beta_true <- 1 / (1:p_sim)
functional_beta_true[(p0 + 1L):p_sim] <- 0
beta_event <- c(0.5, -0.2, 0.2, functional_beta_true)
basis_sim <- create_basis(p_sim, times, "sin")
rho_representative <- create_basis(p0, representative_s, "sin")
beta_true_grid <- as.vector(basis_sim %*% functional_beta_true)
beta_true_representative <- as.vector(rho_representative %*%
  functional_beta_true[seq_len(p0)])

out_root <- file.path(root, "outputs", "setting1")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

config_id <- function(n, scale) {
  paste0("n", n, "_scale", format(scale, scientific = FALSE, trim = TRUE))
}
rep_seed <- function(n, scale, r) {
  as.integer(base_seed + n * 10000L + round(scale * 100) * 100L + r)
}
is_completed_replication <- function(x) {
  is.list(x) && identical(as.integer(x$p_fit), p0) &&
    x$completion_status %in% c("success", "failed")
}
failure_record <- function(n, scale, r, seed, message) {
  list(configuration_id = config_id(n, scale), replication_id = r, seed = seed,
    n = n, scale = scale, censoring_scale = cens_scale, p_fit = p0,
    completion_status = "failed", error_message = message,
    times = times, representative_s = representative_s,
    beta_true_grid = beta_true_grid,
    beta_true_representative = beta_true_representative,
    cause1_event_rate = NA_real_, overall_event_rate = NA_real_, censoring_rate = NA_real_,
    coefficient_names = NA_character_, fitted_coefficients = NA_real_,
    fitted_functional_coefficients = NA_real_, Theta = NA,
    covariance_hat = NA, covariance_functional = NA,
    beta_hat_grid = rep(NA_real_, length(times)),
    beta_hat_representative = rep(NA_real_, length(representative_s)),
    model_se_representative = rep(NA_real_, length(representative_s)),
    ci_lower = rep(NA_real_, length(representative_s)),
    ci_upper = rep(NA_real_, length(representative_s)))
}

fit_one_replication <- function(n, scale, r) {
  seed <- rep_seed(n, scale, r)
  # generate_single_function_data reproduces Setting 1 generation with the local
  # sim_surv_outcomes helper from run_for_one_functional_data.R.
  dat <- generate_single_function_data(n, p_sim, times, basis_sim, beta_event,
    sim_shape, scale, cens_scale, t0, seed)
  fit <- fit_single_function_data(dat, dat$Z$ID, p0)
  if (!valid_single_function_fit(fit, p0))
    stop(if (inherits(fit, "error")) conditionMessage(fit) else "Invalid fitted object.")
  functional_indices <- (fit$dims$nscalar + 1L):nrow(fit$coef)
  if (length(functional_indices) != p0 || nrow(fit$coef) != fit$dims$nscalar + p0)
    stop("Coefficient-dimension mismatch for Setting 1 p0=3.")
  if (is.null(rownames(fit$coef)) || length(rownames(fit$coef)) != nrow(fit$coef))
    stop("Coefficient-name mismatch.")
  # Preserve the exact original Theta convention used by se_fglm().
  covariance_hat <- tryCatch(chol2inv(chol(fit$Theta)) / nrow(fit$fitdata$y),
    error = function(e) stop("Theta Cholesky/inversion failure: ", conditionMessage(e)))
  if (!is.matrix(covariance_hat) || any(!is.finite(covariance_hat)))
    stop("Non-finite or malformed covariance matrix.")
  covariance_functional <- covariance_hat[functional_indices, functional_indices, drop = FALSE]
  beta_functional_hat <- as.vector(fit$coef[functional_indices, , drop = FALSE])
  beta_hat_grid <- as.vector(fit$beta_t$beta)
  if (length(beta_hat_grid) != length(times) || any(!is.finite(beta_hat_grid)))
    stop("Non-finite or basis-dimension-mismatched beta_hat grid.")
  beta_hat_representative <- as.vector(rho_representative %*% beta_functional_hat)
  model_se_representative <- sqrt(pmax(0, diag(
    rho_representative %*% covariance_functional %*% t(rho_representative))))
  if (any(!is.finite(beta_hat_representative)) || any(!is.finite(model_se_representative)))
    stop("Non-finite pointwise estimate or model-based SE.")
  list(configuration_id = config_id(n, scale), replication_id = r, seed = seed,
    n = n, scale = scale, censoring_scale = cens_scale, p_fit = p0,
    completion_status = "success", error_message = NA_character_,
    times = times, representative_s = representative_s,
    beta_true_grid = beta_true_grid,
    beta_true_representative = beta_true_representative,
    cause1_event_rate = mean(dat$y$fstatus == 1),
    overall_event_rate = mean(dat$y$status),
    censoring_rate = mean(dat$y$cens_status),
    coefficient_names = rownames(fit$coef), fitted_coefficients = as.vector(fit$coef),
    fitted_functional_coefficients = beta_functional_hat,
    Theta = fit$Theta, covariance_hat = covariance_hat,
    covariance_functional = covariance_functional,
    beta_hat_grid = beta_hat_grid,
    beta_hat_representative = beta_hat_representative,
    model_se_representative = model_se_representative,
    ci_lower = beta_hat_representative - 1.96 * model_se_representative,
    ci_upper = beta_hat_representative + 1.96 * model_se_representative)
}

write_configuration_summaries <- function(results, n, scale, out_dir) {
  ordered <- results[order(as.integer(names(results)))]
  good <- Filter(function(x) identical(x$completion_status, "success"), ordered)
  failed <- Filter(function(x) identical(x$completion_status, "failed"), ordered)
  failures <- if (length(failed)) do.call(rbind, lapply(failed, function(x)
    data.frame(replication_id = x$replication_id, seed = x$seed,
      error_message = x$error_message, stringsAsFactors = FALSE))) else
    data.frame(replication_id = integer(), seed = integer(), error_message = character())
  write.csv(failures, file.path(out_dir, "AE3_setting1_failures.csv"), row.names = FALSE)
  rows <- lapply(seq_along(representative_s), function(j) {
    hats <- vapply(good, function(x) x$beta_hat_representative[j], numeric(1))
    ses <- vapply(good, function(x) x$model_se_representative[j], numeric(1))
    lower <- vapply(good, function(x) x$ci_lower[j], numeric(1))
    upper <- vapply(good, function(x) x$ci_upper[j], numeric(1))
    truth <- beta_true_representative[j]
    data.frame(n = n, scale = scale, censoring_scale = cens_scale, p_fit = p0,
      s = representative_s[j], beta_true = truth,
      mc_mean_beta_hat = if (length(hats)) mean(hats) else NA_real_,
      MSE = if (length(hats)) mean((hats - truth)^2) else NA_real_,
      absolute_Bias = if (length(hats)) abs(mean(hats) - truth) else NA_real_,
      empirical_SE = if (length(hats)) sqrt(mean((hats - mean(hats))^2)) else NA_real_,
      average_model_based_SE = if (length(ses)) mean(ses) else NA_real_,
      pointwise_95_coverage = if (length(hats)) mean(lower <= truth & truth <= upper) else NA_real_,
      successful_replications = length(good), failed_replications = length(failed))
  })
  summary <- do.call(rbind, rows)
  write.csv(summary, file.path(out_dir, "AE3_setting1_pointwise_summary.csv"), row.names = FALSE)
  summary
}

all_summaries <- list()
for (n in sizes) for (scale in scales) {
  out_dir <- file.path(out_root, config_id(n, scale))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  checkpoint <- file.path(out_dir, "AE3_setting1_replications.rds")
  results <- if (file.exists(checkpoint)) readRDS(checkpoint) else list()
  if (!is.list(results)) stop("Corrupted AE3 Setting 1 checkpoint: ", checkpoint)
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
      writeLines(conditionMessage(e), file.path(out_dir, "AE3_setting1_summary_error.txt"))
      warning("Summary failure for ", config_id(n, scale), ": ", conditionMessage(e))
      NULL
    })
}

combined <- Filter(Negate(is.null), all_summaries)
if (length(combined)) write.csv(do.call(rbind, combined),
  file.path(out_root, "AE3_setting1_all_pointwise_summaries.csv"), row.names = FALSE)
