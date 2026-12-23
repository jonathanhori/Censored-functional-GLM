# Shared helpers for the one-functional-covariate simulation settings.

load_single_function_dependencies <- function(root) {
  packages <- c(
    "dplyr", "tidyr", "purrr", "tibble", "pracma", "prodlim",
    "survival", "Matrix", "lava", "rlang"
  )
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install the following R packages: ", paste(missing, collapse = ", "))
  }
  invisible(lapply(packages, library, character.only = TRUE))
  source(file.path(root, "R", "model_methods.R"))
  source(file.path(root, "R", "data_methods.R"))
  source(file.path(root, "R", "sim_methods.R"))
  source(file.path(root, "R", "dgp_methods.R"))
}

generate_single_function_data <- function(
    n, p_sim, times, basis, beta, shape, scale, censor_scale, t0, seed) {
  set.seed(seed)
  functional <- simulate_functional_dataset(n, p_sim, times, basis)
  scalar <- simulate_binomial_dataset(n)
  event_data <- cbind(scalar, functional$epsilon) |>
    dplyr::select(-dplyr::any_of(c("id", "ID")))
  outcome <- sim_surv_outcomes(
    my_pi = 0.9,
    beta1 = beta,
    beta2 = -beta,
    data = event_data,
    shape = shape,
    scale = scale,
    cens_exp_rate = censor_scale,
    time_cutoff = t0
  ) |>
    process_surv_outcomes(time_cutoff = t0)
  list(X = functional$X, Z = scalar, y = outcome)
}

fit_single_function_data <- function(data, ids, p_fit) {
  scalar <- data$Z[data$Z$ID %in% ids, , drop = FALSE]
  design <- cbind(
    intercept = rep(1, nrow(scalar)),
    scalar |> dplyr::select(-ID)
  )
  functional <- data$X[data$X$ID %in% ids, , drop = FALSE]
  outcome <- data$y[data$y$id %in% ids, , drop = FALSE]
  tryCatch(
    fit_cens_fglm.with_basis(
      scalar_design_matrix = design,
      functional_design_matrix = functional,
      outcome_matrix = outcome,
      use_weights = TRUE,
      func_dim = p_fit,
      basis_type = "sin",
      calc_covar = TRUE
    ),
    error = function(e) e
  )
}

valid_single_function_fit <- function(fit, p_fit) {
  !inherits(fit, "error") &&
    is.matrix(fit$Theta) &&
    all(is.finite(fit$Theta)) &&
    nrow(fit$coef) == fit$dims$nscalar + p_fit
}
