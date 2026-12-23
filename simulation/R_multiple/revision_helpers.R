# Shared helpers for the three-functional-covariate simulation setting.

load_multiple_function_dependencies <- function(root) {
  packages <- c(
    "dplyr", "tidyr", "purrr", "tibble", "pracma", "prodlim",
    "survival", "Matrix", "lava", "rlang"
  )
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) {
    stop("Install the following R packages: ", paste(missing, collapse = ", "))
  }
  invisible(lapply(packages, library, character.only = TRUE))
  source(file.path(root, "R_multiple", "model_methods.R"))
  source(file.path(root, "R_multiple", "data_methods.R"))
  source(file.path(root, "R_multiple", "sim_methods.R"))
  source(file.path(root, "R_multiple", "dgp_methods.R"))
}

generate_multiple_function_data <- function(
    n, p_sim, times, bases, beta, shape, scale, censor_scale, t0, seed) {
  set.seed(seed)
  functional_1 <- simulate_functional_dataset(n, p_sim, times, bases[[1]])
  functional_2 <- simulate_functional_dataset_2(n, p_sim, times, bases[[2]])
  functional_3 <- simulate_functional_dataset_3(n, p_sim, times, bases[[3]])
  scalar <- simulate_binomial_dataset(n)
  event_data <- cbind(
    scalar,
    functional_1$epsilon,
    functional_2$epsilon,
    functional_3$epsilon
  )
  colnames(event_data) <- make.names(colnames(event_data), unique = TRUE)
  event_data <- event_data |>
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
  list(
    X = list(functional_1$X, functional_2$X, functional_3$X),
    Z = scalar,
    y = outcome
  )
}

fit_multiple_function_data <- function(data, dimensions = c(3L, 2L, 1L)) {
  design <- cbind(
    intercept = rep(1, nrow(data$Z)),
    data$Z |> dplyr::select(-ID)
  )
  tryCatch(
    fit_cens_fglm.with_basis(
      scalar_design_matrix = design,
      functional_design_matrix = data$X,
      outcome_matrix = data$y,
      use_weights = TRUE,
      func_dim = dimensions,
      basis_type = rep("sin", length(dimensions)),
      verbose = FALSE
    ),
    error = function(e) e
  )
}

valid_multiple_function_fit <- function(fit, dimensions = c(3L, 2L, 1L)) {
  !inherits(fit, "error") &&
    is.matrix(fit$Theta) &&
    nrow(fit$Theta) == ncol(fit$Theta) &&
    all(is.finite(fit$Theta)) &&
    is.list(fit$dims) &&
    identical(as.integer(fit$dims$nfunc), as.integer(dimensions)) &&
    nrow(fit$coef) == fit$dims$nscalar + sum(dimensions)
}
