
# Create functional basis
create_basis <- function(dim, times, type) {
  if (type == "fourier") {
    func_basis <- fourier(times, nbasis = dim)
  } else if (type == "sin") {
    suppressMessages(
      func_basis <- lapply(1:dim,
                           function(j) sqrt(2) * sin(pi * j * times)) |> 
        bind_cols() 
    )
    names(func_basis) <- paste0("sin", 1:dim)
    func_basis <- func_basis |> 
      as.matrix() 
  }
  return(func_basis)
}

# Input functional data with the times they are measured and ids. The number of 
# rows in ids and time should be the same as the total number of functional observations
# across the entire dataset in fdata_vals. 
# Calculate and output the varepsilon values per subject per functional dimension given 
# an orthonormal basis.
process_functional_data <- function(nsubj, #ids,
                                    fdata_time, 
                                    fdata_vals, 
                                    basis) {
  # nsubj = 
  ids = rep(1:nsubj, each = nrow(basis))
  
  data_wide <- bind_cols(id = ids,
                         time_scaled = fdata_time,
                         values = fdata_vals) %>% 
    pivot_wider(names_from = time_scaled,
                values_from = values) 
  suppressMessages(
    functional_preds <- map(colnames(basis),
                            function(x) {
                              working_data <- data_wide[, 2:ncol(data_wide)] * 
                                # basis[, x]
                                rep(basis[, x], each = nrow(data_wide))
                              bind_cols("id" = data_wide$id, 
                                        working_data) %>% 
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
  )
  
  
  names(functional_preds) <- c("id", colnames(basis))
  
  return(functional_preds)
  
}


assemble_final_design_matrix <- function(f_basis_list,
                                         scalar_design_matrix,
                                         functional_design_list) {
                                         # functional_design_matrix) {
  # accomodates multiple functional trajectories

  # Calculate functional predictors from bases
  f_pred_list <- lapply(1:length(f_basis_list),
                        function(i) {
                          name <- names(f_basis_list)[[i]]
                          # print(name)
                          series <- functional_design_list[[i]]
                          # print(series)
                          
                          # rename a column `value` if the `name` is not in the trajectory table
                          if (!(name %in% names(series))) {
                            series <- series |> 
                              rename(!!sym := value)
                          }
                          
                          
                          f_preds <- process_functional_data(
                            nrow(scalar_design_matrix),
                            series$time,
                            series[[name]],
                            f_basis_list[[i]])
                          colnames(f_preds) <- c("id",
                                                 paste0(name, "_",
                                                        colnames(f_preds[2:ncol(f_preds)]))
                          )
                          return(f_preds)
                        }
  )
  names(f_pred_list) <- names(f_basis_list)
  # combine all basis columns across functional predictors
  # f_basis_joined <- do.call(cbind, f_basis_list)
  
  if (length(f_pred_list) == 1) { # only one trajectory
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        f_pred_list[[1]] |> select(-any_of(c("id", "ID")))
      )
    )
  } else { # multiple trajectories
    X <- as.matrix(
      cbind(
        scalar_design_matrix,
        reduce(f_pred_list, left_join, by = "id") |> select(-any_of(c("id", "ID")))
      )
    )
    
  }
  
}


process_surv_outcomes <- function(surv_data,
                                  time_cutoff) {
  # surv_data should have cols: eventtime, status, cens_status
  observed_time_by_t0 <- pmin(surv_data$eventtime, time_cutoff)
  
  # weight_numerator <- as.numeric(observed_time_by_t0 <= time_cens)
  weight_numerator <- as.numeric(surv_data$eventtime <= time_cutoff) * 
    (1 - surv_data$cens_status) + as.numeric(surv_data$eventtime > time_cutoff)
  
  cbind(surv_data, 
        min_time = observed_time_by_t0,
        weight_numerator = weight_numerator)
}


bootstrap_resample <- function(working_data) {
  n <- length(unique(working_data$y$id))
  bootstrap_ids <- sample(unique(working_data$y$id), 
                          size = n, replace = TRUE)
  scalar_data <- cbind(
    intercept = rep(1, n),
    working_data$Z[bootstrap_ids, ] |> select(-ID)
  )
  functional_data <- working_data$X |> 
    pivot_wider(id_cols = ID, names_from = time, values_from = value) |> 
    slice(bootstrap_ids) |> 
    pivot_longer(-ID, names_to = "time", values_to = "value", 
                 names_transform = list(time = as.numeric))
  outcome_data <- working_data$y[bootstrap_ids, ]
  
  list(scalar_data = scalar_data,
       functional_data = functional_data,
       outcome_data = outcome_data)
}

# Adapted from:
# https://stackoverflow.com/questions/16357962/r-split-numeric-vector-at-position
split_vector_by_length <- function(x, pos) {
  pos <- cumsum(pos)+1
  stopifnot(max(pos) == length(x) +1)
  unname(split(x, cumsum(seq_along(x) %in% pos)))
}



split_matrix_by_length <- function(x, pos) {
  pos <- cumsum(pos)+1
  stopifnot(max(pos) == length(x) +1)
  unname(split(x, cumsum(seq_along(x) %in% pos)))
}


split_matrix_by_length <- function(mat, sizes) {
  
  # print(mat)
  stopifnot(nrow(mat) == ncol(mat), sum(sizes) == nrow(mat))  # Ensure square matrix and valid block sizes
  
  pos <- cumsum(sizes)  # Compute cumulative row/column positions
  start <- c(1, head(pos + 1, -1))  # Start indices for each block
  
  lapply(seq_along(sizes), function(i) {
    mat[start[i]:pos[i], start[i]:pos[i], drop = FALSE]
  })
}

# Splits a tibble by group while naming groups
# From: https://github.com/tidyverse/dplyr/issues/4223
named_group_split <- function(.tbl, ...) {
  grouped <- group_by(.tbl, ...)
  names <- rlang::inject(paste(!!!group_keys(grouped), sep = " / "))
  
  grouped %>% 
    group_split() %>% 
    rlang::set_names(names)
}
