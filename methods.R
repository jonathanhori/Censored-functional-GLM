


# Create functional basis
create_basis <- function(dim, times, type) {
  if (type == "fourier") {
    func_basis <- fourier(times, nbasis = dim)
  }
  return(func_basis)
}