# The fixed-dimensional problems have at most eleven parameters. Reuse
# their analytic Hessians. Variable-dimensional factories supply direct
# products so the caller need not allocate an n by n matrix.
fixed_problem <- function(...) {
  problem <- list(...)
  problem$hvp <- dense_hvp(problem$he)
  problem
}

dense_hvp <- function(he) {
  force(he)
  function(par, v) {
    v <- product_direction(par, v)
    as.vector(he(par) %*% v)
  }
}

product_direction <- function(par, v) {
  if (!is.numeric(par) || !is.null(dim(par))) {
    stop("par must be a numeric vector")
  }
  if (!is.numeric(v) || !is.null(dim(v)) || length(v) != length(par)) {
    stop("v must be a numeric vector of the same length as par")
  }
  promote_integer(v)
}
