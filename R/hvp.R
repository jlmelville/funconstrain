# Reuse the small fixed-dimensional Hessians. Variable-dimensional factories
# supply direct products so the caller need not allocate an n by n matrix.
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

# BROYDN7D and DIXMAANL supply full upper diagonals, including zeros.
# At small sizes several terms can contribute to the same diagonal.
band_hessian <- function(bands) {
  h <- diag(bands$diagonal)
  for (b in bands$off) {
    i <- seq_along(b)
    j <- i + (nrow(h) - length(b))
    h[cbind(j, i)] <- h[cbind(i, j)] <- h[cbind(i, j)] + b
  }
  h
}

band_product <- function(bands, v) {
  out <- bands$diagonal * v
  for (b in bands$off) {
    i <- seq_along(b)
    j <- i + (length(v) - length(b))
    out[i] <- out[i] + b * v[j]
    out[j] <- out[j] + b * v[i]
  }
  out
}
