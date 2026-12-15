cutest_manifest <- function() {
  min_n <- c(
    dixon3dq = 2L,
    arwhead = 2L,
    bdqrtic = 5L,
    curly10 = 1L,
    curly20 = 1L,
    curly30 = 1L,
    extrosnb = 2L,
    himmelbb = 2L,
    cosine = 2L,
    tointgss = 3L,
    sinquad = 2L,
    qing = 1L,
    msqrtbls = 9L,
    tointgor = 50L,
    broydn7d = 2L,
    dixmaanl = 3L
  )
  id <- names(min_n)
  fixed <- id %in% c("himmelbb", "tointgor")
  default_n <- ifelse(fixed, min_n, 100L)
  default_n[id == "dixmaanl"] <- 90L
  multiple <- rep(1L, length(id))
  multiple[id == "broydn7d"] <- 2L
  multiple[id == "dixmaanl"] <- 3L
  # MSQRTBLS checks for a perfect square when constructing x0.

  # For variable-size least squares, m = multiplier * n + offset.
  multiplier <- rep(NA_real_, length(id))
  multiplier[id %in% c("dixon3dq", "extrosnb", "qing", "msqrtbls")] <- 1
  multiplier[id == "bdqrtic"] <- 2
  offset <- ifelse(id == "bdqrtic", -8L, 0L)
  default_m <- as.integer(multiplier * default_n + offset)
  default_m[id == "himmelbb"] <- 1L

  default_only <- lapply(default_n, function(n) {
    reference_rule(source_configuration = list(n = n))
  })
  unavailable <- reference_rule(
    availability = "unavailable",
    reason = "no_stored_reference"
  )
  no_reference <- id %in% c("bdqrtic", "sinquad", "broydn7d")
  fmin <- rep(list(reference_rule()), length(id))
  limited <- startsWith(id, "curly") | id == "cosine"
  fmin[limited] <- default_only[limited]
  fmin[no_reference] <- list(unavailable)
  xmin <- default_only
  xmin[id == "himmelbb"] <- list(reference_rule())
  xmin[no_reference | id == "tointgor"] <- list(unavailable)

  data.frame(
    number = NA_integer_,
    name = id,
    title = toupper(id),
    n_kind = ifelse(fixed, "fixed", "variable"),
    n_default = default_n,
    n_min = unname(min_n),
    n_max = ifelse(fixed, min_n, Inf),
    n_multiple = multiple,
    m_kind = ifelse(
      id == "himmelbb",
      "fixed",
      ifelse(is.na(multiplier), "absent", "derived")
    ),
    m_default = default_m,
    m_n_multiplier = multiplier,
    m_n_offset = offset,
    m_gte_n = FALSE,
    fmin_reference = I(fmin),
    xmin_reference = I(xmin),
    stringsAsFactors = FALSE
  )
}
