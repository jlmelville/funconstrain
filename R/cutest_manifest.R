cutest_manifest <- function() {
  default_n <- 100L
  default_only <- reference_rule(source_configuration = list(n = default_n))
  unavailable <- reference_rule(
    availability = "unavailable",
    reason = "no_stored_reference"
  )
  names <- c(
    "dixon3dq",
    "arwhead",
    "bdqrtic",
    "curly10",
    "curly20",
    "curly30",
    "extrosnb"
  )
  # A defined residual count is multiplier * n + offset.
  multiplier <- c(1, NA, 2, NA, NA, NA, 1)
  offset <- c(0L, NA, -8L, NA, NA, NA, 0L)
  data.frame(
    number = NA_integer_,
    name = names,
    title = toupper(names),
    n_kind = "variable",
    n_default = default_n,
    n_min = c(2L, 2L, 5L, 1L, 1L, 1L, 2L),
    n_max = Inf,
    n_multiple = 1L,
    m_kind = ifelse(is.na(multiplier), "absent", "derived"),
    m_default = as.integer(multiplier * default_n + offset),
    m_n_multiplier = multiplier,
    m_n_offset = offset,
    m_gte_n = FALSE,
    fmin_reference = I(list(
      reference_rule(),
      reference_rule(),
      unavailable,
      default_only,
      default_only,
      default_only,
      reference_rule()
    )),
    xmin_reference = I(list(
      default_only,
      default_only,
      unavailable,
      default_only,
      default_only,
      default_only,
      default_only
    )),
    stringsAsFactors = FALSE
  )
}
