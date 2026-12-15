#' Discover funconstrain test problems
#'
#' By default, `funconstrain_catalog()` lists the 35 Moré--Garbow--Hillstrom
#' (MGH) problems in paper order. Use `collection = "cutest"` to browse the
#' selected CUTEst problems. Pass a name from either collection to
#' `funconstrain_problem()` to get a starting point and functions you can
#' pass to an optimizer.
#'
#' @param collection Either `"mgh"` (the default) or `"cutest"`.
#' @param name A single exact factory name from the `name` column of
#'   `funconstrain_catalog()`.
#' @param n Optional number of parameters. `NULL` uses the problem default.
#'   For [msqrtbls()] choose a perfect square of at least nine.
#'   For [broydn7d()] choose an even number and for [dixmaanl()] a
#'   multiple of three. [tointgor()] has exactly 50 parameters.
#' @param m Optional number of residuals. `NULL` uses the default for the
#'   chosen `n`. When `m_configurable` is `TRUE`, you can choose `m` within
#'   the range given in the problem's help. Otherwise an explicit `m` must match
#'   the fixed count or the count derived from `n`. Omit `m` when the
#'   catalogue lists `NA` for `m_default`.
#'
#' @return `funconstrain_catalog()` returns a data frame with one row per
#'   problem. The columns describe the problem and its default dimensions.
#'
#'   - `number` is the MGH paper number or `NA` for CUTEst.
#'   - `name` is the factory name to pass to `funconstrain_problem()`.
#'   - `title` is the problem title.
#'   - `n_kind` is either `"fixed"` or `"variable"`.
#'   - `n_default` is the default number of parameters.
#'   - `m_configurable` reports whether the factory accepts an `m` argument.
#'   - `m_default` is the residual count at `n_default`, or `NA` if undefined.
#'
#'   `funconstrain_problem()` returns a plain list with `fn`, `gr`, `he`, `fg`
#'   and `hvp` callbacks, a concrete numeric `x0` and metadata in `problem`,
#'   `configuration` and `reference`. Each parameter vector must have length
#'   `configuration$effective$n`. The Hessian-vector product `hvp(par, v)`
#'   also takes a numeric direction `v` of that length. It returns the
#'   product as a numeric vector. Variable-dimensional problems compute
#'   it without forming the Hessian.
#'
#'   `configuration` records normalized explicit requests under `requested`
#'   (omitted values remain `NULL`) and concrete integer values under
#'   `effective`. An undefined effective `m` is `NA_integer_`.
#'
#'   Each `fmin` and `xmin` reference record contains `value`, `status`,
#'   `reason`, and `source_configuration`. Status is one of `"applicable"`,
#'   `"not_applicable"`, `"unavailable"`, or `"unknown"`. A stored value is
#'   returned even when it is not applicable so that its documented source
#'   configuration remains inspectable. Unavailable values are `NULL`.
#'   Reasons currently distinguish documented applicability, a source
#'   configuration mismatch, no single stored minimizer, a missing reference
#'   (`"no_stored_reference"`, e.g. the location for [tointgor()]), and an
#'   unencoded applicability rule. In `source_configuration`, `n` and `m`
#'   are exact values, `_min` and `_max` suffixes are inclusive bounds,
#'   and an omitted component applies to every package-supported value.
#'
#'   An applicable reference matches the chosen dimensions. Stored values can
#'   be rounded. Evaluate the gradient at the solver's own result when checking
#'   convergence.
#'
#' @examples
#' catalog <- funconstrain_catalog()
#' catalog[c(1, 20, 35), ]
#' funconstrain_catalog(collection = "cutest")
#' quadratic <- funconstrain_problem("dixon3dq", n = 4)
#' quadratic$fg(quadratic$x0)
#'
#' fixed <- funconstrain_problem("rosen")
#' fixed$fn(fixed$x0)
#'
#' variable_n <- funconstrain_problem("chebyquad", n = 10)
#' length(variable_n$x0)
#' direction <- seq_along(variable_n$x0)
#' variable_n$hvp(variable_n$x0, direction)
#'
#' configurable_m <- funconstrain_problem("jenn_samp", m = 20)
#' configurable_m$configuration$effective
#'
#' different_references <- funconstrain_problem("ex_rosen", n = 4)
#' different_references$reference$fmin$status
#' different_references$reference$xmin$status
#'
#' @references
#' Moré, J. J., Garbow, B. S., & Hillstrom, K. E. (1981).
#' Testing unconstrained optimization software.
#' *ACM Transactions on Mathematical Software (TOMS)*, *7*(1), 17-41.
#' <https://doi.org/10.1145/355934.355936>
#'
#' @export
funconstrain_catalog <- function(collection = "mgh") {
  if (
    !is.character(collection) ||
      length(collection) != 1L ||
      !collection %in% c("mgh", "cutest")
  ) {
    stop('collection must be "mgh" or "cutest"')
  }
  manifest <- if (collection == "mgh") {
    funconstrain_problem_manifest()
  } else {
    cutest_manifest()
  }

  data.frame(
    number = manifest$number,
    name = manifest$name,
    title = manifest$title,
    n_kind = manifest$n_kind,
    n_default = manifest$n_default,
    m_configurable = manifest$m_kind == "configurable",
    m_default = manifest$m_default,
    stringsAsFactors = FALSE
  )
}

#' @rdname funconstrain_catalog
#' @export
funconstrain_problem <- function(name, n = NULL, m = NULL) {
  spec <- find_problem_spec(name)
  requested_n <- if (is.null(n)) NULL else resolve_n(n, spec)
  effective_n <- if (is.null(requested_n)) spec$n_default else requested_n
  requested_m <- if (is.null(m)) NULL else resolve_m(m, effective_n, spec)
  effective_m <- if (is.null(requested_m)) {
    default_m(effective_n, spec)
  } else {
    requested_m
  }

  validate_m_n_relationship(effective_m, effective_n, spec)

  factory <- get(
    spec$name,
    envir = environment(funconstrain_problem),
    inherits = FALSE
  )
  testfun <- if (spec$m_kind == "configurable") {
    factory(m = effective_m)
  } else {
    factory()
  }
  x0 <- if (is.function(testfun$x0)) testfun$x0(effective_n) else testfun$x0
  validate_resolved_x0(x0, effective_n, spec$title)

  list(
    fn = pin_problem_callback(testfun$fn, effective_n, spec$title),
    gr = pin_problem_callback(testfun$gr, effective_n, spec$title),
    he = pin_problem_callback(testfun$he, effective_n, spec$title),
    fg = pin_problem_callback(testfun$fg, effective_n, spec$title),
    x0 = x0,
    problem = list(
      number = spec$number,
      name = spec$name,
      title = spec$title
    ),
    configuration = list(
      requested = list(n = requested_n, m = requested_m),
      effective = list(n = effective_n, m = effective_m)
    ),
    reference = list(
      fmin = resolve_reference_record(
        testfun$fmin,
        spec$fmin_reference[[1L]],
        effective_n,
        effective_m
      ),
      xmin = resolve_reference_record(
        testfun$xmin,
        spec$xmin_reference[[1L]],
        effective_n,
        effective_m
      )
    ),
    hvp = pin_problem_callback(
      testfun$hvp,
      effective_n,
      spec$title,
      product = TRUE
    )
  )
}

find_problem_spec <- function(name) {
  valid_name <- is.character(name) &&
    length(name) == 1L &&
    !is.na(name) &&
    nzchar(name)
  if (!valid_name) {
    stop("name must be a single non-missing character string")
  }

  manifest <- funconstrain_problem_manifest()
  index <- match(name, manifest$name)
  if (is.na(index)) {
    manifest <- cutest_manifest()
    index <- match(name, manifest$name)
  }
  if (is.na(index)) {
    stop(
      "Unknown funconstrain problem '",
      name,
      "'; use an exact name from funconstrain_catalog() or ",
      "funconstrain_catalog(\"cutest\")"
    )
  }

  manifest[index, , drop = FALSE]
}

resolve_n <- function(n, spec) {
  validate_resolver_dimension(
    n,
    problem = spec$title,
    min = spec$n_min,
    max = spec$n_max,
    multiple = spec$n_multiple,
    label = "n"
  )
}

resolve_m <- function(m, n, spec) {
  if (spec$m_kind == "absent") {
    stop(spec$title, ": m is undefined for this problem")
  }
  if (spec$m_kind == "configurable") {
    return(validate_resolver_dimension(
      m,
      problem = spec$title,
      min = spec$m_min,
      max = spec$m_max,
      multiple = spec$m_multiple,
      label = "m"
    ))
  }

  expected <- default_m(n, spec)
  validate_resolver_dimension(
    m,
    problem = spec$title,
    min = expected,
    max = expected,
    label = "m"
  )
}

default_m <- function(n, spec) {
  if (!is.na(spec$m_n_multiplier)) {
    value <- spec$m_n_multiplier * n + spec$m_n_offset
    return(validate_resolver_dimension(
      value,
      problem = spec$title,
      min = value,
      max = value,
      label = "m"
    ))
  }

  as.integer(spec$m_default)
}

validate_resolver_dimension <- function(
  value,
  problem,
  min,
  max,
  multiple = 1L,
  label
) {
  value <- validate_dimension(
    value,
    problem = problem,
    min = min,
    max = max,
    multiple = multiple,
    label = label
  )
  if (value > .Machine$integer.max) {
    stop(problem, ": ", label, " exceeds the maximum supported value")
  }

  as.integer(value)
}

validate_m_n_relationship <- function(m, n, spec) {
  if (spec$m_gte_n && m < n) {
    stop(spec$title, ": m must be greater than or equal to n")
  }
}

validate_resolved_x0 <- function(x0, n, problem) {
  valid <- is.numeric(x0) &&
    !is.complex(x0) &&
    length(x0) == n &&
    length(x0) > 0L &&
    all(is.finite(x0))
  if (!valid) {
    stop(
      "The resolved starting point for ",
      problem,
      " must be a finite numeric vector of length ",
      n
    )
  }

  invisible(x0)
}

pin_problem_callback <- function(callback, n, problem, product = FALSE) {
  force(callback)
  force(n)
  force(problem)

  check_length <- function(par) {
    if (length(par) != n) {
      stop(
        problem,
        ": resolved callbacks require a parameter vector of length ",
        n
      )
    }
  }
  if (product) {
    return(function(par, v) {
      check_length(par)
      callback(par, v)
    })
  }
  function(par) {
    check_length(par)
    callback(par)
  }
}

resolve_reference_record <- function(value, rule, n, m) {
  source_configuration <- rule$source_configuration
  if (rule$availability == "unavailable") {
    return(list(
      value = NULL,
      status = "unavailable",
      reason = rule$reason,
      source_configuration = source_configuration
    ))
  }
  if (rule$availability == "unknown") {
    return(list(
      value = value,
      status = "unknown",
      reason = rule$reason,
      source_configuration = source_configuration
    ))
  }

  applicable <- reference_config_applies(source_configuration, n, m)
  list(
    value = value,
    status = if (applicable) "applicable" else "not_applicable",
    reason = if (applicable) {
      "documented_applicability"
    } else {
      "source_configuration_mismatch"
    },
    source_configuration = source_configuration
  )
}

reference_config_applies <- function(configuration, n, m) {
  if (length(configuration) == 0L) {
    return(TRUE)
  }

  current <- list(n = n, m = m)
  checks <- vapply(
    names(configuration),
    function(rule_name) {
      value <- configuration[[rule_name]]
      if (rule_name %in% c("n", "m")) {
        return(current[[rule_name]] == value)
      }

      component <- substr(rule_name, 1L, 1L)
      if (endsWith(rule_name, "_min")) {
        return(current[[component]] >= value)
      }
      if (endsWith(rule_name, "_max")) {
        return(current[[component]] <= value)
      }

      stop("Unknown reference configuration rule: ", rule_name)
    },
    logical(1L)
  )

  all(checks)
}
