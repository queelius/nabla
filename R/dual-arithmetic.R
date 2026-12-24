#' Arithmetic and comparison operators for dual numbers
#'
#' Implements arithmetic (\code{+}, \code{-}, \code{*}, \code{/}, \code{^}),
#' comparison (\code{==}, \code{!=}, \code{<}, \code{>}, \code{<=}, \code{>=}),
#' and logical (\code{&}, \code{|}) operators. Derivatives follow standard
#' calculus rules (sum, product, quotient, power, chain).
#'
#' @section Powers of zero:
#' \code{0^k} has derivative 0 with respect to \code{k} at every order when
#' \code{k > 0}, so a data value of 0 can be raised to a power that is being
#' estimated. At \code{k <= 0} there is no finite derivative, and the result is
#' infinite or \code{NaN}. If the base is itself a dual, one that is 0 and has
#' derivative 0 is taken to be constant when the exponent is being
#' differentiated.
#'
#' Derivatives with respect to the base can still be \code{NaN} at 0. For
#' \code{(y / x[2])^x[1]} with \code{y = 0}, this happens in the gradient when
#' the exponent is below 1 and in the Hessian when it is below 2. Write
#' \code{y^x[1] / x[2]^x[1]} instead, which has no such problem.
#'
#' @param e1,e2 Dual or numeric operands.
#' @param x A dual number (for unary \code{!}).
#' @return A \code{dual} for arithmetic ops; logical for comparisons.
#'
#' @examples
#' x <- dual_variable(3)
#' y <- dual_variable(4)
#'
#' value(x + y)
#' deriv(x * x)
#' value(x^2)
#' deriv(x^2)
#'
#' x < y
#' x == y
#'
#' # A zero in the data and an unknown exponent
#' D(function(x) sum(c(0, 1, 2)^x[1]), 1.5)
#'
#' @name dual-arithmetic
#' @aliases Ops,dualr,dualr-method Ops,dualr,numeric-method Ops,numeric,dualr-method
NULL

# -- Internal helper -----------------------------------------------------------

.is_zero <- function(x) {
  if (identical(x, 0)) return(TRUE)
  if (is(x, "dualr")) return(.is_zero(x@value) && .is_zero(x@deriv))
  if (is.numeric(x)) return(isTRUE(length(x) == 1L && x == 0))
  FALSE
}

# -- Powers of zero ------------------------------------------------------------
#
# Differentiating u^k with respect to k multiplies it by log(u). At u = 0 that is
# 0 * -Inf, which R evaluates to NaN. The limit is 0 for k > 0, because u^k goes
# to 0 faster than any power of log(u) grows. For k <= 0 there is no finite
# derivative, and the infinite value is left as it is.

.has_zero_power <- function(u, k) {
  any(.primal(u) == 0 & .primal(k) > 0, na.rm = TRUE)
}

# u^k * log(u)^m with that limit at u = 0. Either argument may be a dual.
.pow_log <- function(u, k, m) {
  if (m == 0) return(u^k)
  if (!is(u, "dualr") && !is(k, "dualr")) {
    out <- u^k * log(u)^m
    out[which(u == 0 & k > 0)] <- 0
    return(out)
  }
  if (!is(u, "dualr")) {
    return(.dual(.pow_log(u, k@value, m),
                 .pow_log(u, k@value, m + 1) * k@deriv, k@tag))
  }
  if (!is(k, "dualr")) k <- .dual(k, 0, u@tag)
  if (u@tag != k@tag) {
    return(.with_common_tag(function(u, k) .pow_log(u, k, m), u, k))
  }
  .dual(.pow_log(u@value, k@value, m), .pow_log_deriv(u, k, m), u@tag)
}

# Derivative of u^k * log(u)^m for duals u and k with the same tag.
.pow_log_deriv <- function(u, k, m) {
  v <- u@value
  p <- k@value
  slope <- p * .pow_log(v, p - 1, m)
  if (m > 0) slope <- slope + m * .pow_log(v, p - 1, m - 1)
  through_base <- slope * u@deriv
  if (.is_zero(k@deriv)) return(through_base)
  # The slope is infinite at 0 for an exponent below 1. A base that does not
  # change contributes nothing, even then.
  .zero_where(through_base, .all_zero(u@deriv)) +
    .pow_log(v, p, m + 1) * k@deriv
}

# Which observations of x are 0 in every component?
.all_zero <- function(x) {
  if (is(x, "dualr")) .all_zero(x@value) & .all_zero(x@deriv) else x == 0
}

.zero_where <- function(x, at) {
  if (!any(at, na.rm = TRUE)) return(x)
  n <- max(.dual_length(x), length(at))
  at <- which(rep_len(at, n))
  .map_leaves(x, function(leaf) {
    if (length(leaf) != n) leaf <- rep_len(leaf, n)
    leaf[at] <- 0
    leaf
  })
}

# =============================================================================
# Per-operation methods for the 5 hot-path arithmetic operators
# Each has 3 type combos: (dualr,dualr), (dualr,numeric), (numeric,dualr)
# =============================================================================

# -- Addition -----------------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("+", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  if (e1@tag != e2@tag) return(.with_common_tag(`+`, e1, e2))
  .dual(e1@value + e2@value, e1@deriv + e2@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("+", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  .dual(e1@value + e2, e1@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("+", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  .dual(e1 + e2@value, e2@deriv, e2@tag)
})

# -- Subtraction --------------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("-", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  if (e1@tag != e2@tag) return(.with_common_tag(`-`, e1, e2))
  .dual(e1@value - e2@value, e1@deriv - e2@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("-", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  .dual(e1@value - e2, e1@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("-", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  .dual(e1 - e2@value, -e2@deriv, e2@tag)
})

# -- Multiplication -----------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("*", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  if (e1@tag != e2@tag) return(.with_common_tag(`*`, e1, e2))
  v1 <- e1@value; v2 <- e2@value
  .dual(v1 * v2, v1 * e2@deriv + v2 * e1@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("*", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  .dual(e1@value * e2, e1@deriv * e2, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("*", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  .dual(e1 * e2@value, e1 * e2@deriv, e2@tag)
})

# -- Division -----------------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("/", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  if (e1@tag != e2@tag) return(.with_common_tag(`/`, e1, e2))
  # Written without v2 * v2, which underflows or overflows before v1 / v2 does.
  v2 <- e2@value
  q <- e1@value / v2
  .dual(q, (e1@deriv - q * e2@deriv) / v2, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("/", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  .dual(e1@value / e2, e1@deriv / e2, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("/", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  v2 <- e2@value
  q <- e1 / v2
  .dual(q, -(q * e2@deriv) / v2, e2@tag)
})

# -- Power --------------------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("^", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  if (e1@tag != e2@tag) return(.with_common_tag(`^`, e1, e2))
  v1 <- e1@value; d1 <- e1@deriv
  v2 <- e2@value; d2 <- e2@deriv
  val <- v1^v2
  is_d1_zero <- .is_zero(d1)
  is_d2_zero <- .is_zero(d2)
  if (is_d2_zero) {
    # A constant zero exponent is constant even at a zero base. Avoid
    # evaluating 0 * 0^(-1), including at inner levels of nested duals.
    drv <- if (.is_zero(v2)) 0 else v2 * v1^(v2 - 1) * d1
  } else if (.has_zero_power(v1, v2)) {
    drv <- .pow_log_deriv(e1, e2, 0)
  } else if (is_d1_zero) {
    drv <- val * log(v1) * d2
  } else {
    drv <- val * (d2 * log(v1) + v2 * d1 / v1)
  }
  .dual(val, drv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("^", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  v1 <- e1@value
  drv <- if (.is_zero(e2)) 0 else e2 * v1^(e2 - 1) * e1@deriv
  .dual(v1^e2, drv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("^", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  v2 <- e2@value; d2 <- e2@deriv
  val <- e1^v2
  drv <- if (.is_zero(d2)) 0
         else if (.has_zero_power(e1, v2)) .pow_log(e1, v2, 1) * d2
         else val * log(e1) * d2
  .dual(val, drv, e2@tag)
})

# =============================================================================
# Ops group generic fallback for remaining operators
# Handles: %%, %/%, ==, !=, <, >, <=, >=, &, |
# =============================================================================

.ops_value_only <- function(v1, v2, generic) {
  switch(generic,
    "==" = v1 == v2, "!=" = v1 != v2,
    "<"  = v1 <  v2, ">"  = v1 >  v2,
    "<=" = v1 <= v2, ">=" = v1 >= v2,
    "&"  = v1 &  v2, "|"  = v1 |  v2,
    NULL
  )
}

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "dualr", e2 = "dualr"), function(e1, e2) {
  r <- .ops_value_only(e1@value, e2@value, .Generic)
  if (!is.null(r)) return(r)
  if (e1@tag != e2@tag) {
    return(.with_common_tag(match.fun(.Generic), e1, e2))
  }
  # e1 %% e2 is e1 - e2 * (e1 %/% e2), and e1 %/% e2 is piecewise constant.
  v1 <- e1@value; v2 <- e2@value
  switch(.Generic,
    "%%"  = .dual(v1 %% v2, e1@deriv - e2@deriv * (v1 %/% v2), e1@tag),
    "%/%" = .dual(v1 %/% v2, 0, e1@tag),
    stop(sprintf("operator '%s' not implemented for dual numbers", .Generic))
  )
})

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "dualr", e2 = "numeric"), function(e1, e2) {
  r <- .ops_value_only(e1@value, e2, .Generic)
  if (!is.null(r)) return(r)
  switch(.Generic,
    "%%"  = .dual(e1@value %% e2, e1@deriv, e1@tag),
    "%/%" = .dual(e1@value %/% e2, 0, e1@tag),
    stop(sprintf("operator '%s' not implemented for dual numbers", .Generic))
  )
})

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "numeric", e2 = "dualr"), function(e1, e2) {
  r <- .ops_value_only(e1, e2@value, .Generic)
  if (!is.null(r)) return(r)
  v2 <- e2@value
  switch(.Generic,
    "%%"  = .dual(e1 %% v2, -(e2@deriv * (e1 %/% v2)), e2@tag),
    "%/%" = .dual(e1 %/% v2, 0, e2@tag),
    stop(sprintf("operator '%s' not implemented for dual numbers", .Generic))
  )
})

# -- One-element dual_vector ---------------------------------------------------
# D(f, x) at a dual x of length one gives a dual_vector of length one. Treat it
# as a number in arithmetic, as R does with a numeric vector of length one.

.only_element <- function(x) {
  if (!is(x, "dual_vector")) return(x)
  if (length(x) != 1L) {
    stop("Arithmetic on a dual_vector needs one element at a time, as in x[1]")
  }
  x[[1L]]
}

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "dual_vector", e2 = "ANY"), function(e1, e2) {
  op <- match.fun(.Generic)
  if (missing(e2)) op(.only_element(e1)) else op(.only_element(e1), e2)
})

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "ANY", e2 = "dual_vector"), function(e1, e2) {
  match.fun(.Generic)(e1, .only_element(e2))
})

#' @rdname dual-arithmetic
#' @export
setMethod("Ops", signature(e1 = "dual_vector", e2 = "dual_vector"),
  function(e1, e2) {
    match.fun(.Generic)(.only_element(e1), .only_element(e2))
  }
)

# -- Unary operators -----------------------------------------------------------

#' @rdname dual-arithmetic
#' @export
setMethod("+", signature(e1 = "dualr", e2 = "missing"), function(e1, e2) e1)

#' @rdname dual-arithmetic
#' @export
setMethod("-", signature(e1 = "dualr", e2 = "missing"), function(e1, e2) {
  .dual(-e1@value, -e1@deriv, e1@tag)
})

#' @rdname dual-arithmetic
#' @export
setMethod("!", signature(x = "dualr"), function(x) !x@value)

# -- Summary group generic (sum, prod, min, max, range, any, all) -------------

#' Summary group generic for dual numbers
#'
#' Implements \code{sum}, \code{prod}, \code{min}, \code{max}, \code{range},
#' \code{any}, and \code{all} for dual numbers. A dual that holds one value
#' per observation, such as \code{(y - x[1])^2} for a data vector \code{y}, is
#' reduced over the observations, so \code{sum((y - x[1])^2)} works inside
#' \code{\link{D}}. The first argument must be the dual: \code{max(x, 0)} works,
#' \code{max(0, x)} is an error in base R.
#'
#' @param x A dual number.
#' @param ... Additional dual or numeric values.
#' @param na.rm Logical; ignored (present for generic compatibility).
#' @return A \code{dual} for sum/prod/min/max; a \code{dual_vector} for range;
#'   logical for any/all.
#'
#' @examples
#' x <- dual_variable(2)
#' y <- dual_variable(5)
#' value(sum(x, y))
#' value(prod(x, y))
#'
#' # Derivative of a sum over data: -2 * sum(y - m)
#' y <- c(1, 2, 6)
#' D(function(m) sum((y - m[1])^2), 0)
#'
#' @name dual-summary
#' @aliases Summary,dualr-method length,dualr-method
NULL

#' @rdname dual-summary
#' @export
setMethod("Summary", "dualr", function(x, ..., na.rm = FALSE) {
  args <- list(x, ...)

  switch(.Generic,
    "sum"   = Reduce(`+`, lapply(args, .dual_sum)),
    "prod"  = Reduce(`*`, .scalar_duals(args)),
    "min"   = Reduce(.dual_min, .scalar_duals(args)),
    "max"   = Reduce(.dual_max, .scalar_duals(args)),
    "range" = {
      elements <- .scalar_duals(args)
      dual_vector(list(Reduce(.dual_min, elements),
                       Reduce(.dual_max, elements)))
    },
    "any" = any(vapply(args, function(a) as.logical(if (is(a, "dualr")) a@value else a), logical(1))),
    "all" = all(vapply(args, function(a) as.logical(if (is(a, "dualr")) a@value else a), logical(1))),
    stop(sprintf("Summary function '%s' not implemented for dual numbers", .Generic))
  )
})

#' @rdname dual-summary
#' @return \code{length} gives the number of observations the dual holds, which
#'   is 1 for an ordinary scalar dual.
#' @export
setMethod("length", "dualr", function(x) .dual_length(x))

.dual_sum <- function(x) {
  n <- .dual_length(x)
  .map_leaves(x, function(leaf) sum(rep_len(leaf, n)))
}

# All observations of all arguments, as a list of scalar duals.
.scalar_duals <- function(args) {
  lapply(unlist(lapply(args, .dual_elements), recursive = FALSE), .as_dual)
}
