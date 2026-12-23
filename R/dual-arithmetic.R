#' Arithmetic and comparison operators for dual numbers
#'
#' Implements arithmetic (\code{+}, \code{-}, \code{*}, \code{/}, \code{^}),
#' comparison (\code{==}, \code{!=}, \code{<}, \code{>}, \code{<=}, \code{>=}),
#' and logical (\code{&}, \code{|}) operators. Derivatives follow standard
#' calculus rules (sum, product, quotient, power, chain).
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
  val <- e1^e2@value
  drv <- if (.is_zero(e2@deriv)) 0 else val * log(e1) * e2@deriv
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
