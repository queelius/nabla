#' @title Dual Number Class for Automatic Differentiation
#' @description S4 class representing a dual number \eqn{a + b\varepsilon}
#'   where \eqn{\varepsilon^2 = 0}. The \code{value} slot holds the primal
#'   value and the \code{deriv} slot holds the tangent (derivative) component.
#'   Both slots accept \code{ANY} type to support nested duals for higher-order
#'   derivatives.
#' @slot value The primal (function) value. Numeric for first-order duals,
#'   or another dual for higher-order.
#' @slot deriv The tangent (derivative) component. Numeric for first-order
#'   duals, or another dual for higher-order.
#' @slot tag Internal label saying which differentiation this
#'   \eqn{\varepsilon} belongs to. Each evaluation of \code{\link{D}} or
#'   \code{\link{differentiate_n}} uses its own label, so that nested
#'   derivatives do not mix.
#' @exportClass dualr
setClass("dualr",
         slots = list(value = "ANY", deriv = "ANY", tag = "numeric"),
         prototype = list(tag = 0))

# -- Internal fast constructor -------------------------------------------------

.dual <- function(value, deriv, tag = 0) {
  new("dualr", value = value, deriv = deriv, tag = tag)
}

# -- Perturbation tags ---------------------------------------------------------
#
# Nested differentiation needs a separate epsilon for each derivative being
# taken. In D(function(x) x * D(function(z) x * z, 1), 2) the inner z and the
# captured outer x must not share one. A tag names the epsilon:
#
#   > 0   one evaluation of D() or differentiate_n(). Larger means started
#         later, so it is the inner derivative, and older duals are constants
#         with respect to it.
#   0     built with dual(). Joins whatever it is combined with, which lets a
#         hand-written rule dual(f(value(x)), df(value(x)) * deriv(x)) work
#         inside D().
#   -1    built with dual_variable() or dual_variable_n(). An independent
#         variable of its own whose place among running D() calls is unknown,
#         so combining it with one of theirs is an error.

.untagged <- 0
.manual_seed <- -1

.tags <- new.env(parent = emptyenv())
.tags$last <- 0

.new_tag <- function() {
  .tags$last <- .tags$last + 1
  .tags$last
}

.stop_mixed_seed <- function() {
  stop(errorCondition(
    paste("A dual_variable() was combined with the variable of a running D()",
          "or differentiate_n(), so their derivatives cannot be told apart.",
          "Take both derivatives with D() or differentiate_n()."),
    class = "nabla_mixed_perturbations", call = NULL
  ))
}

# Does x carry the epsilon named by `tag`? An older dual is a constant here.
.has_tag <- function(x, tag) {
  if (!is(x, "dualr")) return(FALSE)
  if (x@tag == .manual_seed) .stop_mixed_seed()
  x@tag == tag || x@tag == .untagged
}

# Apply a binary rule to duals whose tags differ, by rewriting both in terms of
# the newer epsilon.
.with_common_tag <- function(op, a, b) {
  tags <- c(a@tag, b@tag)
  if (any(tags == .manual_seed) && any(tags > 0)) .stop_mixed_seed()
  tag <- if (any(tags == .untagged)) sum(tags) else max(tags)
  op(.in_tag(a, tag), .in_tag(b, tag))
}

.in_tag <- function(x, tag) {
  if (x@tag == tag) x
  else if (x@tag == .untagged) .dual(x@value, x@deriv, tag)
  else .dual(x, 0, tag)
}

# -- Duals over vector data ----------------------------------------------------
#
# Arithmetic between a dual and a data vector leaves vectors inside the dual.
# Each innermost numeric then has either one value per observation or a shorter
# one that R would recycle, such as the 1 in the derivative of y + x.

.leaf_lengths <- function(x) {
  if (is(x, "dualr")) c(.leaf_lengths(x@value), .leaf_lengths(x@deriv))
  else length(x)
}

.dual_length <- function(x) {
  n <- .leaf_lengths(x)
  if (any(n == 0L)) 0L else max(n)
}

.map_leaves <- function(x, f) {
  if (is(x, "dualr")) {
    .dual(.map_leaves(x@value, f), .map_leaves(x@deriv, f), x@tag)
  } else {
    f(x)
  }
}

# One scalar dual (or number) per observation.
.dual_elements <- function(x) {
  n <- .dual_length(x)
  if (n == 1L) return(list(x))
  lapply(seq_len(n), function(i) {
    .map_leaves(x, function(leaf) leaf[(i - 1L) %% length(leaf) + 1L])
  })
}

# -- Constructors --------------------------------------------------------------

#' Create a dual number
#'
#' @param value The primal value (numeric or dual for nesting).
#' @param deriv The derivative component (numeric or dual for nesting).
#'   Defaults to 0.
#' @return A \code{dual} object.
#' @export
#' @examples
#' x <- dual(3, 1)
#' value(x)
#' deriv(x)
dual <- function(value, deriv = 0) {
  new("dualr", value = value, deriv = deriv)
}

#' Create a dual variable (derivative seed = 1)
#'
#' Convenience constructor for the independent variable when computing
#' derivatives. Sets \code{deriv = 1} so that the output's derivative slot
#' contains \eqn{df/dx}.
#'
#' A \code{dual_variable()} cannot be combined with the variable of a running
#' \code{\link{D}} or \code{\link{differentiate_n}}. That stops with an error,
#' because the two derivatives could not be told apart. Nest calls to
#' \code{D} instead.
#'
#' All \code{dual_variable()} objects share one perturbation, so seed one
#' variable at a time. They cannot be combined with the variable of a running
#' \code{\link{D}} or \code{\link{differentiate_n}}: that stops with an error,
#' because the two derivatives could not be told apart. Use \code{D} for both.
#'
#' @param x A numeric value.
#' @return A \code{dual} with \code{value = x} and \code{deriv = 1}.
#' @export
#' @examples
#' x <- dual_variable(2)
#' deriv(x^2)
dual_variable <- function(x) {
  .dual(x, 1, .manual_seed)
}

#' Create a dual constant (derivative seed = 0)
#'
#' Wraps a numeric value as a dual with zero derivative, representing a
#' constant with respect to the differentiation variable.
#'
#' @param x A numeric value.
#' @return A \code{dual} with \code{value = x} and \code{deriv = 0}.
#' @export
#' @examples
#' k <- dual_constant(5)
#' deriv(k)
dual_constant <- function(x) {
  .dual(x, 0)
}

# -- Generics and accessors ----------------------------------------------------

#' Extract the value (primal) part of a dual number
#'
#' @param d A \code{dual} object.
#' @return The value slot.
#' @export
#' @examples
#' value(dual(3, 1))
setGeneric("value", function(d) standardGeneric("value"))

#' @rdname value
#' @export
setMethod("value", "dualr", function(d) d@value)

#' @rdname value
#' @export
setMethod("value", "numeric", function(d) d)

#' Extract the derivative (tangent) part of a dual number
#'
#' @param d A \code{dual} object.
#' @return The deriv slot.
#' @export
#' @examples
#' deriv(dual(3, 1))
setGeneric("deriv", function(d) standardGeneric("deriv"))

#' @rdname deriv
#' @export
setMethod("deriv", "dualr", function(d) d@deriv)

#' @rdname deriv
#' @export
setMethod("deriv", "numeric", function(d) 0)

# -- Display -------------------------------------------------------------------

#' Display a dual number
#'
#' @param object A \code{dual} object.
#' @return Invisible \code{NULL}; called for side effect of printing.
#' @examples
#' x <- dual(3, 1)
#' x
#'
#' dv <- dual_vector(dual(1, 0), dual(2, 1))
#' dv
#'
#' @name dual-show
#' @aliases show,dualr-method show,dual_vector-method
NULL

#' @rdname dual-show
#' @export
setMethod("show", "dualr", function(object) {
  v <- format(object@value)
  d <- format(object@deriv)
  cat(sprintf("<dual: %s + %s*e>\n", v, d))
})

# -- Coercion -----------------------------------------------------------------

#' Coerce dual to numeric
#'
#' Extracts the primal value, discarding the derivative.
#'
#' @param x A \code{dual} object.
#' @param ... Ignored.
#' @return Numeric value.
#' @examples
#' x <- dual(3.14, 1)
#' as.numeric(x)
#'
#' @name dual-coerce
#' @aliases as.numeric,dualr-method
NULL

#' @rdname dual-coerce
#' @export
setMethod("as.numeric", "dualr", function(x, ...) {
  as.numeric(x@value)
})

# -- Predicate -----------------------------------------------------------------

#' Test whether an object is a dual number
#'
#' @param x An object.
#' @return Logical.
#' @examples
#' is_dual(dual(1, 0))
#' is_dual(42)
#' @export
is_dual <- function(x) {
  is(x, "dualr")
}

# -- is.numeric ----------------------------------------------------------------

#' Check if a dual number is numeric
#'
#' Returns \code{TRUE} for dual numbers so that defensive type checks pass.
#'
#' @param x A \code{dual} object.
#' @return \code{TRUE}.
#' @examples
#' is.numeric(dual(1, 0))
#'
#' @name dual-is-numeric
#' @aliases is.numeric,dualr-method
NULL

#' @rdname dual-is-numeric
#' @export
setMethod("is.numeric", "dualr", function(x) TRUE)

# -- c() method ----------------------------------------------------------------

#' Combine dual numbers into a dual_vector
#'
#' @param x A \code{dual} number.
#' @param ... Additional duals or numerics.
#' @param recursive Ignored.
#' @return A \code{dual_vector}.
#' @examples
#' x <- dual_variable(1)
#' y <- dual_variable(2)
#' dv <- c(x, y)
#' length(dv)
#'
#' @name dual-combine
#' @aliases c,dualr-method
NULL

#' @rdname dual-combine
#' @export
setMethod("c", "dualr", function(x, ..., recursive = FALSE) {
  args <- list(x, ...)
  args <- lapply(args, .as_dual)
  dual_vector(args)
})

# -- Internal helpers ----------------------------------------------------------

.as_dual <- function(x) {
  if (is(x, "dualr")) x else .dual(x, 0)
}

.dual_min <- function(a, b) if (a@value <= b@value) a else b
.dual_max <- function(a, b) if (a@value >= b@value) a else b

# -- Dual vector: a list-like container for multiple dual numbers ---------------

#' @title Dual Number Vector
#' @description A container for multiple dual numbers that supports indexing
#'   with \code{[} and \code{[[}, allowing log-likelihood functions to be
#'   written with \code{theta[1]}, \code{theta[2]} notation.
#' @slot .Data List of dual objects.
#' @exportClass dual_vector
setClass("dual_vector", contains = "list")

#' Create a vector of dual numbers
#'
#' Wraps a list of dual objects in a container that supports \code{[]} indexing
#' and \code{length()}, so that user functions can use natural
#' \code{theta[1]} notation.
#'
#' @param ... Dual objects, or a single list of dual objects.
#' @return A \code{dual_vector}.
#' @export
#' @examples
#' dv <- dual_vector(dual(1, 0), dual(2, 1))
#' length(dv)
#' value(dv[1])
dual_vector <- function(...) {
  args <- list(...)
  if (length(args) == 1L && is.list(args[[1L]]) && !is(args[[1L]], "dualr")) {
    args <- args[[1L]]
  }
  new("dual_vector", args)
}

#' Indexing and length for dual_vector
#'
#' @param x A \code{dual_vector}.
#' @param i Numeric index.
#' @param j,drop,...  Ignored (present for generic compatibility).
#' @return A single \code{dual} for scalar index; a \code{dual_vector} for
#'   vector index; an integer for \code{length}.
#' @examples
#' dv <- dual_vector(dual(10, 1), dual(20, 0), dual(30, 0))
#' value(dv[1])
#' length(dv)
#'
#' @name dual_vector-access
#' @aliases [,dual_vector,numeric-method length,dual_vector-method
NULL

#' @rdname dual_vector-access
#' @export
setMethod("[", signature(x = "dual_vector", i = "numeric"),
  function(x, i, j, ..., drop = TRUE) {
    if (length(i) == 1L) {
      x[[i]]
    } else {
      dual_vector(methods::callNextMethod())
    }
  }
)

#' @rdname dual_vector-access
#' @export
setMethod("length", "dual_vector", function(x) {
  length(x@.Data)
})

#' @rdname dual-show
#' @export
setMethod("show", "dual_vector", function(object) {
  cat(sprintf("<dual_vector: %d elements>\n", length(object)))
  for (i in seq_along(object@.Data)) {
    cat(sprintf("  [%d] ", i))
    show(object[[i]])
  }
})
