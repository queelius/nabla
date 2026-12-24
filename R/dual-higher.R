# Higher-order derivatives via nested dual numbers
#
# Seeding structure for order n:
#   n=0: just x (plain numeric)
#   n=1: dual(x, 1)
#   n=2: dual(dual(x, 1), dual(1, 0))
#   n=3: dual(dual(dual(x, 1), dual(1, 0)), dual(dual(1, 0), dual(0, 0)))

# =============================================================================
# Arbitrary-order constructors
# =============================================================================

#' Create a dual seeded for n-th order differentiation
#'
#' Recursively nests dual numbers to enable exact computation of
#' derivatives up to order \code{n}. The variable is seeded so that
#' after evaluating a function \code{f}, the k-th derivative can be
#' extracted with \code{deriv_n(result, k)}.
#'
#' @param x A numeric value at which to differentiate.
#' @param order A positive integer specifying the derivative order.
#' @return A (possibly nested) dual number.
#' @export
#' @examples
#' x <- dual_variable_n(2, order = 3)
#' r <- x^4
#' deriv_n(r, 3)
dual_variable_n <- function(x, order) {
  order <- as.integer(order)
  if (order < 0L) stop("order must be a non-negative integer")
  .seed_n(x, order, .manual_seed)
}

.seed_n <- function(x, order, tag, first = 1) {
  if (order == 0L) return(x)
  .dual(.seed_n(x, order - 1L, tag, first),
        .seed_n(first, order - 1L, tag, first = 0),
        tag)
}

#' Create a constant dual for n-th order differentiation
#'
#' Wraps a numeric value as a nested dual with all derivative components
#' zero, representing a constant with respect to the differentiation
#' variable at nesting depth \code{n}.
#'
#' @param x A numeric value.
#' @param order A non-negative integer specifying the nesting depth.
#' @return A (possibly nested) dual number with zero derivatives.
#' @export
#' @examples
#' k <- dual_constant_n(5, order = 3)
#' deriv_n(k, 1)
#' deriv_n(k, 2)
#' deriv_n(k, 3)
dual_constant_n <- function(x, order) {
  order <- as.integer(order)
  if (order < 0L) stop("order must be a non-negative integer")
  .seed_n(x, order, .untagged, first = 0)
}

# =============================================================================
# Extraction
# =============================================================================

#' Extract the k-th derivative from a nested dual result
#'
#' After evaluating a function on a dual created by
#' \code{\link{dual_variable_n}}, use \code{deriv_n} to extract any
#' derivative from 0 (the function value) up to the seeded order.
#'
#' @param d A (possibly nested) dual number, or a numeric.
#' @param k A non-negative integer: 0 for the function value, 1 for the
#'   first derivative, etc.
#' @return A numeric value.
#' @export
#' @examples
#' x <- dual_variable_n(1, order = 3)
#' r <- exp(x)
#' deriv_n(r, 0)
#' deriv_n(r, 1)
#' deriv_n(r, 2)
#' deriv_n(r, 3)
deriv_n <- function(d, k) {
  k <- as.integer(k)
  if (k < 0L) stop("k must be a non-negative integer")
  if (k == 0L) {
    while (is(d, "dualr")) d <- d@value
    return(d)
  }
  if (!is(d, "dualr")) return(0)
  deriv_n(d@deriv, k - 1L)
}

# deriv_n() for one differentiation only: an older dual is a constant here.
.deriv_n_of <- function(d, k, tag) {
  while (.has_tag(d, tag)) {
    d <- if (k > 0L) d@deriv else d@value
    k <- max(k - 1L, 0L)
  }
  if (k > 0L) 0 else d
}

# =============================================================================
# Convenience evaluator
# =============================================================================

#' Compute a function value and all derivatives up to order n
#'
#' Evaluates \code{f} at a dual variable seeded for order \code{n},
#' returning the function value and all derivatives from 1 to \code{n}.
#'
#' @param f A function of one numeric argument.
#' @param x A numeric value at which to differentiate.
#' @param order A positive integer: the maximum derivative order.
#' @return A named list with components \code{value}, \code{d1},
#'   \code{d2}, ..., \code{d<order>}.
#' @export
#' @examples
#' differentiate_n(sin, pi/4, order = 4)
differentiate_n <- function(f, x, order) {
  order <- as.integer(order)
  if (order < 1L) stop("order must be a positive integer")
  force(x)  # x may itself be a derivative, so evaluate it before tagging
  tag <- .new_tag()
  result <- f(.seed_n(x, order, tag))
  out <- list(value = .deriv_n_of(result, 0L, tag))
  for (k in seq_len(order)) {
    out[[paste0("d", k)]] <- .deriv_n_of(result, k, tag)
  }
  out
}
