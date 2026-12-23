# D() used inside a function that is itself being differentiated. If the two
# derivatives share one epsilon, the answers are finite and wrong
# (perturbation confusion).

test_that("an inner D treats the captured outer variable as a constant", {
  # d/dx [x * d/dz (x + z)] = 1
  expect_equal(D(function(x) x[1] * D(function(z) x[1] + z[1], 1), 1), 1)
  # d/dx [x * d/dz (x * z)] = 2x
  expect_equal(D(function(x) x[1] * D(function(z) x[1] * z[1], 1), 3), 6)
  # d/dx [x * d/dy (y * d/dz (x y z^2))] = 8xyz
  expect_equal(
    D(function(x) x[1] * D(function(y) y[1] *
      D(function(z) x[1] * y[1] * z[1]^2, 3), 2), 5),
    8 * 5 * 2 * 3
  )
})

test_that("nested D agrees with the chain rule for each two-argument operation", {
  ops <- list(`+`, `-`, `*`, `/`, `^`, `%%`, atan2, lbeta, beta,
              function(a, b) sum(a, b, a * b), function(a, b) max(a, b)^2)
  x0 <- 2.3; z0 <- 1.6
  for (op in ops) {
    # Mixed partial of op, as a cross derivative and as an ordinary Hessian
    mixed <- hessian(function(v) op(v[1], v[2]), c(x0, z0))[1, 2]
    expect_equal(as.vector(
      D(function(x) D(function(z) op(x[1], z[1]), z0), x0)), mixed)
    expect_equal(as.vector(
      D(function(z) D(function(x) op(x[1], z[1]), x0), z0)), mixed)
  }
})

test_that("the inner derivative can be taken at a point that depends on x", {
  # d/dx [x * g'(x^2)] for g(z) = x z^3 is d/dx [3 x^6] = 18 x^5
  f <- function(x) x[1] * D(function(z) x[1] * z[1]^3, x[1]^2)
  expect_equal(f(2), 3 * 2^6)
  expect_equal(D(f, 2), 18 * 2^5)
  # Gradient of a squared gradient norm: h = (2 x1 + 2 x2, x2)
  penalty <- function(x) {
    h <- D(function(z) x[1] * z[1]^2 + x[2] * z[1] * z[2], c(1, 2))
    h[1]^2 + h[2]^2
  }
  expect_equal(D(penalty, c(3, 4)), c(56, 64))
})

test_that("differentiate_n and D can be nested in either order", {
  # d^2/dx^2 [x * d/dz (x^2 z)] = 6x
  outer <- differentiate_n(function(x) x * D(function(z) x^2 * z[1], 1), 2, 2)
  expect_equal(outer$value, 8)
  expect_equal(as.numeric(outer$d2), 12)
  # d/dx [x * d/dz (x z)] = 2x
  expect_equal(
    D(function(x) x[1] * differentiate_n(function(z) x[1] * z, 1, 1)$d1, 3), 6)
})

test_that("a dual_variable() mixed into a running D is an error, not a number", {
  h <- function(x) D(function(a) x * a[1]^2, 3)
  expect_equal(h(5), 30)
  expect_error(h(dual_variable(5)), class = "nabla_mixed_perturbations")
  expect_error(h(dual_variable_n(5, 2)), class = "nabla_mixed_perturbations")
})

test_that("hand-written rules built with dual() still work under D", {
  p <- function(x) {
    if (is_dual(x)) dual(p(value(x)), d(value(x)) * deriv(x)) else pnorm(x)
  }
  d <- function(x) exp(-x^2 / 2) / sqrt(2 * pi)
  expect_equal(D(function(x) p(x[1]), 1), dnorm(1))
  # (x p)'' = 2 d - x^2 d, which is dnorm(1) at x = 1
  expect_equal(as.vector(D(function(x) x[1] * p(x[1]), 1, order = 2)), dnorm(1))
})
