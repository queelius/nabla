test_that("constant zero powers have zero derivatives at the origin", {
  expect_equal(D(function(x) x[1]^0, 0), 0)
  expect_equal(D(function(x) x[1]^dual_constant(0), 0), 0)
  expect_equal(deriv(0^dual_constant(2)), 0)
})

test_that("polynomial derivatives terminate at zero without NaN", {
  expect_equal(as.vector(D(function(x) x[1]^2, 0, order = 2)), 2)
  expect_equal(as.vector(D(function(x) x[1]^2, 0, order = 3)), 0)
  expect_equal(as.vector(D(function(x) x[1]^3, 0, order = 4)), 0)
  expect_equal(as.vector(D(function(x) x[1]^4, 0, order = 4)), 24)
})

test_that("zero first derivatives retain higher-order exponent curvature", {
  expect_equal(as.vector(D(function(x) 2^(x[1]^2), 0, order = 2)),
               2 * log(2))
  expect_equal(as.vector(D(function(x) (x[1] + 2)^(x[1]^2),
                          0, order = 2)), 2 * log(2))
})

test_that("scalar cumulative extrema preserve derivatives", {
  expect_equal(D(function(x) cummax(x[1]^2), 2), 4)
  expect_equal(D(function(x) cummin(x[1]^2), 2), 4)
  expect_equal(as.vector(D(function(x) cummax(x[1]^2), 2, order = 2)), 2)
  expect_equal(as.vector(D(function(x) cummin(x[1]^2), 2, order = 2)), 2)
  expect_error(cummax(dual(c(1, 2), c(1, 1))), "scalar")
  expect_error(cummin(dual(c(1, 2), c(1, 1))), "scalar")
  expect_error(cummax(dual(dual(c(1, 2), 0), 1)), "scalar")
})

test_that("a data value of zero adds nothing to derivatives in the exponent", {
  # 0 * log(0) is NaN in R. The limit of y^k * log(y)^m at y = 0 is 0 for k > 0.
  scaled <- function(y) function(p) sum((y / p[2])^p[1])
  split <- function(y) function(p) sum(y^p[1] / p[2]^p[1])
  with_zero <- c(0, 1, 2)
  expect_equal(gradient(scaled(with_zero), c(1.5, 2)),
               gradient(scaled(c(1, 2)), c(1.5, 2)))
  for (order in 2:3) {
    expect_equal(D(scaled(with_zero), c(3.5, 2), order = order),
                 D(scaled(c(1, 2)), c(3.5, 2), order = order))
    expect_equal(D(split(with_zero), c(0.4, 2), order = order),
                 D(split(c(1, 2)), c(0.4, 2), order = order))
  }
})

test_that("powers of a zero parameter are finite only where the limit is", {
  power <- function(p) p[2]^p[1]
  expect_equal(hessian(power, c(2.5, 0)), matrix(0, 2, 2))
  # d2/dk du of u^k is u^(k - 1) * (1 + k * log(u)), which is -Inf at k = 1
  expect_equal(hessian(power, c(1, 0))[1, 2], -Inf)
  for (k in c(0, -1)) {
    expect_false(is.finite(D(function(p) 0^p[1], k)))
    expect_false(is.finite(gradient(power, c(k, 0))[1]))
    expect_false(is.finite(hessian(power, c(k, 0))[1, 1]))
  }
})
