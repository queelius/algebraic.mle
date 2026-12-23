test_that("numerical_fim matches exact information at any scale", {
  x <- qweibull(ppoints(200), 2)
  exact <- function(k, b, x) {
    w <- (x / b)^k
    l <- log(x / b)
    kb <- -length(x) / b + sum(w) / b + k / b * sum(w * l)
    matrix(c(length(x) / k^2 + sum(w * l^2), -kb, -kb,
             -length(x) * k / b^2 + k * (k + 1) / b^2 * sum(w)), 2)
  }
  for (unit in c(1e-6, 1, 1e6)) {
    y <- x * unit
    info <- numerical_fim(
      function(p) sum(dweibull(y, p[1], p[2], log = TRUE)), c(2, unit))
    expect_equal(info, exact(2, unit, y), tolerance = 1e-4)
  }
  far <- qlogis(ppoints(300), 1000)
  expect_equal(
    drop(numerical_fim(function(m) sum(dlogis(far, m, log = TRUE)), 1000)),
    sum(2 * dlogis(far, 1000)), tolerance = 1e-4)
})

test_that("numerical_fim stays inside the support and reports what it cannot do", {
  binomial <- function(p) 199 * log(p) + log(1 - p)   # NaN with a warning outside (0, 1)
  expect_equal(drop(numerical_fim(binomial, 0.995)),
               199 / 0.995^2 + 1 / 0.005^2, tolerance = 0.01)
  expect_null(numerical_fim(function(p) -p, 0, support = function(p) p >= 0))
  expect_null(numerical_fim(function(p) dnorm(p[1], log = TRUE), c(0, 1)))
})
