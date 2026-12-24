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

test_that("standard errors survive strongly correlated parameters", {
  # Poisson regression on calendar year and its square, without centering
  year <- rep(1990:2020, each = 16)
  x <- cbind(1, year, year^2)
  z <- (year - 2005) / 10
  y <- rep(c(1, 3, 2, 6), length.out = length(year))
  centered <- glm(y ~ z + I(z^2), family = poisson(), epsilon = 1e-14)
  to_raw <- rbind(c(1, -200.5, 200.5^2), c(0, 0.1, -40.1), c(0, 0, 0.01))
  raw <- drop(to_raw %*% coef(centered))
  fim <- numerical_fim(function(b) sum(y * (x %*% b) - exp(x %*% b)), raw)
  expect_no_warning(
    fit <- mle_numerical(list(par = raw, value = 0, convergence = 0, hessian = -fim)),
    class = "unidentified_parameters")
  expect_equal(se(fit), sqrt(diag(to_raw %*% vcov(centered) %*% t(to_raw))),
               tolerance = 1e-3, ignore_attr = TRUE)
})

test_that("a direction the data cannot identify has no information", {
  x <- qexp(ppoints(100), 3)
  fim <- numerical_fim(function(r) if (any(r <= 0)) NA else sum(dexp(x, sum(r), log = TRUE)),
                       c(1, 2) / 3 / mean(x))
  expect_equal(drop(t(c(1, -1)) %*% fim %*% c(1, -1)) / fim[1, 1], 0, tolerance = 1e-8)
})
