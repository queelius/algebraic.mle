## -- combine: basic same-parameter combination --------------------------------

test_that("combine two univariate MLEs gives optimal weighting", {
  # Exact inverse-variance weighting
  fit1 <- mle(theta.hat = c(mu = 10), sigma = matrix(0.04),
              info = matrix(25), nobs = 50L)
  fit2 <- mle(theta.hat = c(mu = 11), sigma = matrix(0.02),
              info = matrix(50), nobs = 100L)

  comb <- combine(fit1, fit2)

  expect_true(is_mle(comb))
  # Combined info = 25 + 50 = 75
  expect_equal(observed_fim(comb), matrix(75))
  # Combined theta = (75)^{-1} * (25*10 + 50*11) = 800/75
  expect_equal(as.numeric(params(comb)), 800 / 75, tolerance = 1e-10)
  # nobs = 150
  expect_equal(nobs(comb), 150L)
})

test_that("combine multivariate MLEs", {
  sigma1 <- matrix(c(0.1, 0.01, 0.01, 0.2), 2, 2)
  sigma2 <- matrix(c(0.05, 0.005, 0.005, 0.1), 2, 2)
  info1 <- solve(sigma1)
  info2 <- solve(sigma2)

  fit1 <- mle(theta.hat = c(a = 1, b = 2), sigma = sigma1,
              info = info1, nobs = 50L)
  fit2 <- mle(theta.hat = c(a = 1.1, b = 2.1), sigma = sigma2,
              info = info2, nobs = 80L)

  comb <- combine(fit1, fit2)

  expect_equal(nparams(comb), 2)
  expect_equal(nobs(comb), 130L)
  # Combined variance should be less than either individual
  expect_true(all(diag(vcov(comb)) < diag(sigma1)))
  expect_true(all(diag(vcov(comb)) < diag(sigma2)))
})

## -- combine: varargs and list ------------------------------------------------

test_that("combine works with 3+ varargs", {
  fit1 <- mle(theta.hat = c(x = 10), sigma = matrix(1), info = matrix(1), nobs = 10L)
  fit2 <- mle(theta.hat = c(x = 11), sigma = matrix(1), info = matrix(1), nobs = 10L)
  fit3 <- mle(theta.hat = c(x = 12), sigma = matrix(1), info = matrix(1), nobs = 10L)

  comb <- combine(fit1, fit2, fit3)
  # Equal weights: theta = (10+11+12)/3 = 11
  expect_equal(as.numeric(params(comb)), 11, tolerance = 1e-10)
  expect_equal(nobs(comb), 30L)
})

test_that("combine accepts a list", {
  mles <- lapply(1:4, function(i) {
    mle(theta.hat = c(x = i), sigma = matrix(1), info = matrix(1), nobs = 10L)
  })

  comb <- combine(mles)
  expect_equal(as.numeric(params(comb)), 2.5, tolerance = 1e-10)
})

## -- combine: FIM fallback from vcov ------------------------------------------

test_that("combine falls back to ginv(vcov) when FIM unavailable", {
  fit1 <- mle(theta.hat = c(x = 10), sigma = matrix(0.04), nobs = 50L)
  fit2 <- mle(theta.hat = c(x = 11), sigma = matrix(0.02), nobs = 100L)

  # Neither has info field, but both have sigma
  expect_null(observed_fim(fit1))

  comb <- combine(fit1, fit2)
  expect_true(!is.null(vcov(comb)))
  expect_true(!is.null(observed_fim(comb)))
})

## -- combine: passthrough and validation --------------------------------------

test_that("combine of single MLE returns it unchanged", {
  fit <- mle(theta.hat = c(x = 5), sigma = matrix(0.1), nobs = 50L)
  expect_identical(combine(fit), fit)
})

test_that("combine errors on non-mle input", {
  fit <- mle(theta.hat = c(x = 1), sigma = matrix(0.1))
  expect_error(combine(fit, 42), "mle")
})

test_that("combine errors when no vcov or FIM available", {
  fit1 <- mle(theta.hat = c(x = 1))
  fit2 <- mle(theta.hat = c(x = 2))
  expect_error(combine(fit1, fit2), "variance-covariance|information")
})

test_that("combine errors when MLEs have different parameter dimensions", {
  fit1 <- mle(theta.hat = c(x = 1), sigma = matrix(0.1))
  fit2 <- mle(theta.hat = c(a = 1, b = 2), sigma = diag(2))
  expect_error(combine(fit1, fit2), "same number of parameters")
})

test_that("combine aligns named estimates and information matrices", {
  covariance <- matrix(c(2, 0.5, 0.5, 5), 2)
  first <- mle(c(a = 1, b = 10), sigma = covariance)
  second <- mle(c(b = 10, a = 1), sigma = covariance[2:1, 2:1])
  pooled <- combine(first, second)
  expect_equal(params(pooled), c(a = 1, b = 10))
  expect_equal(vcov(pooled), covariance / 2)
  expect_equal(observed_fim(pooled), 2 * solve(covariance))

  second$info <- solve(covariance)[2:1, 2:1]
  expect_equal(params(combine(first, second)), params(pooled))
  expect_equal(vcov(combine(first, second)), vcov(pooled))
})

test_that("combine rejects ambiguous or incompatible parameter names", {
  first <- mle(c(a = 1, b = 2), sigma = diag(2))
  invalid <- list(c(a = 1, c = 2), c(a = 1, a = 2), c(a = 1, 2),
                  setNames(c(1, 2), c("a", NA_character_)), c(1, 2))
  for (theta in invalid) {
    expect_error(combine(first, mle(theta, sigma = diag(2))), "parameter names")
  }
  expect_error(combine(mle(c(1, 2), sigma = diag(2)), first), "parameter names")
})

test_that("combine preserves positional matching for unnamed estimates", {
  first <- mle(c(1, 10), sigma = diag(c(2, 4)))
  second <- mle(c(3, 8), sigma = diag(c(2, 4)))
  expect_equal(params(combine(first, second)), c(2, 9))
  expect_equal(vcov(combine(first, second)), diag(c(1, 2)))
})

test_that("combine rejects an empty collection", {
  expect_error(combine(list()), "at least one")
})

test_that("combine weights by a covariance that differs from the information", {
  # The information says 100 to 1, the supplied robust covariances say equal
  fit <- function(estimate, curvature) {
    mle_numerical(list(par = c(mu = estimate), value = 0, convergence = 0,
                       hessian = matrix(-curvature)),
                  options = list(sigma = matrix(1)))
  }
  pooled <- combine(fit(1, 100), fit(3, 1))
  expect_equal(params(pooled), c(mu = 2))
  expect_equal(se(pooled), sqrt(1 / 2))

  # A nearly singular covariance no longer holds the precision of the sum
  info <- 100 * matrix(c(1, 1 - 1e-13, 1 - 1e-13, 1), 2)
  first <- mle(c(a = 1, b = 2), sigma = solve(info), info = info)
  second <- mle(c(a = 1.5, b = 1.9), sigma = solve(info), info = info)
  suppressWarnings(pooled <- combine(first, second),
                   classes = "unidentified_parameters")
  expect_equal(sum(params(pooled)), 3.2)
  expect_equal(sum(vcov(pooled)), 1 / 200)
})
