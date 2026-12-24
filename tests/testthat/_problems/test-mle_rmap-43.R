# Extracted from test-mle_rmap.R:43

# test -------------------------------------------------------------------------
for (rate in c(1e-9, 1.7e-5, 1, 1e6)) {
    fit <- mle(theta.hat = c(rate = rate), sigma = matrix((rate / 10)^2))
    expect_equal(se(rmap(fit, function(theta) 1 / theta)) * rate, 0.1)
  }
for (mu in c(20, 1e6, 1e9)) {
    fit <- mle(theta.hat = c(mu = mu), sigma = matrix(0.01))
    above <- function(theta) pnorm(theta - (mu + 1))
    expect_equal(se(rmap(fit, above)), 0.1 * dnorm(1), tolerance = 1e-3)
  }
