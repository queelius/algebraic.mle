# Computes the distribution of \`g(x)\` where \`x\` is an \`mle_fit\` object.

By the invariance property of the MLE, if \`x\` is an \`mle_fit\`
object, then under the right conditions, asymptotically, \`g(x)\` is
normally distributed, g(x) ~ normal(g(params(x)),sigma) where \`sigma\`
is the variance-covariance of \`g(x)\`

## Usage

``` r
# S3 method for class 'mle_fit'
rmap(x, g, ..., n = 1000, method = c("delta", "mc"))
```

## Arguments

- x:

  an \`mle_fit\` object

- g:

  a deterministic function mapping a numeric parameter vector to a
  numeric vector. The vector it receives has no names, so refer to
  parameters by position. For `method = "delta"` it must be
  differentiable: the Jacobian is computed by
  [`numDeriv::jacobian`](https://rdrr.io/pkg/numDeriv/man/jacobian.html),
  with steps that suit the size of each parameter and its standard
  error.

- ...:

  additional arguments to pass to the \`g\` function

- n:

  number of samples to take if \`method = "mc"\`. The delta method does
  not use it.

- method:

  method for the variance-covariance, \`"delta"\` (the default) or
  \`"mc"\`.

## Value

An `mle_fit` object of class `mle_fit_rmap` representing the transformed
MLE with variance estimated by the specified method.

## Details

There are two methods for estimating the variance-covariance of
\`g(x)\`.

\`method = "delta"\`, the default, is the delta method: \`J V t(J)\`,
where \`V\` is \`vcov(x)\` and \`J\` is the Jacobian of \`g\` at the
estimate. It gives the same answer every time. \`g\` must be
differentiable there, and close to linear within a few standard errors
for the result to be accurate.

\`method = "mc"\` is Monte Carlo. It draws \`n\` parameter vectors with
\`sampler(x)\` and takes the variance of \`g\` over them, so the
standard error changes from call to call. The draws come from the normal
approximation, or from the bootstrap replicates if \`x\` is an
\`mle_fit_boot\`. Use it when \`g\` is not differentiable. It can be far
too large when \`g\` is steep near the estimate. For a rate of 2
estimated from 16 exponential lifetimes, the standard error of \`1 /
rate\` should be 0.125, but half of all calls give more than 0.18 and
some more than 1, because a few draws are close to 0.

## Examples

``` r
# MLE for normal distribution
set.seed(123)
x <- rnorm(100, mean = 5, sd = 2)
n <- length(x)
fit <- mle(
  theta.hat = c(mu = mean(x), var = var(x)),
  sigma = diag(c(var(x)/n, 2*var(x)^2/n)),
  nobs = n
)

# Transform: compute MLE of standard deviation (sqrt of variance)
# Using the delta method, the default
g <- function(theta) sqrt(theta[2])
sd_mle <- rmap(fit, g)
params(sd_mle)
#> [1] 1.825632
se(sd_mle)
#> [1] 0.1290917
```
