# This function takes the output of \`optim\`, \`newton_raphson\`, or \`sim_anneal\` and turns it into an \`mle_fit_numerical\` (subclass of \`mle_fit\`) object.

This function takes the output of \`optim\`, \`newton_raphson\`, or
\`sim_anneal\` and turns it into an \`mle_fit_numerical\` (subclass of
\`mle_fit\`) object.

## Usage

``` r
mle_numerical(sol, options = list(), superclasses = NULL)
```

## Arguments

- sol:

  the output of \`optim\` or \`newton_raphson\`

- options:

  list, options that replace or add to what `sol` provides: `hessian`,
  `sigma`, `obs` and `nobs`. If you give a `sigma`, such as a robust
  covariance, then [`vcov()`](https://rdrr.io/r/stats/vcov.html),
  [`se()`](https://queelius.github.io/algebraic.mle/reference/se.md) and
  the weights in
  [`combine`](https://queelius.github.io/algebraic.mle/reference/combine.md)
  use it. The information matrix returned by
  [`observed_fim`](https://queelius.github.io/algebraic.mle/reference/observed_fim.md)
  still comes from the Hessian if there is one.

- superclasses:

  list, superclasses to add to the \`mle_fit_numerical\` object

## Value

An object of class `mle_fit_numerical` (subclass of `mle_fit`).

## Parameters the data cannot identify

Sometimes the information matrix has no information in some direction,
for example when the likelihood depends only on the sum of two rates.
The covariance is then a pseudo-inverse. Combinations that the data do
identify, such as that sum, have the right variance. The standard errors
of the separate parameters are far too small, because the pseudo-inverse
gives no variance to a direction where the variance is really infinite.
A warning of class `unidentified_parameters` names the parameters
involved, also in its field `parameters`. If there is no information in
any direction, the covariance is `NA`.

The same warning can appear when the estimate is not a maximum, when the
Hessian is that of the negative log-likelihood, and when the Hessian is
inaccurate. `optim` uses fixed steps of 0.001 by default, which do not
suit very large or very small parameters. In that case pass
`options = list(hessian = -numerical_fim(loglik, sol$par))`.

No warning is not proof that the parameters are identified. Rounding
error in the Hessian can leave a little false information in an empty
direction, and the standard errors are then very large.

## See also

[`numerical_fim`](https://queelius.github.io/algebraic.mle/reference/numerical_fim.md)

## Examples

``` r
# Fit exponential distribution using optim
set.seed(123)
x <- rexp(100, rate = 2)

# Log-likelihood for exponential distribution
loglik <- function(rate) {
  if (rate <= 0) return(-Inf)
  sum(dexp(x, rate = rate, log = TRUE))
}

# Optimize (maximize by setting fnscale = -1)
result <- optim(
  par = 1,
  fn = loglik,
  method = "Brent",
  lower = 0.01, upper = 10,
  hessian = TRUE,
  control = list(fnscale = -1)
)

# Wrap in mle_numerical
fit <- mle_numerical(result, options = list(nobs = length(x)))
params(fit)
#> [1] 1.91256
se(fit)
#> [1] 0.191256
```
