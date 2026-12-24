# Observed Fisher information by finite differences

Computes minus the Hessian of a log-likelihood numerically. Each step is
the distance over which the log-likelihood changes by a set small
amount, about a tenth of a standard error at the maximum. The result
therefore does not depend on the units of the data or the size of the
parameters.

## Usage

``` r
numerical_fim(loglike, theta, support = function(theta) TRUE)
```

## Arguments

- loglike:

  Log-likelihood, a function of the parameter vector that returns one
  number. Errors and non-finite values count as outside the support.

- theta:

  Parameter vector, usually the maximum likelihood estimate.

- support:

  Function returning TRUE where `loglike` may be evaluated.

## Value

The information matrix, or `NULL` if it cannot be computed, for example
when `theta` is on the edge of the support or the log-likelihood is flat
in some direction.

## Details

[`numDeriv::hessian`](https://rdrr.io/pkg/numDeriv/man/hessian.html)
takes steps of 10 percent of the parameter and
[`stats::optimHess`](https://rdrr.io/r/stats/optim.html) fixed steps of
0.001. Both can give badly wrong standard errors, without a warning,
when a parameter is large next to its standard error or very small.

## Examples

``` r
# Logistic location far from zero: the exact standard error is about 0.1
x <- qlogis(ppoints(300), location = 1000)
loglike <- function(m) sum(dlogis(x, m, log = TRUE))
1 / sqrt(numerical_fim(loglike, 1000))
#>            [,1]
#> [1,] 0.09999972
1 / sqrt(-numDeriv::hessian(loglike, 1000))
#>           [,1]
#> [1,] 0.1441306
```
