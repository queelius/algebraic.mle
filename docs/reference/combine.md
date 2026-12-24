# Combine independent MLEs for the same parameter.

Given multiple independent MLEs that estimate the same parameter
\\\theta\\, combines them with inverse-variance (Fisher information)
weights.

## Usage

``` r
combine(x, ...)

# S3 method for class 'list'
combine(x, ...)

# S3 method for class 'mle_fit'
combine(x, ...)
```

## Arguments

- x:

  An `mle_fit` object, or a list of `mle_fit` objects.

- ...:

  Additional `mle_fit` objects to combine.

## Value

An `mle_fit` object representing the weighted combination.

## Details

These weights are optimal in large samples only. In small studies the
variance is itself estimated from the data, and often moves with the
estimate, so the combined estimate can be biased and its confidence
interval too narrow. More small studies do not help. For example,
averaging the exponential failure rates of 20 studies with 5 lifetimes
each gives about 1.7 when the true rate is 2, and the 95% interval
covers the truth about 60% of the time. The result also depends on the
parameterisation: combining rates and combining mean lifetimes give
different answers. If you have the raw data, or the log-likelihood of
each study, maximise the total log-likelihood instead.

The combined estimator has:

- `theta.hat`: \\(\sum I_i)^{-1} \sum I_i \hat\theta_i\\

- `sigma`: \\(\sum I_i)^{-1}\\

- `info`: \\\sum I_i\\

- `nobs`: sum of individual sample sizes

Here \\I_i\\ is the information matrix of estimate \\i\\, or the inverse
of its covariance if it has no information matrix. If it has both and
they disagree, for example because you supplied a robust covariance, the
covariance is used, so that the weights agree with
[`se()`](https://queelius.github.io/algebraic.mle/reference/se.md). The
exception is a singular covariance, which is used only if there is no
information matrix.

If the pooled information has none in some direction, there is a warning
of class `unidentified_parameters`, as in
[`mle_numerical`](https://queelius.github.io/algebraic.mle/reference/mle_numerical.md).
The pooled estimates of the parameters it names are then arbitrary, and
so are their standard errors. Only combinations that the studies
identify can be used.

Named parameter vectors are matched by name, with each information
matrix reordered along both axes to match. All estimates must have the
same set of unique, non-empty parameter names, or all must be unnamed
(matched by position). Matrix rows and columns must follow their
estimate's parameter order. The output follows the first estimate's
order.

## See also

[`joint`](https://queelius.github.io/algebraic.mle/reference/joint.md)

## Examples

``` r
# Three independent estimates of the same rate
fit1 <- mle(theta.hat = c(lambda = 2.1), sigma = matrix(0.04), nobs = 50L)
fit2 <- mle(theta.hat = c(lambda = 1.9), sigma = matrix(0.02), nobs = 100L)
fit3 <- mle(theta.hat = c(lambda = 2.0), sigma = matrix(0.03), nobs = 70L)

comb <- combine(fit1, fit2, fit3)
params(comb)
#>   lambda 
#> 1.976923 
se(comb)
#> [1] 0.09607689
```
