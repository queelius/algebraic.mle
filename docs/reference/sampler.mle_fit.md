# Method for sampling from an \`mle_fit\` object.

It creates a sampler for the \`mle_fit\` object. It returns a function
that accepts a single parameter \`n\` denoting the number of samples to
draw from the \`mle_fit\` object.

## Usage

``` r
# S3 method for class 'mle_fit'
sampler(x, ...)
```

## Arguments

- x:

  the \`mle_fit\` object to create sampler for

- ...:

  additional arguments to pass

## Value

A function that takes parameter `n` and returns `n` samples from the
asymptotic distribution of the MLE.

## Examples

``` r
fit <- mle(theta.hat = c(mu = 5, sigma2 = 4),
  sigma = diag(c(0.04, 0.32)), loglike = -120, nobs = 100L)
s <- sampler(fit)
head(s(10))
#>          [,1]     [,2]
#> [1,] 5.051377 3.860450
#> [2,] 4.930491 3.461683
#> [3,] 4.990994 3.555991
#> [4,] 4.666412 3.784911
#> [5,] 5.183799 3.674535
#> [6,] 5.121593 3.084787
```
