# Information matrix that agrees with the covariance of an MLE.

The observed information if the covariance is its inverse, or if there
is no covariance. Otherwise the inverse of the covariance.

## Usage

``` r
fim_or_ginv_vcov(m)
```

## Arguments

- m:

  An mle_fit object.

## Value

A matrix (FIM).
