# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working
with code in this repository.

## Project Overview

`algebraic.mle` is an R package that provides an algebra over Maximum
Likelihood Estimators (MLEs). It defines a unified interface for working
with MLEs through a type system with a base `mle_fit` class and
specialized subclasses (`mle_fit_numerical`, `mle_fit_boot`,
`mle_fit_rmap`).

**Dependencies**: Requires `algebraic.dist` package
(github::queelius/algebraic.dist)

## Development Commands

### Build and Installation

``` r

# Install dependencies first (required)
devtools::install_github("queelius/algebraic.dist")

# Install this package from GitHub
devtools::install_github("queelius/algebraic.mle")

# For development: load package without installing
devtools::load_all()
```

### Documentation

``` r

# Generate documentation from roxygen comments
devtools::document()

# Build pkgdown site
pkgdown::build_site()
```

### Testing and Validation

``` r

devtools::test()                    # tests/testthat/, a few seconds
devtools::check()                   # package structure, examples, vignettes
```

### Vignettes

Build vignettes using `knitr`:

``` r

# Render specific vignette
rmarkdown::render("vignettes/fitting-common-dist.Rmd")
```

## Core Architecture

### MLE Type System

The package uses an S3 class hierarchy with `mle_fit` as the base type:

- **`mle_fit`**, built by
  [`mle()`](https://queelius.github.io/algebraic.mle/reference/mle.md)
  (R/mle.R): Base constructor and common methods for all MLE objects
  - Contains: `theta.hat` (parameters), `loglike`, `score`, `sigma`
    (vcov), `info` (FIM), `obs`, `nobs`
  - Assumes asymptotic normality: `theta ~ MVN(theta.hat, sigma)`
- **`mle_fit_numerical`**, built by
  [`mle_numerical()`](https://queelius.github.io/algebraic.mle/reference/mle_numerical.md)
  (R/mle_numerical.R): Wrapper for numerical optimization results
  - Wraps [`optim()`](https://rdrr.io/r/stats/optim.html) output into
    MLE interface
  - Inverts the Hessian with `covariance_from_information()`, which is
    safe when parameters differ in scale and warns (class
    `unidentified_parameters`) when a direction has no information
  - Primary constructor for fitting custom models
- **`mle_fit_boot`**, built by
  [`mle_boot()`](https://queelius.github.io/algebraic.mle/reference/mle_boot.md)
  (R/mle_boot.R): Bootstrap-based MLE for small samples
  - Wraps `boot` objects when asymptotic theory doesn’t apply
  - Estimates bias and variance from bootstrap replicates
  - Methods use empirical distributions rather than asymptotic normality
- **`mle_fit_rmap`**, returned by
  [`rmap()`](https://queelius.github.io/algebraic.dist/reference/rmap.html)
  (R/mle_rmap.R): Transformed MLEs via invariance property
  - Implements `g(theta.hat)` for function `g` applied to MLE
  - Two methods: the delta method (default) or `method = "mc"`, Monte
    Carlo, for functions that are not differentiable. Monte Carlo is
    noisy and can be far too large in small samples
  - Variance propagation: `J %*% vcov(x) %*% t(J)` where J is Jacobian,
    computed by `scaled_jacobian()` with steps relative to the size of
    each parameter

### Generic Methods

All MLE types support these methods (defined in R/mle.R unless noted): -
[`params()`](https://queelius.github.io/algebraic.dist/reference/params.html),
[`nparams()`](https://queelius.github.io/algebraic.dist/reference/nparams.html):
Extract parameters - [`vcov()`](https://rdrr.io/r/stats/vcov.html),
[`se()`](https://queelius.github.io/algebraic.mle/reference/se.md):
Variance-covariance and standard errors -
[`confint()`](https://rdrr.io/r/stats/confint.html): Confidence
intervals (asymptotic or bootstrap) -
[`logLik()`](https://rdrr.io/r/stats/logLik.html),
[`AIC()`](https://rdrr.io/r/stats/AIC.html),
[`BIC()`](https://rdrr.io/r/stats/AIC.html): Model fit statistics -
[`joint()`](https://queelius.github.io/algebraic.mle/reference/joint.md),
[`combine()`](https://queelius.github.io/algebraic.mle/reference/combine.md):
Independent parameters side by side; repeated estimates pooled by
information, or by the covariance where one was supplied that disagrees
with it -
[`bias()`](https://queelius.github.io/algebraic.mle/reference/bias.md),
[`mse()`](https://queelius.github.io/algebraic.mle/reference/mse.md):
Bias and mean squared error -
[`sampler()`](https://queelius.github.io/algebraic.dist/reference/sampler.html):
Generate sampling function from MLE distribution -
[`obs()`](https://queelius.github.io/algebraic.dist/reference/obs.html),
[`nobs()`](https://rdrr.io/r/stats/nobs.html): Access original data -
[`observed_fim()`](https://queelius.github.io/algebraic.mle/reference/observed_fim.md):
Fisher information matrix -
[`score_val()`](https://queelius.github.io/algebraic.mle/reference/score_val.md):
Score function at MLE -
[`pred()`](https://queelius.github.io/algebraic.mle/reference/pred.md):
Predictive intervals using Monte Carlo -
[`expectation()`](https://queelius.github.io/algebraic.dist/reference/expectation.html):
Expected values via simulation -
[`marginal()`](https://queelius.github.io/algebraic.dist/reference/marginal.html):
Marginal distributions for parameter subsets -
[`rmap()`](https://queelius.github.io/algebraic.dist/reference/rmap.html):
Transformations (invariance property)

### Typical Workflow

1.  Define model via `resp()`, parameter functions, and `loglik()`
2.  Fit using [`optim()`](https://rdrr.io/r/stats/optim.html) with
    `control = list(fnscale = -1)` and `hessian = TRUE`
3.  Wrap result: `sol <- mle_numerical(optim(...))`
4.  Use generic methods:
    [`summary()`](https://rdrr.io/r/base/summary.html),
    [`confint()`](https://rdrr.io/r/stats/confint.html),
    [`AIC()`](https://rdrr.io/r/stats/AIC.html), etc.
5.  For small samples or non-asymptotic cases, use `mle_boot(boot(...))`

## Important Details

### Numerical Optimization

- Always use `fnscale = -1` in
  [`optim()`](https://rdrr.io/r/stats/optim.html) control for
  maximization
- Always request `hessian = TRUE` to compute variance-covariance
- The Hessian is the observed Fisher Information Matrix (negative of
  Hessian at MLE)
- Variance-covariance: `sigma = -solve(hessian)`, or a pseudo-inverse
  with a warning if singular

### Hypothesis Testing

- Likelihood ratio tests for nested models:
  `LRT = -2 * (loglik_null - loglik_full)`
- Compare models using [`AIC()`](https://rdrr.io/r/stats/AIC.html):
  lower is better
- Use [`confint()`](https://rdrr.io/r/stats/confint.html) for
  parameter-level inference

### Bootstrap MLEs

- Use when sample size is small or regularity conditions questionable
- `mle_boot` estimates bias empirically: `mean(t) - t0`
- Bootstrap CIs available: “norm”, “basic”, “perc”, “bca”

### Transformations (rmap)

- By invariance property: if `theta.hat` is MLE, so is `g(theta.hat)`
- Delta method (default): deterministic, uses the Jacobian for variance
  propagation
- Monte Carlo: for functions that are not differentiable, requires more
  samples

## Package Structure

- `R/`: Core implementation files
  - `algebraic.mle.R`: Package documentation
  - `mle.R`: Base MLE class and common methods
  - `mle_numerical.R`: Numerical optimization wrapper
  - `mle_boot.R`: Bootstrap MLE implementation
  - `mle_rmap.R`: Transformation/invariance methods
  - `combine.R`, `joint.R`: Pooling and composition of independent
    estimates
  - `numerical_fim.R`: Observed information of a log-likelihood
  - `utils.R`: Helper functions (confint_from_sigma, etc.)
- `man/`: Auto-generated roxygen documentation (do not edit manually)
- `vignettes/`: Tutorials and examples
  - `fitting-common-dist.Rmd`: Fitting Weibull/Normal to DGP
  - `statistics.Rmd`: Statistical inference with MLEs
  - `dgp.Rmd`: Data generating processes
- `fixing/`: Experimental/WIP code (not part of package build)
  - `mle_weighted_slow.R`: Alternative weighted MLE implementation
  - `hyp_tests.R`: Hypothesis testing experiments
- `docs/`: pkgdown-generated website (auto-generated)

## Common Pitfalls and Best Practices

### When Creating MLE Objects

- **Always** set `fnscale = -1` in
  [`optim()`](https://rdrr.io/r/stats/optim.html) control (maximization,
  not minimization)
- **Always** set `hessian = TRUE` in
  [`optim()`](https://rdrr.io/r/stats/optim.html) to enable variance
  estimation
- Check convergence: `sol$convergence == 0` before wrapping with
  [`mle_numerical()`](https://queelius.github.io/algebraic.mle/reference/mle_numerical.md)
- Invert information matrices with the internal
  `covariance_from_information()`, and covariances with `scaled_ginv()`,
  not [`MASS::ginv()`](https://rdrr.io/pkg/MASS/man/ginv.html), which
  drops small directions

### Model Definition Pattern

The standard pattern for fitting custom models:

``` r

# 1. Define response extractor
resp <- function(df) df$y

# 2. Define parameter function (relates parameters to distribution)
rate <- function(df, beta) exp(beta[1] + beta[2] * df$x)

# 3. Define log-likelihood as closure
loglik <- function(df, resp, rate) {
  function(beta) sum(dexp(x = resp(df), rate = rate(df, beta), log = TRUE))
}

# 4. Fit with optim, wrap with mle_numerical
par0 <- c(0, 0)  # initial guess
names(par0) <- c("b0", "b1")
sol <- mle_numerical(optim(
  par = par0,
  fn = loglik(df, resp, rate),
  control = list(fnscale = -1),
  hessian = TRUE
))
```

## Notes

- This package extends `algebraic.dist` and follows its conventions
- All documentation uses roxygen2 format
- The package emphasizes statistical rigor and theoretical foundations
- MLE objects are designed to be composable and algebraically
  well-defined
- The `fixing/` directory contains experimental code excluded from
  builds via `.Rbuildignore`
