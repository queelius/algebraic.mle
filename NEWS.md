# algebraic.mle 2.1.0

This version corrects several wrong standard errors. Recompute any result that
one of the first four items applies to.

* Standard errors no longer collapse when parameters have very different sizes.
  `mle_numerical()`, `combine()` and `rmap()` inverted the information matrix
  with `MASS::ginv()`, which treated the smaller directions as zero. For a
  Weibull fit with shape 2 and scale 1e5 the standard error of the scale could be
  reported as about 2e-06 instead of 4488, and `combine()` could return a shape
  of 0.
* `rmap()` now uses the delta method by default. The default used to be a Monte
  Carlo estimate, although the function was described as the delta method. It
  varied between calls and could be much too large in small samples. If you
  reported a delta-method standard error without `method = "delta"`, recompute it.
  Monte Carlo is still there as `method = "mc"`. Add it to calls that pass `n`, to
  functions that are not differentiable, and to bootstrap fits if you want `g`
  applied to the replicates.
* `rmap(method = "delta")` was wrong, without a warning, for parameters below
  about 2e-5, such as a failure rate per hour. For `1 / rate` at a rate of 1.7e-5
  the standard error was 3.5 times too large. It was also wrong for parameters
  above about 1e6 times their standard error, such as a time in Unix seconds. The
  steps of the numerical derivative now follow the size of each parameter and its
  standard error.
* `combine()` now weights an estimate by the covariance you supplied, if that
  differs from the inverse of its information matrix. The weights used to come
  from the information matrix, so they did not agree with `se()`. Two estimates
  1 and 3, each with a supplied standard error of 1, could combine to 1.02
  instead of 2.
* New warning when the data cannot identify some parameters, for example when
  only the sum of two rates affects the likelihood. Their standard errors were,
  and still are, far too small. `mle_numerical()` and `combine()` now name these
  parameters in a warning of class `unidentified_parameters`. Combinations that
  are identified, such as the sum, still have the right variance. If nothing is
  identified, the covariance is now `NA` instead of 0. See `?mle_numerical`, which
  also lists the other causes of this warning.
* A Hessian with the wrong sign, such as that of a negative log-likelihood, now
  gives that warning and `NA` standard errors. It used to give negative variances
  and an error from `confint()`.
* New `numerical_fim()` computes the observed information of any log-likelihood
  with steps that suit the scale of each parameter.
* `combine()` was described as optimal and unbiased. That holds only when each
  study is large. If you pooled many small studies, compare with the maximum of
  the total log-likelihood.
* `MASS` is no longer needed.

# algebraic.mle 2.0.3

* `combine()` now aligns named estimates and their information matrices by
  parameter name. Incompatible, duplicate, missing, or partially named
  parameters are rejected rather than silently pooling different quantities.
  Fully unnamed estimates retain positional matching.
* `combine(list())` now reports that at least one estimate is required.
* `rmap()` now forwards transformation arguments to the transformed point
  estimate as well as to the variance calculation, for both delta and Monte
  Carlo methods.

# algebraic.mle 2.0.1

## Bug fixes

* Fixed `pred()` using point estimate instead of random draw for first Monte
  Carlo sample, breaking the parameter-uncertainty integration
* Fixed `confint()` ignoring the `parm` argument. Now honors parameter
  subsetting by name or index, matching the `stats::confint` contract.
* Fixed `confint()` producing NaN without informative error when
  variance-covariance has negative diagonal (bad Hessian). Now gives
  actionable error message.
* Fixed `combine()` giving cryptic "non-conformable arrays" error when MLEs
  have different parameter dimensions. Now validates upfront.
* Fixed `sampler.mle_fit_boot()` unreachable code branch (`length(x$t) == 1`
  is never true for boot objects; corrected to `ncol(x$t) == 1L`)
* Removed dead `stud` case in `confint.mle_fit_boot()` switch
* Fixed stale `point()` references in roxygen and vignette prose (now `params()`)
* Fixed `bias.mle_normal` vignette example missing `...` in method signature

# algebraic.mle 2.0.0

## Breaking changes

* S3 class renamed from `"mle"` to `"mle_fit"` to resolve name collision with
  `stats4::mle` (S4 class). Subclasses follow: `"mle_fit_numerical"`,
  `"mle_fit_boot"`, `"mle_fit_rmap"`. Constructor function names (`mle()`,
  `mle_numerical()`, `mle_boot()`) are unchanged.

* Removed `aic()`, `bic()`, and `loglik_val()` generics. Use standard R
  generics `AIC()`, `BIC()`, and `logLik()` instead. `logLik()` returns a
  proper `"logLik"` object with `df` and `nobs` attributes, so `AIC()` and
  `BIC()` work automatically via `stats::AIC.default`.

* Added `coef.mle_fit()` method delegating to `params()` for standard R
  compatibility.

* Removed `mle_weighted()` constructor and `"mle_weighted"` class. Use
  `combine()` instead — same inverse-variance weighting with better error
  handling and a variadic API.

## Improvements

* Replaced `1:n` patterns with `seq_len()` throughout to avoid edge-case bugs
* Vectorized PI computation in `pred()`
* Modernized package documentation (`"_PACKAGE"` sentinel)
* Cleaned up `fixing/` directory (removed dead experimental code)
* Integer coercion for `n` parameter in `rmap()`

# algebraic.mle 1.2.0

## New features

* `joint()` composes independent MLEs with disjoint parameter sets into a
  joint MLE with block-diagonal covariance structure
* `combine()` optimally weights independent MLEs for the same parameter via
  inverse-variance (Fisher information) weighting
* `as_dist()` converts MLE objects to their asymptotic normal distributions,
  bridging to the `algebraic.dist` distribution algebra
* Distribution methods on MLE objects: `density()`, `cdf()`, `inv_cdf()`,
  `sup()`, `dim()`, `mean()`, `conditional()`

## Documentation

* Rewrote package Description around "MLE as technology" narrative
* Rewrote README to lead with the algebra (joint, combine, rmap, as_dist)
* Added "The Algebra of MLEs" vignette demonstrating the full composition
  pipeline

## Bug fixes

* Fixed name-propagation issue in `rmap()` where `c()` merged parameter names
  with transformation output names

# algebraic.mle 1.1.0

* Add `coef()` S3 method for base R compatibility (delegates to `params()`)
* Add `logLik()` S3 method returning proper `logLik` object with `df` and `nobs`
  attributes, enabling automatic `AIC()` and `BIC()` support from base R
* Fix `rmap()` to accept numeric `n` parameter (previously required integer)

# algebraic.mle 1.0.0

* Initial CRAN release
* Core MLE class (`mle`) with methods for:
  - Parameter extraction (`params`, `nparams`)
  - Variance-covariance (`vcov`, `se`)
  - Confidence intervals (`confint`)
  - Model comparison (`AIC`, `logLik`)
  - Bias and MSE estimation (`bias`, `mse`)
  - Fisher information (`observed_fim`)
  - Sampling from MLE distribution (`sampler`)
  - Predictive intervals (`pred`)
  - Expected values (`expectation`)
  - Marginal distributions (`marginal`)
* Numerical optimization wrapper (`mle_numerical`) for `optim()` results
* Bootstrap MLE (`mle_boot`) for small samples
* MLE transformations via invariance property (`rmap`)
* Weighted combination of MLEs (`mle_weighted`)
* Three vignettes demonstrating usage:
  - Fitting common distributions to a DGP
  - Statistics and characteristics of the MLE
  - Data generating processes
