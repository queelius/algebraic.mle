#' Computes the distribution of `g(x)` where `x` is an `mle_fit` object.
#'
#' By the invariance property of the MLE, if `x` is an `mle_fit` object,
#' then under the right conditions, asymptotically, `g(x)` is normally
#' distributed,
#'     g(x) ~ normal(g(params(x)),sigma)
#' where `sigma` is the variance-covariance of `g(x)`
#'
#' There are two methods for estimating the variance-covariance of `g(x)`.
#'
#' `method = "delta"`, the default, is the delta method: `J V t(J)`, where `V` is
#' `vcov(x)` and `J` is the Jacobian of `g` at the estimate. It gives the same
#' answer every time. `g` must be differentiable there, and close to linear within
#' a few standard errors for the result to be accurate.
#'
#' `method = "mc"` is Monte Carlo. It draws `n` parameter vectors with
#' `sampler(x)` and takes the variance of `g` over them, so the standard error
#' changes from call to call. The draws come from the normal approximation, or
#' from the bootstrap replicates if `x` is an `mle_fit_boot`. Use it when `g` is not
#' differentiable. It can be far too large when `g` is steep near the estimate. For
#' a rate of 2 estimated from 16 exponential lifetimes, the standard error of
#' `1 / rate` should be 0.125, but half of all calls give more than 0.18 and some
#' more than 1, because a few draws are close to 0.
#'
#' @param x an `mle_fit` object
#' @param g a deterministic function mapping a numeric parameter vector to a
#'   numeric vector. The vector it receives has no names, so refer to parameters
#'   by position. For \code{method = "delta"} it must be differentiable: the
#'   Jacobian is computed by \code{numDeriv::jacobian}, with steps that suit the
#'   size of each parameter and its standard error.
#' @param ... additional arguments to pass to the `g` function
#' @param n number of samples to take if `method = "mc"`. The delta method does not
#'         use it.
#' @param method method for the variance-covariance, `"delta"` (the default) or
#'               `"mc"`.
#' @return An \code{mle_fit} object of class \code{mle_fit_rmap} representing the
#'   transformed MLE with variance estimated by the specified method.
#' @examples
#' # MLE for normal distribution
#' set.seed(123)
#' x <- rnorm(100, mean = 5, sd = 2)
#' n <- length(x)
#' fit <- mle(
#'   theta.hat = c(mu = mean(x), var = var(x)),
#'   sigma = diag(c(var(x)/n, 2*var(x)^2/n)),
#'   nobs = n
#' )
#'
#' # Transform: compute MLE of standard deviation (sqrt of variance)
#' # Using the delta method, the default
#' g <- function(theta) sqrt(theta[2])
#' sd_mle <- rmap(fit, g)
#' params(sd_mle)
#' se(sd_mle)
#' @importFrom stats cov vcov nobs
#' @importFrom numDeriv jacobian
#' @importFrom algebraic.dist rmap sampler params
#' @export
rmap.mle_fit <- function(x, g, ...,
    n = 1000, method = c("delta", "mc")) {
    stopifnot(is.numeric(n), n > 0, is_mle(x), is.function(g))
    n <- as.integer(n)

    method <- match.arg(method)
    theta <- unname(params(x))

    if (method == "mc") {
        samp <- as.matrix(sampler(x)(n), nrow = n)
        p <- length(g(samp[1, ], ...))
        g_samp <- matrix(nrow = n, ncol = p)
        for (i in seq_len(n)) g_samp[i, ] <- g(samp[i, ], ...)
        g_sigma <- cov(g_samp)
    } else {
        V <- vcov(x)
        if (is.null(V)) {
            stop("rmap() needs a variance-covariance matrix, and `x` has none.")
        }
        V <- as.matrix(V)
        J <- scaled_jacobian(function(theta) g(theta, ...), theta, V)
        g_sigma <- J %*% V %*% t(J)
    }

    mle(theta.hat = g(theta, ...),
        sigma = g_sigma,
        info = if (!anyNA(g_sigma)) scaled_ginv(g_sigma),
        nobs = nobs(x),
        superclasses = "mle_fit_rmap")
}

# numDeriv::jacobian() steps by 1e-4 of a parameter, or by a fixed 1e-4 when the
# parameter is below about 2e-5. The first is far too long for a time in Unix
# seconds and the second for a failure rate per hour. So differentiate in units of
# the parameter's size or 10 of its standard errors, whichever is smaller. A
# parameter that is zero, or so far below its standard error that only rounding
# separates it from zero, has no size of its own: use its standard error.
scaled_jacobian <- function(f, theta, V) {
    se <- sqrt(pmax(diag(V), 0))
    se[!is.finite(se)] <- 0
    unit <- ifelse(se > 0, pmin(abs(theta), 10 * se), abs(theta))
    unit <- ifelse(unit > 1e-7 * se, unit, se)
    unit[unit == 0] <- 1
    # At 0, numDeriv::jacobian() steps by 1e-4
    J <- jacobian(function(z) f(theta + z * unit), numeric(length(theta)))
    sweep(J, 2L, unit, "/")
}
