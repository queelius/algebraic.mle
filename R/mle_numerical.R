#' This function takes the output of `optim`, `newton_raphson`, or `sim_anneal`
#' and turns it into an `mle_fit_numerical` (subclass of `mle_fit`) object.
#'
#' @param sol the output of `optim` or `newton_raphson`
#' @param options list, options that replace or add to what \code{sol} provides:
#'   \code{hessian}, \code{sigma}, \code{obs} and \code{nobs}. If you give a
#'   \code{sigma}, such as a robust covariance, then \code{vcov()}, \code{se()}
#'   and the weights in \code{\link{combine}} use it. The information matrix
#'   returned by \code{\link{observed_fim}} still comes from the Hessian if there
#'   is one.
#' @param superclasses list, superclasses to add to the `mle_fit_numerical` object
#' @return An object of class \code{mle_fit_numerical} (subclass of \code{mle_fit}).
#' @section Parameters the data cannot identify:
#' Sometimes the information matrix has no information in some direction, for
#' example when the likelihood depends only on the sum of two rates. The
#' covariance is then a pseudo-inverse. Combinations that the data do identify,
#' such as that sum, have the right variance. The standard errors of the separate
#' parameters are far too small, because the pseudo-inverse gives no variance to a
#' direction where the variance is really infinite. A warning of class
#' \code{unidentified_parameters} names the parameters involved, also in its field
#' \code{parameters}. If there is no information in any direction, the covariance
#' is \code{NA}.
#'
#' The same warning can appear when the estimate is not a maximum, when the Hessian
#' is that of the negative log-likelihood, and when the Hessian is inaccurate.
#' \code{optim} uses fixed steps of 0.001 by default, which do not suit very large
#' or very small parameters. In that case pass
#' \code{options = list(hessian = -numerical_fim(loglik, sol$par))}.
#'
#' No warning is not proof that the parameters are identified. Rounding error in
#' the Hessian can leave a little false information in an empty direction, and the
#' standard errors are then very large.
#' @seealso \code{\link{numerical_fim}}
#' @examples
#' # Fit exponential distribution using optim
#' set.seed(123)
#' x <- rexp(100, rate = 2)
#'
#' # Log-likelihood for exponential distribution
#' loglik <- function(rate) {
#'   if (rate <= 0) return(-Inf)
#'   sum(dexp(x, rate = rate, log = TRUE))
#' }
#'
#' # Optimize (maximize by setting fnscale = -1)
#' result <- optim(
#'   par = 1,
#'   fn = loglik,
#'   method = "Brent",
#'   lower = 0.01, upper = 10,
#'   hessian = TRUE,
#'   control = list(fnscale = -1)
#' )
#'
#' # Wrap in mle_numerical
#' fit <- mle_numerical(result, options = list(nobs = length(x)))
#' params(fit)
#' se(fit)
#' @export
mle_numerical <- function(sol, options = list(), superclasses = NULL) {
    if (is.null(options$hessian)) {
        if (!is.null(sol$hessian)) {
            options$hessian <- sol$hessian
        } else if (!is.null(options$sigma)) {
            options$hessian <- -scaled_ginv(options$sigma)
        }
    }
    if (is.null(options$sigma) && !is.null(options$hessian)) {
        options$sigma <- covariance_from_information(-options$hessian, sol$par)
    }
    sol_mle <- mle(
        theta.hat = sol$par,
        loglike = sol$value,
        score = NULL,
        sigma = options$sigma,
        info = if (is.null(options$hessian)) NULL else -options$hessian,
        obs = options$obs,
        nobs = options$nobs,
        superclasses = c(superclasses, "mle_fit_numerical"))
    sol_mle$converged <- sol$convergence == 0
    sol_mle$sol <- sol
    sol_mle$sol$call <- match.call()
    sol_mle
}