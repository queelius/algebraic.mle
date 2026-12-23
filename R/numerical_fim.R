#' Observed Fisher information by finite differences
#'
#' Computes minus the Hessian of a log-likelihood numerically. Each step is the
#' distance over which the log-likelihood changes by a set small amount, about a
#' tenth of a standard error at the maximum. The result therefore does not depend
#' on the units of the data or the size of the parameters.
#'
#' \code{numDeriv::hessian} takes steps of 10 percent of the parameter and
#' \code{stats::optimHess} fixed steps of 0.001. Both can give badly wrong
#' standard errors, without a warning, when a parameter is large next to its
#' standard error or very small.
#'
#' @param loglike Log-likelihood, a function of the parameter vector that returns
#'   one number. Errors and non-finite values count as outside the support.
#' @param theta Parameter vector, usually the maximum likelihood estimate.
#' @param support Function returning TRUE where \code{loglike} may be evaluated.
#' @return The information matrix, or \code{NULL} if it cannot be computed, for
#'   example when \code{theta} is on the edge of the support or the
#'   log-likelihood is flat in some direction.
#' @examples
#' # Logistic location far from zero: the exact standard error is about 0.1
#' x <- qlogis(ppoints(300), location = 1000)
#' loglike <- function(m) sum(dlogis(x, m, log = TRUE))
#' 1 / sqrt(numerical_fim(loglike, 1000))
#' 1 / sqrt(-numDeriv::hessian(loglike, 1000))
#' @export
numerical_fim <- function(loglike, theta, support = function(theta) TRUE) {
  ll <- function(x) {
    value <- if (support(x)) {
      tryCatch(suppressWarnings(loglike(x)), error = function(e) NA_real_)
    } else {
      NA_real_
    }
    if (is.finite(value)) value else NA_real_
  }
  fim <- .fd_information(ll, theta)
  if (is.null(fim) || length(theta) == 1) return(fim)

  # When estimates are strongly correlated, the curvature in the weakest
  # direction is smaller than the differencing error above. Measure it again
  # along directions in which the estimates are nearly independent.
  s <- sqrt(abs(diag(fim)))
  if (any(s == 0)) return(fim)
  scaled <- eigen(fim / outer(s, s), symmetric = TRUE)
  if (min(scaled$values) > 1e-3) return(fim)
  size <- sqrt(pmax(abs(scaled$values), 1e-12))
  axes <- scaled$vectors %*% diag(1 / size) / s
  rotated <- .fd_information(function(z) ll(theta + drop(axes %*% z)),
                             numeric(length(theta)), allow_flat = TRUE)
  if (is.null(rotated)) return(fim)
  back <- diag(size) %*% t(scaled$vectors) %*% diag(s)
  fim <- t(back) %*% rotated %*% back
  (fim + t(fim)) / 2
}

.fd_information <- function(ll, theta, allow_flat = FALSE) {
  ll0 <- ll(theta)
  if (is.na(ll0)) return(NULL)

  steps <- vapply(seq_along(theta), .curvature_step, numeric(1),
                  ll = ll, theta = theta, ll0 = ll0, allow_flat = allow_flat)
  if (anyNA(steps)) return(NULL)

  # Smaller steps are only needed where a corner leaves the support
  for (shrink in c(1, 1 / 4, 1 / 16)) {
    coarse <- .second_differences(ll, theta, steps * shrink, ll0)
    fine <- .second_differences(ll, theta, steps * shrink / 2, ll0)
    fim <- -(4 * fine - coarse) / 3
    if (all(is.finite(fim))) return(fim)
  }
  NULL
}

# The step in coordinate i that changes the log-likelihood by about `target`,
# averaged over both directions. If the support ends first, NA, or with
# `allow_flat` the longest step inside it.
.curvature_step <- function(i, ll, theta, ll0, allow_flat, target = 0.005) {
  too_small <- 0
  too_big <- Inf
  h <- if (theta[i] == 0) 1e-3 else 1e-3 * abs(theta[i])
  for (attempt in 1:100) {
    e <- replace(numeric(length(theta)), i, h)
    change <- abs(ll(theta + e) + ll(theta - e) - 2 * ll0) / 2
    if (!is.na(change) && change > target / 2 && change < 2 * target) return(h)
    if (is.na(change) || change > target) too_big <- h else too_small <- h
    h <- if (too_small == 0) {
      h / 4
    } else if (is.infinite(too_big)) {
      h * 4
    } else {
      sqrt(too_small * too_big)
    }
  }
  if (allow_flat && too_small > 0) too_small else NA_real_
}

.second_differences <- function(ll, theta, steps, ll0) {
  p <- length(theta)
  e <- diag(steps, p)
  h <- matrix(0, p, p)
  for (i in seq_len(p)) {
    h[i, i] <- (ll(theta + e[, i]) + ll(theta - e[, i]) - 2 * ll0) / steps[i]^2
    for (j in seq_len(i - 1)) {
      h[i, j] <- h[j, i] <-
        (ll(theta + e[, i] + e[, j]) - ll(theta + e[, i] - e[, j]) -
           ll(theta - e[, i] + e[, j]) + ll(theta - e[, i] - e[, j])) /
        (4 * steps[i] * steps[j])
    }
  }
  h
}
