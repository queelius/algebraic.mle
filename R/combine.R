#' Combine independent MLEs for the same parameter.
#'
#' Given multiple independent MLEs that estimate the same parameter \eqn{\theta},
#' combines them with inverse-variance (Fisher information) weights.
#'
#' These weights are optimal in large samples only. In small studies the
#' variance is itself estimated from the data, and often moves with the
#' estimate, so the combined estimate can be biased and its confidence interval
#' too narrow. More small studies do not help. For example, averaging the
#' exponential failure rates of 20 studies with 5 lifetimes each gives about 1.7
#' when the true rate is 2, and the 95\% interval covers the truth about 60\% of
#' the time. The result also depends on the parameterisation: combining rates
#' and combining mean lifetimes give different answers. If you have the raw
#' data, or the log-likelihood of each study, maximise the total log-likelihood
#' instead.
#'
#' The combined estimator has:
#' \itemize{
#'   \item \code{theta.hat}: \eqn{(\sum I_i)^{-1} \sum I_i \hat\theta_i}
#'   \item \code{sigma}: \eqn{(\sum I_i)^{-1}}
#'   \item \code{info}: \eqn{\sum I_i}
#'   \item \code{nobs}: sum of individual sample sizes
#' }
#'
#' When the Fisher information matrix is not directly available but the
#' variance-covariance matrix is, the FIM is computed as \code{ginv(vcov)}.
#' If an estimate has both, only the information matrix is used. So a covariance
#' that is not the inverse of the information, such as a robust one, appears in
#' \code{se()} but does not affect the weights. To weight by a covariance, build
#' the estimate with \code{mle(theta.hat, sigma)} and leave \code{info} out.
#'
#' Named parameter vectors are matched by name, with each information matrix
#' reordered along both axes to match. All estimates must have the same set of
#' unique, non-empty parameter names, or all must be unnamed (matched by
#' position). Matrix rows and columns must follow their estimate's parameter
#' order. The output follows the first estimate's order.
#'
#' @param x An \code{mle_fit} object, or a list of \code{mle_fit} objects.
#' @param ... Additional \code{mle_fit} objects to combine.
#' @return An \code{mle_fit} object representing the weighted combination.
#' @seealso \code{\link{joint}}
#' @examples
#' # Three independent estimates of the same rate
#' fit1 <- mle(theta.hat = c(lambda = 2.1), sigma = matrix(0.04), nobs = 50L)
#' fit2 <- mle(theta.hat = c(lambda = 1.9), sigma = matrix(0.02), nobs = 100L)
#' fit3 <- mle(theta.hat = c(lambda = 2.0), sigma = matrix(0.03), nobs = 70L)
#'
#' comb <- combine(fit1, fit2, fit3)
#' params(comb)
#' se(comb)
#' @export
combine <- function(x, ...) {
    UseMethod("combine", x)
}

#' @rdname combine
#' @export
combine.list <- function(x, ...) {
    if (length(list(...)) > 0L) {
        stop("When passing a list, do not pass additional arguments.")
    }
    combine_mles(x)
}

#' @rdname combine
#' @importFrom algebraic.dist params nparams
#' @importFrom stats vcov nobs
#' @export
combine.mle_fit <- function(x, ...) {
    dots <- list(...)
    if (length(dots) == 0L) return(x)
    combine_mles(c(list(x), dots))
}

#' Internal workhorse for combine.
#' @param mles A list of mle_fit objects.
#' @return An mle_fit object.
#' @keywords internal
combine_mles <- function(mles) {
    if (length(mles) == 0L) {
        stop("combine() requires at least one mle_fit object.")
    }
    if (!all(vapply(mles, is_mle, logical(1)))) {
        stop("All arguments to combine() must be mle_fit objects.")
    }
    if (length(mles) == 1L) return(mles[[1L]])

    dims <- vapply(mles, nparams, integer(1))
    if (length(unique(dims)) > 1L) {
        stop("All MLEs must have the same number of parameters for combine(). ",
             "Got: ", paste(dims, collapse = ", "))
    }

    estimates <- lapply(mles, params)
    parameter_names <- lapply(estimates, names)
    reference_names <- parameter_names[[1L]]
    named <- !vapply(parameter_names, is.null, logical(1))
    if (any(named)) {
        valid_names <- vapply(parameter_names, function(nms) {
            !is.null(nms) && !anyNA(nms) && all(nzchar(nms)) &&
                !anyDuplicated(nms) && setequal(nms, reference_names)
        }, logical(1))
        if (!all(valid_names)) {
            stop("All MLEs must have the same unique, non-empty parameter names, ",
                 "or all must be unnamed.")
        }
    }

    orderings <- lapply(parameter_names, function(nms) {
        if (is.null(reference_names)) seq_len(dims[[1L]]) else match(reference_names, nms)
    })
    estimates <- Map(function(theta, idx) theta[idx], estimates, orderings)
    fims <- Map(function(m, idx) {
        fim_or_ginv_vcov(m)[idx, idx, drop = FALSE]
    }, mles, orderings)

    info_combined <- Reduce(`+`, fims)
    sigma_combined <- scaled_ginv(info_combined)

    # Inverse-variance weighted combination: (sum I_i)^{-1} sum(I_i theta_i)
    weighted_sum <- Reduce(`+`, Map(
        function(I, theta) I %*% matrix(theta, ncol = 1),
        fims, estimates))
    theta_combined <- as.vector(sigma_combined %*% weighted_sum)
    names(theta_combined) <- reference_names

    nobs_vals <- vapply(mles, function(m) {
        n <- nobs(m)
        if (is.null(n)) NA_integer_ else as.integer(n)
    }, integer(1))
    nobs_combined <- if (anyNA(nobs_vals)) NULL else sum(nobs_vals)

    mle(theta.hat = theta_combined,
        sigma = sigma_combined,
        info = info_combined,
        nobs = nobs_combined)
}

#' Extract FIM from an MLE, falling back to ginv(vcov).
#'
#' @param m An mle_fit object.
#' @return A matrix (FIM).
#' @keywords internal
fim_or_ginv_vcov <- function(m) {
    I <- observed_fim(m)
    if (!is.null(I)) {
        if (!is.matrix(I)) I <- matrix(I, 1, 1)
        return(I)
    }
    V <- vcov(m)
    if (is.null(V)) {
        stop("combine() requires either a Fisher information matrix or ",
             "variance-covariance matrix for each mle_fit object.")
    }
    if (!is.matrix(V)) V <- matrix(V, 1, 1)
    scaled_ginv(V)
}
