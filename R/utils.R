#' Label a confidence interval matrix with column and row names.
#'
#' @param ci A two-column matrix of lower and upper bounds.
#' @param theta Named numeric vector of parameter estimates.
#' @param alpha The lower-tail probability (e.g., 0.025 for a 95 percent CI).
#' @return The \code{ci} matrix with column names set to percentile labels
#'   and row names set to parameter names (or \code{"param1"}, \code{"param2"}, ...).
#' @keywords internal
label_ci <- function(ci, theta, alpha) {
    colnames(ci) <- c(paste0(alpha * 100, "%"),
                      paste0((1 - alpha) * 100, "%"))
    rownames(ci) <- if (is.null(names(theta))) {
        paste0("param", seq_len(length(theta)))
    } else {
        names(theta)
    }
    ci
}

#' Function to compute the confidence intervals from a variance-covariance matrix
#'
#' @param sigma either the variance-covariance matrix or the vector of variances
#'              of the parameter estimator
#' @param theta the point estimate
#' @param level confidence level, defaults to 0.95 (alpha=.05)
#' @return Matrix of confidence intervals with rows for each parameter and
#'   columns for lower and upper bounds.
#' @examples
#' # Compute CI for a bivariate parameter
#' theta <- c(mu = 5.2, sigma2 = 4.1)
#' vcov_matrix <- diag(c(0.1, 0.5))  # Variance of estimators
#'
#' confint_from_sigma(vcov_matrix, theta)
#' confint_from_sigma(vcov_matrix, theta, level = 0.99)
#' @importFrom stats qnorm
#' @export
confint_from_sigma <- function(sigma, theta, level = .95) {
    stopifnot(is.numeric(level), level >= 0, level <= 1)
    if (is.matrix(sigma)) sigma <- diag(sigma)
    alpha <- (1 - level) / 2
    q <- stats::qnorm(1 - alpha)
    se <- sqrt(sigma)
    ci <- cbind(theta - q * se, theta + q * se)
    label_ci(ci, theta, alpha)
}

# Pseudo-inverse of an information or covariance matrix that does not depend on
# the units of the parameters. MASS::ginv drops directions that are small next to
# the largest one, so on its own it treats a well-estimated shape next to a scale
# of 1e5 as unidentified and reports almost no uncertainty for it. Rescaling to a
# unit diagonal first, with a tight tolerance, leaves only real rank deficiency
# to be dropped, not estimates that are merely strongly correlated. Eigenvalues,
# unlike the singular values in ginv, have a sign: a slightly negative one is
# rounding error in a direction without information, and is dropped too.
#
# `dropped` holds the dropped directions, one per column, in the rescaled
# parameters.
scaled_inverse <- function(m) {
    m <- as.matrix(m)
    s <- sqrt(abs(diag(m)))
    s[!is.finite(s) | s == 0] <- 1
    e <- eigen(m / outer(s, s), symmetric = TRUE)
    kept <- e$values > 1e-12 * max(abs(e$values))
    axes <- e$vectors[, kept, drop = FALSE]
    list(inverse = axes %*% (t(axes) / e$values[kept]) / outer(s, s),
         dropped = e$vectors[, !kept, drop = FALSE])
}

scaled_ginv <- function(m) scaled_inverse(m)$inverse

# Covariance of the estimates `theta` from their information matrix. Warns if
# there are directions without information, because the pseudo-inverse gives them
# no variance where it should be infinite.
covariance_from_information <- function(info, theta) {
    result <- scaled_inverse(info)
    p <- length(theta)
    # leave out loadings that are only rounding error
    affected <- sqrt(rowSums(result$dropped^2)) > 1e-3
    if (any(affected)) {
        labels <- names(theta)
        if (is.null(labels)) labels <- paste0("param", seq_len(p))
        warning(warningCondition(
            paste0("The information matrix has no information in some direction ",
                   "that involves: ", paste(labels[affected], collapse = ", "),
                   ". Do not use the standard errors of these parameters. ",
                   "See help(\"mle_numerical\")."),
            parameters = labels[affected],
            class = "unidentified_parameters",
            call = NULL))
    }
    if (ncol(result$dropped) == p) result$inverse[] <- NA_real_
    result$inverse
}
