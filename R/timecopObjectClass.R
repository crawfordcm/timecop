# check timecop object
check_timecop <- function(object) {

  errors <- character()

  if (any(is.na(object@data))) {
    msg    <- c("timecop error: remove NA values before proceeding")
    errors <- c(errors, msg)
  }

  if (length(errors) == 0) TRUE else errors

}

#' timecop object class
#'
#' An object to be used with fit_timecop
#'
#' @slot data Matrix. A d (variables) by n (time points) multivariate time series matrix
#' @slot cov_x_hat Array. An array of observed covariances
#' @slot cov_z_hat Array. An array of latent covariances
#' @slot gamma_hat Matrix. A matrix of stacked covariances (lag 1 to p)
#' @slot Gamma_hat Matrix. A Toeplitz matrix of covariances
#' @slot d Numeric. The number of variables
#' @slot p Numeric. The VAR order. Default is 1
#' @slot n Numeric. Time series length
#' @slot marg_num Numeric. Total number of marginal parameters
#' @slot family List. A list of marginal distributions
#' @slot ordinal_levels List. A list of length d containing the numeric levels
#'   for each Ordinal variable and `NULL` for each non-Ordinal variable.
#' @slot pd_approx Logical. Whether the positive-definiteness check was enabled.
#' @slot pd_repaired Logical. `TRUE` if the joint latent covariance required
#'   repair, `FALSE` if it passed the initial check, or `NA` if unchecked.
#'   Symmetrizing the lag-0 block and setting its diagonal to one precede
#'   the check and do not count as a repair.
#' @slot corr Logical. A logical indicating if observed correlations or covariances were used
#' @export


setClass(
  Class = "timecop",
  slots = list(
    data = "matrix",
    cov_x_hat = "array",
    cov_z_hat = "array",
    gamma_hat = "matrix",
    Gamma_hat = "matrix",
    d = "numeric",
    p = "numeric",
    n = "numeric",
    marg_num = "numeric",
    family = "list",
    ordinal_levels = "list",
    pd_approx = "logical",
    pd_repaired = "logical",
    corr = "logical"
  ), validity = check_timecop
)

#' Construct an object of class timecop
#'
#' Takes an n (time points) by d (variables) data matrix and a list of marginal
#' distribution families, computes observed and latent covariances, and builds
#' the Yule-Walker matrices needed for VAR estimation.
#'
#' @param data Matrix. An n (time points) by d (variables) multivariate time series matrix
#' @param family List. A list of length d with the names of each distribution.
#'   Supported values: `"Bernoulli"`, `"Poisson"`, `"Ordinal`, `"Gaussian"`.
#' @param ordinal_levels List. A list containing one numeric vector of levels for each ordinal variable.
#' @param p Numeric. The VAR order. Default is 1. Only p=1 is currently supported.
#' @param corr Logical. Use correlations instead of covariances. Default is `FALSE`.
#' @param pd_approx Logical. Check that the joint lag-0/lag-1 latent covariance
#'   matrix is positive definite and repair it (nearest positive-definite
#'   approximation) if not. The repair is applied to the stored latent
#'   covariances themselves, so all downstream estimators (Yule-Walker,
#'   [fit_graphical_var()], [fit_multitask()]) consume the repaired matrices.
#'   Recommended for discrete marginals at modest sample sizes, where the
#'   entrywise inverse link can produce non-PD latent estimates. Default is
#'   `FALSE`.
#' @param eig.tol Numeric. Eigenvalue tolerance for the positive-definite
#'   approximation. Only relevant if `pd_approx = TRUE`. Default is `1e-4`.
#' @return An S4 object of class [timecop-class]. With `pd_approx = TRUE`,
#'   `obj@pd_repaired` is `TRUE` if repair was needed and `FALSE` if the
#'   initial check passed. With `pd_approx = FALSE`, it is `NA`.
#'   For a list of simulation objects, count repairs with
#'   `sum(vapply(objects, function(x) x@pd_repaired, logical(1)), na.rm = TRUE)`.
#' @examples
#' \donttest{
#' sim <- latent_var_sim(
#'   d = 2, n = 200, p = 1,
#'   param = list(0.5, 0.5),
#'   phi_lv = matrix(c(0.4, 0.2, 0.2, 0.4), 2, 2),
#'   family = list("Bernoulli", "Bernoulli")
#' )
#' obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
#' }
#' @export
timecop <- function(data = NULL,
                    family = NULL,
                    ordinal_levels = NULL,
                    p = 1,
                    corr = FALSE,
                    pd_approx = FALSE,
                    eig.tol = 1e-4) {

  if (!is.logical(corr) || length(corr) != 1) {
    stop("'corr' must be a single logical value", call. = FALSE)
  }
  if (!is.logical(pd_approx) || length(pd_approx) != 1) {
    stop("'pd_approx' must be a single logical value", call. = FALSE)
  }
  if (!is.numeric(p) || length(p) != 1 || p != as.integer(p) || p < 1) {
    stop("'p' must be a positive integer", call. = FALSE)
  }
  if (p != 1) {
    stop("Only lag 1 is currently supported", call. = FALSE)
  }
  if (!is.numeric(eig.tol) || length(eig.tol) != 1 || eig.tol <= 0) {
    stop("'eig.tol' must be a positive numeric value", call. = FALSE)
  }

  # setup data
  data <- setup_data(data)

  d <- nrow(data)   # number of variables
  n <- ncol(data)   # time series length

  if (n < 2 * p + 2) {
    stop(sprintf("Time series length n=%d is too short (need at least %d)", n, 2 * p + 2),
         call. = FALSE)
  }

  # check if marginals are correctly specified
  check_marginals(family, d)

  # setup ordinal_levels list
  if ("Ordinal" %in% family) {
    ordinal_levels <- setup_ordinal_levels(
      data = data,
      family = family,
      ordinal_levels = ordinal_levels,
      d = d
    )
  } else {
    if (!is.null(ordinal_levels) && length(ordinal_levels) > 0L) {
      stop(
        "'ordinal_levels' was supplied, but no variables use the Ordinal family",
        call. = FALSE
      )
    }
    ordinal_levels <- vector("list", d)
  }

  # get total number of marginal parameters
  marg_num <- 0L

  for (i in seq_len(d)) {
    if (family[[i]] %in% c("Bernoulli", "Poisson")) {

      marg_num <- marg_num + 1L

    } else if (family[[i]] == "Gaussian") {

      # Mean and variance
      marg_num <- marg_num + 2L

    } else if (family[[i]] == "Ordinal") {

      # K - 1 free probabilities
      K <- length(ordinal_levels[[i]])
      marg_num <- marg_num + K - 1L
    }
  }

  k <- 100

  # compute observed and latent covariances
  cov_x_hat  <- observed_var_cov(data, d, p, n, corr)
  ell_ij_hat <- latent_var_link(data, d, n, k, family, ordinal_levels, corr)
  cov_z_hat  <- latent_var_invlink(cov_x_hat, d, p, ell_ij_hat)

  # ensure that the interpolation didn't compute impossible values: clamp the
  # latent array itself so every consumer (Yule-Walker, graphical VAR,
  # multitask) sees valid correlations
  n_clamped <- sum(cov_z_hat > 1 | cov_z_hat < -1)
  if (n_clamped > 0) {
    warning(sprintf(
      "[timecop] %d value(s) were clamped to [-1, 1] during inverse link interpolation. This may indicate a poor link function fit for some variable pairs.",
      n_clamped
    ), call. = FALSE)
  }
  cov_z_hat[cov_z_hat > 1] <- 1
  cov_z_hat[cov_z_hat < -1] <- -1

  # check that the joint lag-0/lag-1 latent covariance is PD and repair it in
  # cov_z_hat itself (only works for p = 1 currently). Joint positive
  # definiteness guarantees a PSD innovation covariance S_eps(B) for EVERY
  # transition matrix B, since S_eps(B) = [I, -B] J [I, -B]'.
  pd_repaired <- NA
  if (pd_approx) {
    cov_mats <- check_pd(cov_z_hat[,, p], cov_z_hat[,, p + 1L], d,
                         eig.tol = eig.tol)
    pd_repaired <- cov_mats$repaired
    cov_z_hat[,, p]      <- cov_mats$S10   # lag-1 block
    cov_z_hat[,, p + 1L] <- cov_mats$S0    # lag-0 block
  }

  # construct covariance matrices for Yule-Walker from the (clamped, possibly
  # repaired) latent covariances
  # stacked covariances
  gamma_hat <- array(NA,dim=c(p*d,d))
  for (h in 1:p) {
    gamma_hat[((h-1)*d+1):(h*d),] <- cov_z_hat[,,(p+1-h)]
  }

  # Toeplitz covariance matrix
  Gamma_hat <- array(NA,dim=c(p*d,p*d))
  for (i in 1:p) {
    for (j in 1:p) {
      if (i < j) {
        Gamma_hat[((i-1)*d+1):(i*d),((j-1)*d+1):(j*d)] <- cov_z_hat[,,(p+1+abs(i-j))]
      }else if (i == j) {
        Gamma_hat[((i-1)*d+1):(i*d),((j-1)*d+1):(j*d)] <- cov_z_hat[,,(p+1)]
      } else { # i > j
        Gamma_hat[((i-1)*d+1):(i*d),((j-1)*d+1):(j*d)] <- cov_z_hat[,,(p+1-abs(i-j))]
      }
    }
  }

  obj <- new(
    "timecop",
    data = data,
    cov_x_hat = cov_x_hat,
    cov_z_hat = cov_z_hat,
    gamma_hat = gamma_hat,
    Gamma_hat = Gamma_hat,
    d = d,
    p = p,
    n = n,
    marg_num = marg_num,
    family = family,
    ordinal_levels = ordinal_levels,
    pd_approx = pd_approx,
    pd_repaired = pd_repaired,
    corr = corr
  )

  return(obj)

}

#' Fit a latent Gaussian VAR model
#'
#' Estimates the VAR(1) transition matrix using the Yule-Walker method.
#'
#' @usage fit_timecop(object, SE = TRUE)
#' @param object A [timecop-class] object built using [timecop()].
#' @param SE Logical. Compute standard errors for this fit. Set to `FALSE`
#'   to fit only the transition coefficients and return `se = NULL`.
#' @return An object of class \code{"timecop_fit"} (a named list) with elements:
#'   \item{estimates}{A d x d matrix of estimated VAR(1) transition coefficients.}
#'   \item{se}{A d x d matrix of standard errors, or \code{NULL} when
#'     \code{SE = FALSE}.}
#'   \item{obj}{The original \code{\linkS4class{timecop}} object.}
#'
#' \code{summary()} reports coefficient estimates for each equation. It
#' includes z-values and p-values only when standard errors were computed.
#' @examples
#' \donttest{
#' sim <- latent_var_sim(
#'   d = 2, n = 200, p = 1,
#'   param = list(0.5, 0.5),
#'   phi_lv = matrix(c(0.4, 0.2, 0.2, 0.4), 2, 2),
#'   family = list("Bernoulli", "Bernoulli")
#' )
#' obj <- timecop(data = t(sim$X_t), family = list("Bernoulli", "Bernoulli"))
#' results <- fit_timecop(obj)
#' results$estimates       # coefficient matrix
#' results$se              # standard errors
#' summary(results)        # formatted summary table
#' point_fit <- fit_timecop(obj, SE = FALSE)
#' }
#' @export
#' @aliases fit_timecop,timecop-method

setGeneric("fit_timecop", function(object, SE = TRUE) standardGeneric("fit_timecop"),
           signature = "object")
setMethod("fit_timecop", signature = "timecop", definition = function(object, SE = TRUE) {
  if (!is.logical(SE) || length(SE) != 1L || is.na(SE)) {
    stop("'SE' must be TRUE or FALSE", call. = FALSE)
  }
  if (SE && object@corr) {
    stop(
      "Standard errors are not available with corr = TRUE; use SE = FALSE or corr = FALSE",
      call. = FALSE
    )
  }

  est <- fit_var(
    object@gamma_hat,
    object@Gamma_hat,
    object@d
  )

  se <- NULL
  if (SE) {
    se <- se_var(
      object@data,
      object@gamma_hat,
      object@Gamma_hat,
      object@cov_x_hat,
      object@d,
      object@p,
      object@n,
      object@family,
      object@ordinal_levels,
      object@marg_num,
      object@corr
    )
  }

  results <- list(
    estimates = est,
    se        = se,
    obj       = object
  )
  class(results) <- c("timecop_fit", "list")

  return(results)

})

# check timecop_multitask object
check_timecop_multitask <- function(object) {

  errors <- character()

  if (length(object@subjects) == 0) {
    errors <- c(errors, "timecop_multitask error: must contain at least one subject")
  }

  if (!all(vapply(object@subjects, is, logical(1), class2 = "timecop"))) {
    errors <- c(errors, "timecop_multitask error: every subject must be a 'timecop' object")
  }

  ds <- vapply(object@subjects, function(s) s@d, numeric(1))
  if (length(unique(ds)) > 1) {
    errors <- c(errors, "timecop_multitask error: all subjects must have the same number of variables d")
  }

  ps <- vapply(object@subjects, function(s) s@p, numeric(1))
  if (length(unique(ps)) > 1) {
    errors <- c(errors, "timecop_multitask error: all subjects must have the same VAR order p")
  }

  if (length(errors) == 0) TRUE else errors
}

#' timecop_multitask object class
#'
#' A multi-subject (multitask) container holding one [timecop-class] object per
#' subject, for use with fit_multitask.
#'
#' @slot subjects List. A list of K [timecop-class] objects, one per subject.
#' @slot K Numeric. The number of subjects.
#' @slot d Numeric. The number of variables (shared across subjects).
#' @slot p Numeric. The VAR order. Default is 1.
#' @slot N Numeric. A length-K vector of usable observation counts (n_k - p).
#' @slot family List. The shared list of marginal distributions.
#' @export


setClass(
  Class = "timecop_multitask",
  slots = list(
    subjects = "list",
    K        = "numeric",
    d        = "numeric",
    p        = "numeric",
    N        = "numeric",
    family   = "list"
  ), validity = check_timecop_multitask
)

#' Construct a multi-subject (multitask) timecop object
#'
#' Takes a list of n_k (time points) by d (variables) data matrices, one per
#' subject, and a shared list of marginal distribution families. Each subject is
#' passed through [timecop()] to compute its latent covariances; the resulting
#' objects are bundled for common-plus-individual VAR estimation with
#' [fit_multitask()].
#'
#' @param data List. A list of K matrices, each n_k (time points) by d
#'   (variables). Every subject must have the same number of variables d.
#' @param family List. A list of length d of marginal distribution names,
#'   applied to every subject. Supported values: `"Bernoulli"`, `"Poisson"`,
#'   `"Gaussian"`.
#' @param p Numeric. The VAR order. Default is 1. Only p=1 is currently supported.
#' @param corr Logical. Use correlations instead of covariances. Default `FALSE`.
#' @param pd_approx Logical. Apply nearest positive-definite approximation to
#'   each subject's latent covariances if needed. Default `FALSE`.
#' @param eig.tol Numeric. Eigenvalue tolerance for the positive-definite
#'   approximation. Only relevant if `pd_approx = TRUE`. Default `1e-4`.
#' @return An S4 object of class [timecop_multitask-class]. Extract each
#'   subject's repair status with
#'   `vapply(obj@subjects, function(x) x@pd_repaired, logical(1))`.
#' @export
timecop_multitask <- function(data = NULL,
                              family = NULL,
                              p = 1,
                              corr = FALSE,
                              pd_approx = FALSE,
                              eig.tol = 1e-4) {

  if (!is.list(data) || length(data) == 0) {
    stop("'data' must be a non-empty list of n x d matrices (one per subject)",
         call. = FALSE)
  }

  # Each subject is validated and processed by the single-subject constructor.
  subjects <- lapply(seq_along(data), function(k) {
    tryCatch(
      timecop(data = data[[k]], family = family, p = p,
              corr = corr, pd_approx = pd_approx, eig.tol = eig.tol),
      error = function(e) {
        stop(sprintf("subject %d: %s", k, conditionMessage(e)), call. = FALSE)
      }
    )
  })

  d <- subjects[[1]]@d
  N <- vapply(subjects, function(s) s@n - s@p, numeric(1))

  obj <- new(
    "timecop_multitask",
    subjects = subjects,
    K        = length(subjects),
    d        = d,
    p        = p,
    N        = N,
    family   = family
  )

  return(obj)

}
