## Structure: cvevgam() checks its arguments, fits the model by REML to get
## the penalties and starting values, forms the splits (.cv.splits()), and
## sets them up once (.cv.setup()), storing everything the criterion needs
## as likdata$cv. The criterion and its gradient, .cv0() and .cv1(), take
## the same arguments as .reml0() and .reml1(), and are minimised by .BFGS()
## (.cv.optim()), so that cross-validation could become an option of
## .outer(), e.g., through evgam(..., method = "CV"), given likdata$cv.

#' Fitting evgam models with smoothing parameters chosen by cross-validation
#'
#' Function \code{cvevgam} chooses smoothing parameters for an \code{evgam}
#' model by minimising the validation negative log-likelihood summed over
#' training/validation splits, using analytic derivatives of the criterion with
#' respect to the log smoothing parameters, and then refits to all \code{data}
#' with the selected smoothing parameters.
#'
#' @param formula,data,family as in \link{evgam}
#' @param folds an integer: the number of folds if \code{ratio = NULL}, otherwise
#'   the number of random training/validation splits; defaults to 5
#' @param ratio a scalar giving the ratio of training to validation data, e.g.
#'   \code{4} for 80/20 splits; defaults to \code{NULL}, giving K-fold
#'   cross-validation with \code{folds} folds. With \code{ratio}, each of the
#'   \code{folds} splits independently assigns a random proportion
#'   \code{ratio / (1 + ratio)} of the units (rows, or \code{group} values)
#'   to training, and the rest to validation (repeated random subsampling, or
#'   Monte Carlo cross-validation; Arlot & Celisse, 2010)
#' @param train user-specified training data: either a single vector, giving
#'   one split, or a list of vectors, giving one split per element. Each
#'   vector is either a logical vector of length \code{nrow(data)}, or row
#'   numbers of \code{data}, identifying its training rows; all other rows
#'   are its validation rows. Defaults to \code{NULL}; if supplied,
#'   \code{folds}, \code{ratio} and \code{seed} are ignored for forming
#'   splits
#' @param group a character string naming a variable in \code{data} whose
#'   values are kept together when splitting, e.g. \code{"year"}, so that
#'   dependent observations are not split between training and validation data;
#'   defaults to \code{NULL}, which splits by row
#' @param rho0 a scalar or vector of initial log smoothing parameters; defaults
#'   to \code{NULL}, in which case REML estimates from a fit to all \code{data},
#'   plus \code{rho0.offset}, are used
#' @param rho0.offset a scalar added to the REML log smoothing parameters to
#'   give the starting values when \code{rho0 = NULL}; defaults to 0. Positive
#'   values start from smoother fits, which can help avoid an infinite
#'   criterion at the start when validation data fall beyond an estimated
#'   endpoint, e.g. for GPD or GEV models with negative shape
#' @param seed an integer seed for forming the splits; defaults to \code{NULL}
#' @param sp.exponent a scalar \eqn{a} such that the final smoothing parameters
#'   are multiplied by \eqn{(n / \bar n_{train})^a}; defaults to 0 (no
#'   adjustment); 1/5 is the asymptotic rate for second-derivative penalties
#' @param Vrho logical: should an approximate variance for the selected log
#'   smoothing parameters be estimated? Defaults to \code{FALSE}; see Details
#' @param Vrho.tol a scalar: eigenvalues of the criterion's Hessian below
#'   \code{Vrho.tol} times the largest are raised to that value before
#'   inversion, which bounds \eqn{V_\rho} where the criterion is nearly flat;
#'   defaults to 1e-3; see Details
#' @param Vrho.maxsd \code{NULL} (default) or a scalar: if given, the
#'   standard deviation of each log smoothing parameter from \eqn{V_\rho} is
#'   capped at \code{Vrho.maxsd}, keeping their correlations; see Details
#' @param gradtol a scalar: the outer optimisation is considered converged if
#'   the largest absolute element of the criterion's gradient is at most
#'   \code{gradtol}; defaults to 5e-2. If it is not, BFGS is restarted (see
#'   \code{restarts}), and if it still is not, a warning is given and
#'   \eqn{V_\rho} is not computed
#' @param restarts an integer: the maximum number of times BFGS is restarted,
#'   with a fresh Hessian approximation, from its last point, if it stops with
#'   gradient above \code{gradtol}; defaults to 1
#' @param inner.itlim an integer: the iteration limit for retried inner
#'   (penalised Newton) fits of a split, used when a fit warm-started from the
#'   previous coefficients fails or does not converge; defaults to 1000; see
#'   Details
#' @param inner.gradtol \code{NULL} (default) or a scalar: the gradient
#'   tolerance for the splits' inner fits; \code{NULL} uses that of
#'   \code{evgam.control()$inner} divided by 100, so that the criterion is
#'   less noisy; inner fits are judged converged when their largest absolute
#'   gradient is below it
#' @param approx \code{"exact"} (default), \code{"onestep"} or
#'   \code{"quadratic"}: whether each split's training fit is found exactly,
#'   by refitting, or approximated by \code{nsteps} Newton steps from the fit
#'   to all data, as in neighbourhood cross-validation, or by one Newton step
#'   with the validation loss replaced by its quadratic approximation about
#'   the fit to all data, as in Wood's (2026) QNCV; see Details
#' @param nsteps a positive integer: the number of Newton steps for
#'   \code{approx = "onestep"}; defaults to 1; \code{approx = "quadratic"}
#'   always takes one step
#' @param fd.eps a scalar: the step in the log smoothing parameters for the
#'   central-difference gradient of the criterion with \code{approx =
#'   "onestep"}; defaults to 1e-3
#' @param holdout \code{"weights"} or \code{"subset"}: whether each split's
#'   training fit uses all rows, with the validation rows' weights reduced to
#'   \code{holdout.weight}, or only its training rows; see Details.
#'   \code{"weights"} needs a family whose likelihood uses weights (currently
#'   \code{"gev2"} and \code{"gpd2"}), and is the default for them;
#'   \code{"subset"} is the default otherwise
#' @param holdout.weight with \code{holdout = "weights"}, the weight, relative
#'   to their own, given to validation rows in each training fit; defaults to
#'   1e-2. With 0, validation rows only constrain the training fit to keep
#'   them within the support; see Details
#' @param init.hessian the outer BFGS iterations' starting inverse Hessian
#'   approximation: \code{"scaled"} (default), the identity scaled by
#'   \eqn{s^T y / y^T y} before the first update (Nocedal & Wright, 2006,
#'   eq. 6.20); \code{"identity"}, the identity, as for \link{evgam}; or,
#'   with \code{approx = "exact"}, \code{"full"}, the inverse of the
#'   criterion's Hessian, found by central differences of its gradient, which
#'   costs \eqn{2 \times} (number of smoothing parameters) evaluations of
#'   the criterion and its gradient at the start, and at each restart
#' @param sandwich \code{FALSE} (default), \code{TRUE} or a character string
#'   giving \code{type} for \link{evgam_sandwich}, which is then applied to the
#'   final fit with clusters given by \code{group}; \code{TRUE} means
#'   \code{"magnitude"}
#' @param outer.control a list of control parameters for the outer (BFGS)
#'   iterations, overriding those of \code{evgam.control()$outer}, except
#'   their gradient tolerance, which is \code{gradtol}
#' @param trace an integer: \code{trace > 0} reports outer iterations; defaults to 0
#' @param ... further arguments passed to \link{evgam}, except \code{sp}
#'
#' @details
#'
#' Each split's training model is set up once, with \link{evgam}, so its basis,
#' penalties and validation design matrices are fixed. Subsequent evaluations
#' of the criterion only re-run the penalised inner Newton iterations, each
#' starting from the previous accepted coefficients for that split. If such a
#' fit fails or does not converge, it is continued from where it got to with
#' iteration limit \code{inner.itlim}. Splits still unconverged are then
#' refitted from the average of the other splits' converged coefficients at
#' the same smoothing parameters, which is close to a fit to all data, and
#' then from their own initial coefficients; of these attempts, a converged
#' fit with the lowest penalised negative log-likelihood is kept. The criterion's
#' gradient assumes each split's coefficients are at their penalised optimum,
#' so the number of inner fits that did not converge at the selected
#' smoothing parameters, and over all evaluations, are returned in
#' \code{cv$inner}, with each split's largest absolute inner gradient at the
#' selected smoothing parameters, and a warning is given if any did not converge at the
#' selected smoothing parameters.
#'
#' With \code{Vrho = TRUE} the selected log smoothing parameters are treated as
#' an M-estimator: the criterion's gradient is decomposed into contributions
#' \eqn{\psi_u} from each validation unit \eqn{u} (each \code{group} value, or
#' each row if \code{group = NULL}), giving
#' \eqn{V_\rho \approx H_{cv}^{-1} \{\sum_u \psi_u \psi_u^T\} H_{cv}^{-1}}, where
#' \eqn{H_{cv}} is the Hessian of the criterion, found by central differences
#' of its analytic gradient. This is approximate: it treats the \eqn{\psi_u}
#' as independent, ignoring that units in the same validation set share a
#' training fit.
#'
#' The outer BFGS iterations accept a step that reduces the criterion even if
#' it fails the curvature condition for updating the inverse Hessian
#' approximation, skipping the update; and if they would otherwise stop
#' with gradient above \code{gradtol}, they reset the approximation to a
#' scaled identity and continue, up to five times. The number of resets and
#' skipped updates are returned in \code{cv$optim}.
#'
#' This approximation assumes the selected log smoothing parameters are a
#' stationary point of the criterion. The outer BFGS iterations can stop
#' short of one, typically on a nearly flat ridge as a smoothing parameter
#' approaches the "completely smooth" edge of its range. If, at the end, the
#' largest absolute gradient exceeds \code{gradtol}, BFGS is restarted from
#' its last point, up to \code{restarts} times, and the best point is kept.
#' If the gradient still exceeds \code{gradtol}, a warning is given and
#' \eqn{V_\rho} is not computed, as it would be unreliable and can be
#' arbitrarily large. Whether the optimisation converged, and how many
#' restarts were used, are returned as \code{cv$converged} and
#' \code{cv$restarts}.
#'
#' \eqn{H_{cv}^{-1}} is formed from the eigen-decomposition of \eqn{H_{cv}},
#' with eigenvalues below \code{Vrho.tol} times the largest raised to that
#' value. Directions in which the criterion is nearly flat then contribute a
#' bounded amount to \eqn{V_\rho}, rather than an arbitrarily large one. The
#' number of eigenvalues raised is returned as \code{cv$Vrho_dropped}. If
#' \code{Vrho.maxsd} is given, any log smoothing parameter whose standard
#' deviation exceeds it has its row and column of \eqn{V_\rho} scaled down so
#' that it equals \code{Vrho.maxsd}; the number scaled is returned as
#' \code{cv$Vrho_scaled}.
#'
#' With \code{approx = "onestep"}, each evaluation of the criterion fits the
#' model to all data once, and approximates each split's training fit by
#' \code{nsteps} Newton steps on its training objective from the full fit,
#' as in neighbourhood cross-validation (Wood, 2026); the first is
#' \eqn{\hat\beta + (H - H_v)^{-1} g_v}, with \eqn{H} the penalised Hessian of
#' the full fit and \eqn{g_v} and \eqn{H_v} the gradient and Hessian of the
#' validation rows' negative log-likelihood. Each step is halved until the
#' training and validation negative log-likelihoods are finite, i.e. no
#' observation is outside the distribution's support, and later steps must
#' also not increase the training objective, beyond rounding; steps stop
#' early once the training gradient is below the inner gradient tolerance
#' (\code{inner.gradtol}), so a large \code{nsteps} costs little more than
#' the steps needed to converge. This is much cheaper than
#' refitting when there are many splits, e.g. one per year with \code{folds}
#' equal to the number of years, and is most accurate when each split's
#' validation data are a small part of the data. The criterion's gradient is
#' then found by central differences, \eqn{V_\rho} isn't available, and the
#' numbers of halved steps, splits with no valid step, failed solves, and
#' splits whose steps stopped early on convergence are returned as
#' \code{cv$linesearch}.
#'
#' With \code{approx = "quadratic"}, each split's leave-out coefficients are
#' approximated by one Newton step from the fit to all data, as above but
#' without step halving, and each validation row's negative log-likelihood is
#' replaced by its second-order Taylor expansion about the fit to all data,
#' \eqn{l_v(\hat\beta) + g_v^T\delta + \delta^T H_v \delta / 2}, with
#' \eqn{\delta} the step. This is Wood's (2026) quadratic approximation: it
#' is always finite, even where the step would put validation data outside
#' the distribution's support, and smooth in the smoothing parameters, but it
#' is no longer the validation likelihood. As with \code{"onestep"}, the
#' criterion's gradient is by central differences and \eqn{V_\rho} isn't
#' available; \code{holdout} is ignored. The number of evaluations of a
#' split at which the step put validation data outside the support, i.e. at
#' which the exact one-step criterion would have been infinite, is returned
#' as \code{cv$linesearch["outside_support"]}.
#'
#' With \code{holdout = "weights"}, each training fit uses all rows, with
#' the validation rows' weights multiplied by \code{holdout.weight}, a small
#' \eqn{\epsilon}, and the validation criterion uses all rows with the
#' training rows' weights set to zero. Where the distribution's support
#' depends on its parameters (e.g. a GEV or GPD endpoint), a training fit to
#' the training rows alone can exclude validation data, whose likelihood is
#' then zero, so the criterion is infinite. The validation rows' log-likelihood
#' tends to \eqn{-\infty} at the boundary of the support (for the GEV and GPD
#' with shape above -1), so \eqn{\epsilon} times it acts as a log-barrier:
#' the training fit keeps the validation data inside the support, and,
#' where they're not near its boundary, differs from the fit to the training
#' rows alone by \eqn{O(\epsilon)}. Each training fit is then a stationary
#' point, the criterion is finite and smooth in the smoothing parameters, and
#' its gradient is as for \code{"subset"}, with the training Hessian
#' including the validation rows' \eqn{\epsilon}-weighted contribution. As
#' \eqn{\epsilon \to 0}, the training fit tends to the training-rows fit
#' constrained to keep all data within the support. With \code{holdout.weight
#' = 0}, that constraint is imposed directly: where it binds, the training fit
#' is at the boundary rather than a stationary point, such fits are reported
#' as not converged in \code{cv$inner}, and the criterion's gradient there is
#' wrong, so the outer iterations may not converge. A validation point that
#' the barrier keeps inside the support sits at a distance from its boundary
#' roughly proportional to \eqn{\epsilon}, so its contribution to the
#' criterion is roughly capped at a multiple of \eqn{-\log\epsilon}, and the
#' barrier's curvature grows like \eqn{1/\epsilon}: smaller \eqn{\epsilon}
#' gives a criterion with sharper kinks, as points move into and out of that
#' state, and worse-conditioned training fits, while larger \eqn{\epsilon}
#' lets the validation rows contribute more to the training fits. The
#' default, 1e-2, balanced these in simulations with GEV and GPD shape -0.4:
#' the outer optimization converged as often as with 1e-3 and 1e-4, training
#' fits converged more readily, and estimates were as accurate or slightly
#' more accurate. Where the
#' support constraint didn't bind, small weights gave the same estimates as
#' \code{holdout = "subset"}. Fits use all rows, so
#' each costs about as much as a fit to all data. With \code{approx =
#' "onestep"} or \code{"quadratic"}, \code{holdout} is ignored: every step is
#' already checked against all rows' support.
#'
#' Splits are formed in one of three ways: K-fold cross-validation, in which
#' units are assigned at random to \code{folds} folds, each held out in turn
#' (the default); repeated random splits, with \code{ratio}; or splits given
#' by the user, with \code{train}. If \code{group} is supplied with
#' \code{train}, a warning is given if any value of \code{group} has rows in
#' both the training and validation data of a split, as dependent data would
#' then be split between them.
#'
#' @references
#'
#' Nocedal, J., & Wright, S. J. (2006). Numerical Optimization (2nd ed.).
#' Springer.
#'
#' Wood, S. N. (2026). On neighbourhood cross validation. Statistical
#' Science, 41(4), 827-846.
#'
#' Arlot, S., & Celisse, A. (2010). A survey of cross-validation procedures
#' for model selection. Statistics Surveys, 4, 40-79.
#'
#' @return An object of class \code{evgam} with an additional component
#'   \code{cv} containing the selected log smoothing parameters, the
#'   cross-validation criterion and its gradient, whether the optimisation
#'   converged and how many restarts it used, the splits used, the outer
#'   iteration report and, if requested and the optimisation converged,
#'   \code{Vrho}.
#'
#' @seealso \link{evgam}, \link{evgam_sandwich}
#'
#' @examples
#'
#' \donttest{
#'
#' data(COprcp)
#' COprcp$year <- format(COprcp$date, "%Y")
#' COprcp_gev <- aggregate(prcp ~ year + meta_row, COprcp, max)
#' COprcp_gev <- cbind(COprcp_gev, COprcp_meta[COprcp_gev$meta_row,])
#' fmla_gev2 <- list(prcp ~ s(lon, lat, k=30) + s(elev, bs="cr"), ~ s(lon, lat, k=20), ~ 1)
#' m_cv <- cvevgam(fmla_gev2, COprcp_gev, family="gev2", folds=5, group="year",
#'                 seed=1, Vrho=TRUE, sandwich=TRUE)
#' m_cv$cv$rho
#' m_cv$sandwich$k
#'
#' ## ten random 80/20 splits of years
#' m_cv2 <- cvevgam(fmla_gev2, COprcp_gev, family="gev2", folds=10, ratio=4,
#'                  group="year", seed=1)
#'
#' ## user-specified splits: train on all but one decade, for each decade
#' decade <- substr(COprcp_gev$year, 1, 3)
#' train <- lapply(unique(decade), function(d) decade != d)
#' m_cv3 <- cvevgam(fmla_gev2, COprcp_gev, family="gev2", train=train,
#'                  group="year")
#'
#' }
#'
#' @importFrom stats predict
#' @export
#'
cvevgam <- function(formula, data, family = "gev", folds = 5, ratio = NULL,
                    train = NULL, group = NULL, rho0 = NULL, rho0.offset = 0, seed = NULL,
                    sp.exponent = 0, Vrho = FALSE, Vrho.tol = 1e-3, Vrho.maxsd = NULL,
                    gradtol = 5e-2, restarts = 1, inner.itlim = 1e3, inner.gradtol = NULL,
                    approx = c("exact", "onestep", "quadratic"), nsteps = 1, fd.eps = 1e-3,
                    holdout = c("weights", "subset"), holdout.weight = 1e-2,
                    init.hessian = c("scaled", "identity", "full"), sandwich = FALSE, outer.control = list(), trace = 0, ...) {

  ## checks

  dots <- list(...)
  approx <- match.arg(approx)
  init.hessian <- match.arg(init.hessian)
  holdout <- .cv.holdout(match.arg(holdout), !missing(holdout), family, holdout.weight)
  if (approx == "onestep" && (nsteps < 1 || nsteps != round(nsteps)))
    stop("'nsteps' should be a positive integer")
  if (approx == "quadratic")
    nsteps <- 1
  if (approx != "exact" && Vrho) {
    warning("cvevgam(): Vrho isn't available with approx = '", approx, "', so is ignored",
            call. = FALSE)
    Vrho <- FALSE
  }
  if (!is.null(dots$sp))
    stop("'sp' is chosen by cross-validation, so can't be supplied to cvevgam()")
  if (isTRUE(dots$compact) || isTRUE(dots$sparse))
    stop("cvevgam() doesn't currently support compact = TRUE or sparse = TRUE")
  if (!is.null(dots$args$sandwich) || length(dots$sandwich.args) > 0)
    stop("Use cvevgam(..., sandwich = TRUE) rather than evgam's sandwich adjustment")
  if (family == "pp")
    stop("cvevgam() doesn't currently support family = 'pp'")
  if (!is.null(group) && !(group %in% names(data)))
    stop(paste0("'", group, "' not in names(data)"))
  if (is.null(train) && is.null(ratio) && folds < 2)
    stop("Need folds >= 2 for K-fold cross-validation")
  if (is.null(train) && !is.null(ratio) && ratio <= 0)
    stop("Need ratio > 0")
  if (isTRUE(sandwich))
    sandwich <- "magnitude"
  if (!identical(sandwich, FALSE)) {
    sandwich <- match.arg(sandwich, c("magnitude", "full", "jackknife"))
    if (is.null(group))
      stop("sandwich adjustment needs 'group' to identify independent clusters")
  }
  train <- .cv.train(train, nrow(data))
  removeData <- isTRUE(dots$removeData)
  dots$removeData <- NULL
  fitargs <- list(formula = formula, family = family, dots = dots)

  ## reference REML fit, which gives the penalties, the starting values and
  ## the rows used; row numbers are carried through it so that 'train' can
  ## be matched to the rows that it keeps

  if (!is.null(train))
    data$.cv_row <- seq_len(nrow(data))
  m0 <- .cv.evgam(fitargs, data, NULL)
  if (is.null(m0$Sdata))
    stop("Model has no smooth terms, so there's nothing to cross-validate")
  data <- m0$data
  w0 <- .cv.weights(m0, nrow(data))
  rho_reml <- .cv.rho_reml(m0$Sdata, m0$sp)
  rho0 <- .cv.rho0(rho0, rho_reml, rho0.offset)
  units <- if (is.null(group)) seq_len(nrow(data)) else data[[group]]
  valid <- .cv.splits(units, folds, ratio, train, data$.cv_row, group, seed)
  data$.cv_row <- NULL

  ## set up the splits once; the criterion and its gradient, .cv0() and
  ## .cv1(), then take the same arguments as .reml0() and .reml1()

  likfns <- m0$likfns
  Sdata <- m0$Sdata
  likdata <- .cv.control(m0$likdata, inner.gradtol)
  likdata$cv <- .cv.setup(m0, data, w0, units, valid, rho0, fitargs, approx, nsteps,
                          fd.eps, holdout, holdout.weight, inner.gradtol, inner.itlim)
  f0 <- .cv0(rho0, likfns, likdata, Sdata)
  if (!is.null(attr(f0, "fail")))
    stop("CV criterion not finite at rho0: ", attr(f0, "fail"))

  ## outer iterations, and checks at the selected smoothing parameters

  opt <- .cv.optim(rho0, likfns, likdata, Sdata, outer.control, gradtol, restarts, trace,
                   if (approx == "exact" || init.hessian != "full") init.hessian else "scaled")
  f1 <- .cv0(structure(as.vector(opt$par), beta = opt$beta), likfns, likdata, Sdata)
  .cv.warn(f1, likdata, opt, gradtol, Vrho)
  converged <- max(abs(opt$gradient)) <= gradtol
  Vr <- if (Vrho && converged)
    .cv.Vrho(opt, likfns, likdata, Sdata, Vrho.tol, Vrho.maxsd)

  ## final fit to all data

  A <- likdata$cv$A
  ntrain <- mean(sapply(valid, function(v) sum(!v)))
  rho_hat <- as.vector(opt$par) + sp.exponent * log(nrow(data) / ntrain)
  out <- .cv.evgam(fitargs, data, exp(as.vector(rho_hat %*% A)), trace = trace,
                   removeData = removeData)
  counts <- as.list(likdata$cv$counts)
  out$cv <- list(rho = as.vector(opt$par), rho_final = rho_hat, rho_reml = rho_reml,
                 criterion = as.numeric(opt$objective), gradient = opt$gradient,
                 report = opt$report, iterations = opt$iterations,
                 converged = converged, restarts = opt$restarts,
                 optim = list(report = opt$report, resets = opt$resets,
                              skipped_updates = opt$skipped_updates),
                 approx = approx, holdout = holdout,
                 holdout.weight = if (holdout == "weights") holdout.weight,
                 nsteps = if (approx != "exact") nsteps,
                 linesearch = if (approx != "exact")
                   unlist(counts[c("halved", "no_valid_step", "solve_failed",
                                   "stopped_converged",
                                   if (approx == "quadratic") "outside_support")]),
                 inner = list(nonconv_final = attr(f1, "nonconv"), nonconv = counts$nonconv,
                              nfits = counts$nfits, maxgrad_final = attr(f1, "inner_maxgrad")),
                 Vrho = Vr$V, Vrho_dropped = Vr$dropped, Vrho_scaled = Vr$scaled,
                 valid = valid, folds = if (is.null(train)) folds else length(valid),
                 ratio = if (is.null(train)) ratio, train = !is.null(train),
                 group = group, sp.exponent = sp.exponent)

  ## optional cluster-robust variance on the final fit

  if (!identical(sandwich, FALSE)) {
    if (removeData)
      stop("sandwich adjustment needs removeData = FALSE")
    out <- evgam_sandwich(out, id = group, type = sandwich)
  }

  out
}

## ---- set-up ------------------------------------------------------------------------

## holdout = "weights" needs a family whose likelihood uses weights

.cv.holdout <- function(holdout, given, family, weight) {
  weight_families <- c("gev2", "gpd2")
  if (holdout == "weights" && !(family %in% weight_families)) {
    if (given)
      stop("holdout = 'weights' needs a family whose likelihood uses weights: ",
           paste(weight_families, collapse = ", "))
    holdout <- "subset"
  }
  if (!is.numeric(weight) || length(weight) != 1 || weight < 0 || weight >= 1)
    stop("'holdout.weight' should be a single number in [0, 1)")
  holdout
}

## user-specified training rows, as a list of logical vectors over the rows
## of the original data

.cv.train <- function(train, n) {
  if (is.null(train))
    return(NULL)
  if (!is.list(train))
    train <- list(train)
  lapply(seq_along(train), function(f) {
    tr <- train[[f]]
    if (is.logical(tr)) {
      if (length(tr) != n || anyNA(tr))
        stop("logical 'train' vectors should have length nrow(data) and no NAs (split ", f, ")")
      return(tr)
    }
    if (!is.numeric(tr) || anyNA(tr) || any(tr < 1) || any(tr > n) || any(tr != round(tr)))
      stop("'train' should give row numbers of 'data' (split ", f, ")")
    seq_len(n) %in% tr
  })
}

## an evgam() fit with given smoothing parameters; w gives observation
## weights, one row per row of data, replacing any in the arguments

.cv.evgam <- function(fitargs, data, sp, w = NULL, trace = -1, removeData = FALSE) {
  d <- fitargs$dots
  if (!is.null(w))
    d$args <- c(d$args[setdiff(names(d$args), "weights")], list(weights = w))
  do.call(evgam, c(list(formula = fitargs$formula, data = data, family = fitargs$family,
                        sp = sp, trace = trace, removeData = removeData), d))
}

## observation weights of the rows used by a fit, one row per row of data

.cv.weights <- function(m, n) {
  w <- m$likdata$args$weights
  w <- if (is.null(w)) matrix(1, n, ncol(as.matrix(m$likdata$y))) else as.matrix(w)
  if (nrow(w) != n)
    stop("can't match the fit's weights to the rows of 'data'")
  w
}

## REML log smoothing parameters, one per free smoothing parameter, undoing
## .finalise()'s reordering

.cv.rho_reml <- function(Sdata, sp) {
  A <- attr(Sdata, "A")
  rho_S <- numeric(ncol(A))
  rho_S[attr(Sdata, "rho_rep")] <- log(sp)
  apply(A, 1, function(a) rho_S[which(a == 1)[1]])
}

.cv.rho0 <- function(rho0, rho_reml, offset) {
  if (is.null(rho0))
    return(rho_reml + offset)
  if (length(rho0) == 1)
    rho0 <- rep(rho0, length(rho_reml))
  if (length(rho0) != length(rho_reml))
    stop(paste("rho0 should have length 1 or", length(rho_reml)))
  as.vector(rho0)
}

## training/validation splits, as logical vectors over the rows used that
## identify validation rows; 'row' maps these to the rows of the original data

.cv.splits <- function(units, folds, ratio, train, row, group, seed) {
  u <- unique(units)
  if (!is.null(seed))
    set.seed(seed)
  if (is.null(train)) {
    if (is.null(ratio)) {
      if (length(u) < folds)
        stop("Fewer units to split than folds")
      fid <- sample(rep_len(seq_len(folds), length(u)))
      return(lapply(seq_len(folds), function(f) units %in% u[fid == f]))
    }
    nv <- round(length(u) / (1 + ratio))
    if (nv < 1 || nv >= length(u))
      stop("'ratio' leaves an empty training or validation set")
    return(replicate(folds, units %in% sample(u, nv), simplify = FALSE))
  }
  if (is.null(row)) {
    if (length(units) != length(train[[1]]))
      stop("can't match rows of 'data' to those used for fitting; ",
           "remove rows with missing values from 'data' before using 'train'")
    row <- seq_along(units)
  }
  valid <- lapply(seq_along(train), function(f) {
    v <- !train[[f]][row]
    if (all(v) || !any(v))
      stop("split ", f, " of 'train' gives an empty training or validation set")
    v
  })
  if (!is.null(group)) {
    split_grp <- sapply(valid, function(v) any(units[v] %in% units[!v]))
    if (any(split_grp))
      warning("in split(s) ", paste(which(split_grp), collapse = ", "),
              " of 'train', some values of '", group, "' have rows in both ",
              "training and validation data")
  }
  valid
}

## inner fits judged converged by their final gradient, with a tighter
## tolerance than for REML, so that the criterion is less noisy

.cv.control <- function(likdata, inner.gradtol) {
  likdata$control$inner$strict_conv <- TRUE
  likdata$control$inner$gradtol <- if (is.null(inner.gradtol))
    likdata$control$inner$gradtol / 100 else inner.gradtol
  likdata
}

## likdata, in unscaled form, for data dv evaluated with fit m's basis

.cv.vlik <- function(m, dv, w) {
  ld <- m$likdata
  Xv <- predict(m, newdata = dv, type = "lpmatrix")
  ld$X <- lapply(Xv, as.matrix)
  names(Xv) <- paste0("X", seq_along(Xv))
  ld[names(Xv)] <- Xv
  ld$y <- as.matrix(dv[, m$response.name, drop = FALSE])
  ld$nobs <- nrow(ld$y)
  ld$dupid <- 0
  ld$duplicate <- 0
  ld$args$weights <- w
  ld$k <- 1
  ld
}

## everything the criterion needs, which is stored as likdata$cv: for exact
## training fits, each split's likdata, likfns, penalties, starting
## coefficients, validation likdata and validation units; for approximate
## ones, likdata for all rows and for each split's validation rows; and
## counts of inner fits and Newton steps, in an environment so that they
## accumulate over evaluations

.cv.setup <- function(m0, data, w0, units, valid, rho0, fitargs, approx, nsteps, fd.eps,
                      holdout, holdout.weight, inner.gradtol, inner.itlim) {
  A <- attr(m0$Sdata, "A")
  counts <- new.env()
  for (nm in c("nonconv", "nfits", "halved", "no_valid_step", "solve_failed",
               "stopped_converged", "outside_support"))
    assign(nm, 0, envir = counts)
  cv <- list(A = A, approx = approx, nsteps = nsteps, fd.eps = fd.eps,
             itlim = inner.itlim, counts = counts)
  if (approx != "exact") {
    cv$ld_all <- .cv.vlik(m0, data, w0)
    cv$beta0 <- as.vector(m0$coefficients)
    if (!isTRUE(all.equal(as.numeric(m0$likfns$d0(cv$beta0, cv$ld_all)),
                          as.numeric(m0$likfns$d0(cv$beta0, m0$likdata)), tolerance = 1e-8)))
      stop("approx = '", approx, "' doesn't support this fit")
    ## only the left-out rows, whatever holdout: each step is already
    ## checked against all rows' support
    cv$vld <- lapply(valid, function(v) .cv.vlik(m0, data[v, , drop = FALSE],
                                                 w0[v, , drop = FALSE]))
    return(cv)
  }
  sp0 <- exp(as.vector(rho0 %*% A))
  cv$folds <- lapply(valid, function(v) {
    ## holdout = "subset": fit the training rows; "weights": fit all rows,
    ## with the validation rows' weights multiplied by holdout.weight, and
    ## evaluate all rows, with the training rows' weights zero
    sub <- holdout == "subset"
    m <- if (sub) .cv.evgam(fitargs, data[!v, , drop = FALSE], sp0, w0[!v, , drop = FALSE]) else
      .cv.evgam(fitargs, data, sp0, w0 * ifelse(v, holdout.weight, 1))
    list(ld = .cv.control(m$likdata, inner.gradtol), fns = m$likfns, Sdata = m$Sdata,
         beta = as.vector(m$coefficients),
         vld = if (sub) .cv.vlik(m, data[v, , drop = FALSE], w0[v, , drop = FALSE]) else
           .cv.vlik(m, data, w0 * v),
         units = if (sub) units[v] else units)
  })
  cv
}

## ---- inner fits ----------------------------------------------------------------------

## a penalised Newton fit, optionally with a different iteration limit

.cv.inner <- function(start, likdata, likfns, itlim = NULL) {
  ctrl <- likdata$control$inner
  if (!is.null(itlim))
    ctrl$itlim <- itlim
  try(.newton_step(start, .nllh.pen, .search.pen, likdata = likdata, likfns = likfns,
                   control = ctrl), silent = TRUE)
}

.cv.bad <- function(fit) inherits(fit, "try-error") || !isTRUE(fit$gradconv)

## the better of two fits: a converged one, then the lower penalised negative
## log-likelihood

.cv.best <- function(a, b, likdata, likfns) {
  if (.cv.bad(a) != .cv.bad(b))
    return(if (.cv.bad(a)) b else a)
  pnll <- vapply(list(a, b), function(fit) {
    if (inherits(fit, "try-error")) return(Inf)
    v <- try(as.numeric(.nllh.pen(fit$par, likdata = likdata, likfns = likfns)), silent = TRUE)
    if (inherits(v, "try-error") || !is.finite(v)) Inf else v
  }, numeric(1))
  if (pnll[2] < pnll[1]) b else a
}

## while fit fails or hasn't converged, refits from each of 'starts' in
## turn, with iteration limit itlim, keeping the best

.cv.refit <- function(fit, starts, likdata, likfns, itlim) {
  for (s in starts) {
    if (!.cv.bad(fit))
      break
    fit <- .cv.best(fit, .cv.inner(s, likdata, likfns, itlim), likdata, likfns)
  }
  fit
}

## a fit warm-started from beta, continued from where it got to, with
## iteration limit itlim, then refitted from 'starts', if necessary

.cv.fit <- function(beta, starts, likdata, likfns, itlim) {
  fit <- .cv.inner(beta, likdata, likfns)
  starts <- c(list(if (inherits(fit, "try-error")) beta else fit$par), starts)
  .cv.refit(fit, starts, likdata, likfns, itlim)
}

## a negative log-likelihood, Inf if it can't be evaluated

.cv.nll <- function(beta, likdata, likfns) {
  v <- try(as.numeric(likfns$d0(beta, likdata)), silent = TRUE)
  if (inherits(v, "try-error") || !is.finite(v) || v >= 1e20) Inf else v
}

.cv.count <- function(counts, nm, by = 1)
  assign(nm, get(nm, envir = counts) + by, envir = counts)

## ---- criterion and gradient, with the arguments of .reml0() and .reml1() --------------

## likdata$cv is set up by .cv.setup(); with approximate training fits,
## likfns, likdata and Sdata are those of the fit to all data; coefficients
## are passed between evaluations through attr(pars, "beta"), and the inner
## fits' gradients are returned as attr(, "gradient"), for .BFGS()'s trace

.cv0 <- function(pars, likfns, likdata, Sdata) {
  if (likdata$cv$approx == "exact")
    .cv0.exact(pars, likdata$cv)
  else
    .cv0.approx(pars, likfns, likdata, Sdata)
}

.cv1 <- function(pars, likfns, likdata, Sdata) {
  if (likdata$cv$approx == "exact")
    return(.cv1.exact(pars, likdata$cv))
  ## central differences, warm-started from the same coefficients
  h <- likdata$cv$fd.eps
  beta <- attr(pars, "beta")
  vapply(seq_along(pars), function(i) {
    p <- as.vector(pars)
    f <- vapply(c(h, -h), function(e)
      as.numeric(.cv0(structure(replace(p, i, p[i] + e), beta = beta), likfns, likdata, Sdata)),
      numeric(1))
    (f[1] - f[2]) / (2 * h)
  }, numeric(1))
}

.cv.rho <- function(pars, cv) as.vector(as.vector(pars) %*% cv$A)

## exact training fits: warm-started refits of each split

.cv0.exact <- function(pars, cv) {
  sp <- exp(.cv.rho(pars, cv))
  beta0 <- attr(pars, "beta")
  if (is.null(beta0))
    beta0 <- lapply(cv$folds, "[[", "beta")
  lds <- lapply(cv$folds, function(fd) { fd$ld$S <- .makeS(fd$Sdata, sp); fd$ld })
  ## pass 1: from each split's previous coefficients
  fits <- lapply(seq_along(lds), function(f)
    .cv.fit(beta0[[f]], list(), lds[[f]], cv$folds[[f]]$fns, cv$itlim))
  ## pass 2, for splits still unconverged: from the average of the other
  ## splits' converged coefficients, which is close to a fit to all data,
  ## then from the split's setup coefficients
  ok <- !vapply(fits, .cv.bad, logical(1))
  for (f in which(!ok)) {
    others <- setdiff(which(ok), f)
    starts <- list(cv$folds[[f]]$beta)
    if (length(others))
      starts <- c(list(Reduce("+", lapply(fits[others], "[[", "par")) / length(others)), starts)
    fits[[f]] <- .cv.refit(fits[[f]], starts, lds[[f]], cv$folds[[f]]$fns, cv$itlim)
  }
  ## criterion and diagnostics
  val <- 0
  nonconv <- 0
  for (f in seq_along(fits)) {
    fit <- fits[[f]]
    .cv.count(cv$counts, "nfits")
    if (inherits(fit, "try-error"))
      return(structure(1e20, beta = beta0,
                       fail = paste0("inner fit failed for split ", f, ": ",
                                     conditionMessage(attr(fit, "condition")))))
    if (!isTRUE(fit$gradconv)) {
      nonconv <- nonconv + 1
      .cv.count(cv$counts, "nonconv")
    }
    vf <- as.numeric(cv$folds[[f]]$fns$d0(fit$par, cv$folds[[f]]$vld))
    if (!is.finite(vf) || vf >= 1e20)
      return(structure(1e20, beta = beta0,
                       fail = paste0("validation negative log-likelihood is not finite for split ", f,
                                     ": some validation observations have zero likelihood under ",
                                     "the training fit (e.g. beyond an estimated GPD/GEV endpoint)")))
    val <- val + vf
  }
  structure(val, beta = lapply(fits, "[[", "par"), nonconv = nonconv,
            gradient = unlist(lapply(fits, "[[", "gradient")),
            inner_maxgrad = vapply(fits, function(z)
              if (is.null(z$maxgrad)) max(abs(z$gradient)) else z$maxgrad, numeric(1)))
}

## split f's coefficients and their derivatives with respect to rho

.cv.dbeta <- function(pars, cv, f) {
  rho <- .cv.rho(pars, cv)
  fd <- cv$folds[[f]]
  beta <- attr(pars, "beta")[[f]]
  spSl <- Map("*", attr(fd$Sdata, "Sl"), exp(rho))
  fd$ld$S <- Reduce("+", spSl)
  Hd <- .Hdata(.hess.pen(beta, fd$ld, fd$fns))
  list(fd = fd, beta = beta, db = as.matrix(.d1beta(rho, beta, spSl, Hd)$d1))
}

## gradient, by implicit differentiation, at the coefficients found by
## .cv0.exact() at pars; with units = TRUE, its contributions from each
## validation unit (rows: units; columns: pars)

.cv1.exact <- function(pars, cv, units = FALSE) {
  out <- if (units) NULL else numeric(nrow(cv$A))
  for (f in seq_along(cv$folds)) {
    p <- .cv.dbeta(pars, cv, f)
    if (units) {
      U <- as.matrix(.gH.nopen(p$beta, p$fd$vld, p$fd$fns, sandwich = TRUE)[[1]])
      out <- rbind(out, rowsum(t(cv$A %*% crossprod(p$db, U)), p$fd$units))
    } else {
      gv <- as.vector(.gH.nopen(p$beta, p$fd$vld, p$fd$fns, deriv = 1)[[1]])
      out <- out + as.vector(cv$A %*% crossprod(p$db, gv))
    }
  }
  if (units) rowsum(out, rownames(out)) else out
}

## approximate training fits: the model is fitted to all data, and each
## split's training fit is approximated by Newton steps from that fit, as in
## neighbourhood cross-validation (Wood, 2026); see .cv.steps()

.cv0.approx <- function(pars, likfns, likdata, Sdata) {
  cv <- likdata$cv
  likdata$S <- .makeS(Sdata, exp(.cv.rho(pars, cv)))
  beta0 <- attr(pars, "beta")
  if (is.null(beta0) || is.list(beta0))
    beta0 <- cv$beta0
  fit <- .cv.fit(beta0, list(cv$beta0), likdata, likfns, cv$itlim)
  .cv.count(cv$counts, "nfits")
  if (inherits(fit, "try-error"))
    return(structure(1e20, beta = beta0, fail = "full-data fit failed"))
  nonconv <- as.numeric(!isTRUE(fit$gradconv))
  .cv.count(cv$counts, "nonconv", nonconv)
  S <- as.matrix(likdata$S)
  gH <- .gH.nopen(fit$par, cv$ld_all, likfns)
  val <- 0
  for (f in seq_along(cv$vld)) {
    vf <- .cv.steps(fit$par, gH, S, cv$vld[[f]], cv, likfns,
                    likdata$control$inner$gradtol)
    if (!is.finite(vf))
      return(structure(1e20, beta = fit$par,
                       fail = paste0("validation negative log-likelihood is not finite for split ", f)))
    val <- val + vf
  }
  structure(val, beta = fit$par, nonconv = nonconv, gradient = fit$gradient,
            inner_maxgrad = if (is.null(fit$maxgrad)) NA else fit$maxgrad)
}

## one split's validation negative log-likelihood, with its training fit
## approximated by up to nsteps Newton steps from the fit to all data, beta.
## With g_v and H_v the gradient and Hessian of the validation rows'
## negative log-likelihood, the training objective's Newton step from b is
## b - (H_all + S - H_v)^{-1} (g_all + S b - g_v). Each step is halved until
## the training and validation negative log-likelihoods are finite and,
## after the first step, the training objective doesn't increase, beyond
## rounding. With approx = "quadratic", one step is taken without halving,
## and the validation negative log-likelihood at beta - step is replaced by
## its quadratic approximation about beta, which is always finite

.cv.steps <- function(beta, gH, S, vld, cv, likfns, gradtol) {
  b <- beta
  quad <- cv$approx == "quadratic"
  f_tr <- .cv.nll(b, cv$ld_all, likfns) - .cv.nll(b, vld, likfns) + .5 * sum(b * (S %*% b))
  for (s in seq_len(cv$nsteps)) {
    if (s > 1)
      gH <- .gH.nopen(b, cv$ld_all, likfns)
    gH_v <- .gH.nopen(b, vld, likfns)
    g_tr <- as.vector(gH[[1]]) + as.vector(S %*% b) - as.vector(gH_v[[1]])
    if (s > 1 && max(abs(g_tr)) < gradtol) {
      .cv.count(cv$counts, "stopped_converged")
      break
    }
    step <- try(as.vector(solve(as.matrix(gH[[2]]) + S - as.matrix(gH_v[[2]]), g_tr)),
                silent = TRUE)
    if (inherits(step, "try-error") || any(!is.finite(step))) {
      .cv.count(cv$counts, "solve_failed")
      break
    }
    if (quad) {
      if (!is.finite(.cv.nll(b - step, vld, likfns)))
        .cv.count(cv$counts, "outside_support")
      return(.cv.nll(beta, vld, likfns) - sum(as.vector(gH_v[[1]]) * step) +
               .5 * sum(step * (as.matrix(gH_v[[2]]) %*% step)))
    }
    alpha <- 1
    repeat {
      bn <- b - alpha * step
      v_val <- .cv.nll(bn, vld, likfns)
      v_tr <- .cv.nll(bn, cv$ld_all, likfns) - v_val + .5 * sum(bn * (S %*% bn))
      if (is.finite(v_val) && is.finite(v_tr) &&
          (s == 1 || v_tr <= f_tr + 1e-8 * (1 + abs(f_tr))))
        break
      alpha <- alpha / 2
      if (alpha < 1e-10)
        break
    }
    if (alpha < 1e-10) {
      .cv.count(cv$counts, "no_valid_step")
      break
    }
    if (alpha < 1)
      .cv.count(cv$counts, "halved")
    b <- bn
    f_tr <- v_tr
  }
  .cv.nll(b, vld, likfns)
}

## ---- outer iterations and diagnostics -------------------------------------------------

## BFGS, with safeguards that skip failed updates and reset rather than stop
## while the gradient is above gradtol; then restarts, with a fresh Hessian
## approximation, if it stopped short of a stationary point, e.g., on a
## nearly flat ridge as a smoothing parameter grows, keeping the best point

.cv.optim <- function(rho0, likfns, likdata, Sdata, outer.control, gradtol, restarts, trace,
                      init.hessian) {
  ctrl <- evgam.control(outer = outer.control)$outer
  ctrl$safe <- TRUE
  ctrl$stall_gradtol <- gradtol
  ctrl$scale0 <- init.hessian == "scaled"
  if (init.hessian == "full")
    ctrl$iH0 <- .cv.ihess(.cv.withbeta(rho0, NULL, likfns, likdata, Sdata),
                          likfns, likdata, Sdata)
  opt <- .BFGS(rho0, .cv0, .cv1, likfns = likfns, likdata = likdata, Sdata = Sdata,
               control = ctrl, trace = trace > 0)
  opt$restarts <- 0
  while (max(abs(opt$gradient)) > gradtol && opt$restarts < restarts) {
    if (trace > 0)
      cat("Restarting BFGS (", opt$restarts + 1, "): max |gradient| = ",
          signif(max(abs(opt$gradient)), 3), "\n", sep = "")
    p <- .cv.withbeta(opt$par, opt$beta, likfns, likdata, Sdata)
    if (init.hessian == "full")
      ctrl$iH0 <- .cv.ihess(p, likfns, likdata, Sdata)
    opt2 <- try(.BFGS(p, .cv0, .cv1, likfns = likfns, likdata = likdata, Sdata = Sdata,
                      control = ctrl, trace = trace > 0), silent = TRUE)
    if (inherits(opt2, "try-error") || as.numeric(opt2$objective) > as.numeric(opt$objective))
      break
    opt2$iterations <- opt$iterations + opt2$iterations
    opt2$restarts <- opt$restarts + 1
    opt <- opt2
  }
  opt
}

## pars with the coefficients found from those given, beta, attached

.cv.withbeta <- function(pars, beta, likfns, likdata, Sdata) {
  pars <- structure(as.vector(pars), beta = beta)
  attr(pars, "beta") <- attr(.cv0(pars, likfns, likdata, Sdata), "beta")
  pars
}

## Hessian of the criterion at p, with coefficients attached, by central
## differences of its analytic gradient

.cv.hess <- function(p, likfns, likdata, Sdata, h = 1e-3) {
  H <- sapply(seq_along(p), function(i) {
    g <- lapply(c(h, -h), function(e)
      .cv1.exact(.cv.withbeta(replace(p, i, p[i] + e), attr(p, "beta"),
                              likfns, likdata, Sdata), likdata$cv))
    (g[[1]] - g[[2]]) / (2 * h)
  })
  .5 * (H + t(H))
}

## a positive definite inverse of that Hessian, as BFGS's starting inverse
## Hessian approximation: absolute eigenvalues, with those below 1e-3 times
## the largest raised to that value; NULL, i.e., the identity, if it fails

.cv.ihess <- function(p, likfns, likdata, Sdata) {
  H <- try(.cv.hess(p, likfns, likdata, Sdata), silent = TRUE)
  if (inherits(H, "try-error") || any(!is.finite(H)))
    return(NULL)
  eH <- eigen(H, symmetric = TRUE)
  lam <- abs(eH$values)
  if (max(lam) <= 0)
    return(NULL)
  eH$vectors %*% (t(eH$vectors) / pmax(lam, 1e-3 * max(lam)))
}

## warnings if inner fits hadn't converged at the selected smoothing
## parameters, f1, or the outer iterations hadn't

.cv.warn <- function(f1, likdata, opt, gradtol, Vrho) {
  nc <- attr(f1, "nonconv")
  tol <- likdata$control$inner$gradtol
  if (isTRUE(nc > 0))
    warning("cvevgam(): ", nc, " of ", length(attr(f1, "inner_maxgrad")), " inner fits did not converge at the selected smoothing parameters (largest max |gradient| ",
            signif(max(attr(f1, "inner_maxgrad"), na.rm = TRUE), 3),
            ", tolerance ", signif(tol, 3),
            "), so the criterion's gradient may be inaccurate; consider increasing ",
            "'inner.itlim' or changing the inner control parameters", call. = FALSE)
  gmax <- max(abs(opt$gradient))
  if (gmax > gradtol)
    warning("cvevgam(): CV optimisation may not have converged: max |gradient| = ",
            signif(gmax, 3), " > gradtol = ", gradtol,
            if (Vrho) "; Vrho not computed", call. = FALSE)
}

## approximate variance of the selected log smoothing parameters, treated as
## an M-estimator: Hcv^{-1} J Hcv^{-1}, with Hcv by central differences of the
## gradient, J from the validation units' gradient contributions, and
## eigenvalues of Hcv below tol times the largest raised to that value

.cv.Vrho <- function(opt, likfns, likdata, Sdata, tol, maxsd) {
  cv <- likdata$cv
  p0 <- .cv.withbeta(opt$par, opt$beta, likfns, likdata, Sdata)
  Hcv <- .cv.hess(p0, likfns, likdata, Sdata)
  Psi <- .cv1.exact(p0, cv, units = TRUE)
  N <- nrow(Psi)
  Psi <- sweep(Psi, 2, colMeans(Psi))
  J <- crossprod(Psi) * N / (N - 1)
  eH <- eigen(Hcv, symmetric = TRUE)
  floor_val <- tol * max(eH$values, 0)
  out <- list(dropped = sum(eH$values <= floor_val), scaled = NULL)
  if (floor_val <= 0) {
    warning("cvevgam(): criterion is flat in all directions at its minimum; Vrho set to zero",
            call. = FALSE)
    out$V <- 0 * Hcv
    return(out)
  }
  iH <- eH$vectors %*% (t(eH$vectors) / pmax(eH$values, floor_val))
  V <- iH %*% J %*% iH
  V <- .5 * (V + t(V))
  if (!is.null(maxsd)) {
    sdr <- sqrt(pmax(diag(V), 0))
    sc <- ifelse(sdr > maxsd, maxsd / sdr, 1)
    out$scaled <- sum(sc < 1)
    V <- V * outer(sc, sc)
  }
  out$V <- V
  out
}
