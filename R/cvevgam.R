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
#'   cross-validation with \code{folds} folds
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
#' @param sandwich \code{FALSE} (default), \code{TRUE} or a character string
#'   giving \code{type} for \link{evgam_sandwich}, which is then applied to the
#'   final fit with clusters given by \code{group}; \code{TRUE} means
#'   \code{"magnitude"}
#' @param outer.control a list of control parameters for the outer (BFGS)
#'   iterations, overriding those of \code{evgam.control()$outer}
#' @param check.grad logical: should the analytic gradient of the criterion be
#'   compared with central finite differences at \code{rho0}? Defaults to \code{FALSE}
#' @param trace an integer: \code{trace > 0} reports outer iterations; defaults to 0
#' @param ... further arguments passed to \link{evgam}, except \code{sp}
#'
#' @details
#'
#' Each split's training model is set up once, with \link{evgam}, so its basis,
#' penalties and validation design matrices are fixed. Subsequent evaluations
#' of the criterion only re-run the penalised inner Newton iterations, each
#' starting from the previous accepted coefficients for that split.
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
#' @return An object of class \code{evgam} with an additional component
#'   \code{cv} containing the selected log smoothing parameters, the
#'   cross-validation criterion and its gradient, the splits used, the
#'   outer iteration report and, if requested, \code{Vrho}.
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
#' }
#'
#' @importFrom stats predict
#' @export
#'
cvevgam <- function(formula, data, family = "gev", folds = 5, ratio = NULL,
                    group = NULL, rho0 = NULL, rho0.offset = 0, seed = NULL, sp.exponent = 0,
                    Vrho = FALSE, sandwich = FALSE, outer.control = list(),
                    check.grad = FALSE, trace = 0, ...) {

  dots <- list(...)

  ## checks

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
  if (is.null(ratio) && folds < 2)
    stop("Need folds >= 2 for K-fold cross-validation")
  if (!is.null(ratio) && ratio <= 0)
    stop("Need ratio > 0")
  if (isTRUE(sandwich))
    sandwich <- "magnitude"
  if (!identical(sandwich, FALSE)) {
    sandwich <- match.arg(sandwich, c("magnitude", "full"))
    if (is.null(group))
      stop("sandwich adjustment needs 'group' to identify independent clusters")
  }

  removeData <- isTRUE(dots$removeData)
  dots$removeData <- NULL

  .fit <- function(dat, sp, tr = -1, rd = FALSE) {
    do.call(evgam, c(list(formula = formula, data = dat, family = family,
                          sp = sp, trace = tr, removeData = rd), dots))
  }

  ## reference REML fit: gives Sdata, A, starting values and NA-free data

  m0 <- .fit(data, NULL)
  Sdata <- m0$Sdata
  if (is.null(Sdata))
    stop("Model has no smooth terms, so there's nothing to cross-validate")
  A <- attr(Sdata, "A")
  nsp <- nrow(A)
  data <- m0$data

  rho_S <- numeric(ncol(A))                      # per-S_j log sp, natural order
  rho_S[attr(Sdata, "rho_rep")] <- log(m0$sp)    # undo .finalise's reordering
  rho_reml <- apply(A, 1, function(a) rho_S[which(a == 1)[1]])

  if (is.null(rho0)) {
    rho0 <- rho_reml + rho0.offset
  } else {
    if (length(rho0) == 1)
      rho0 <- rep(rho0, nsp)
    if (length(rho0) != nsp)
      stop(paste("rho0 should have length 1 or", nsp))
  }
  rho0 <- as.vector(rho0)

  ## training/validation splits

  units <- if (is.null(group)) seq_len(nrow(data)) else data[[group]]
  u <- unique(units)
  if (!is.null(seed))
    set.seed(seed)
  if (is.null(ratio)) {
    if (length(u) < folds)
      stop("Fewer units to split than folds")
    fid <- sample(rep_len(seq_len(folds), length(u)))
    valid <- lapply(seq_len(folds), function(f) units %in% u[fid == f])
  } else {
    nv <- round(length(u) / (1 + ratio))
    if (nv < 1 || nv >= length(u))
      stop("'ratio' leaves an empty training or validation set")
    valid <- replicate(folds, units %in% sample(u, nv), simplify = FALSE)
  }

  ## validation likdata from a training fit (built once per split)

  .vlik <- function(m, dv) {
    ld <- m$likdata
    Xv <- predict(m, newdata = dv, type = "lpmatrix")
    ld$X <- lapply(Xv, as.matrix)
    names(Xv) <- paste0("X", seq_along(Xv))
    ld[names(Xv)] <- Xv
    ld$y <- as.matrix(dv[, m$response.name, drop = FALSE])
    ld$nobs <- nrow(ld$y)
    ld$dupid <- 0
    ld$duplicate <- 0
    ld$args$weights <- 0 * ld$y + 1
    ld$k <- 1                                     # d0 is unscaled
    ld
  }

  ## set up each split once: basis, penalties, likdata, validation likdata

  sp0 <- exp(as.vector(rho0 %*% A))
  cvdata <- list(A = A)
  cvdata$folds <- lapply(valid, function(v) {
    m <- .fit(data[!v, , drop = FALSE], sp0)
    list(ld = m$likdata, fns = m$likfns, Sdata = m$Sdata,
         beta = as.vector(m$coefficients),
         vld = .vlik(m, data[v, , drop = FALSE]),
         units = units[v])
  })

  ## criterion: warm-started inner fits; betas passed on via attr 'beta'

  .cvfn <- function(pars, cvdata) {
    rho <- as.vector(as.vector(pars) %*% cvdata$A)   # .BFGS steps make pars a 1-col matrix
    sp <- exp(rho)
    beta0 <- attr(pars, "beta")
    if (is.null(beta0))
      beta0 <- lapply(cvdata$folds, "[[", "beta")
    val <- 0
    betas <- vector("list", length(cvdata$folds))
    ig <- numeric(0)
    for (f in seq_along(cvdata$folds)) {
      fd <- cvdata$folds[[f]]
      ld <- fd$ld
      ld$S <- .makeS(fd$Sdata, sp)
      fit <- try(.newton_step(beta0[[f]], .nllh.pen, .search.pen, likdata = ld,
                              likfns = fd$fns, control = ld$control$inner), silent = TRUE)
      if (inherits(fit, "try-error") || !isTRUE(fit$gradconv)) {
        ## restart from the split's setup coefficients with more iterations
        ctrl <- ld$control$inner
        ctrl$itlim <- 1e3
        fit <- try(.newton_step(fd$beta, .nllh.pen, .search.pen, likdata = ld,
                                likfns = fd$fns, control = ctrl), silent = TRUE)
      }
      if (inherits(fit, "try-error"))
        return(structure(1e20, beta = beta0,
                         fail = paste0("inner fit failed for split ", f, ": ",
                                       conditionMessage(attr(fit, "condition")))))
      betas[[f]] <- fit$par
      vf <- as.numeric(fd$fns$d0(fit$par, fd$vld))
      if (!is.finite(vf) || vf >= 1e20)
        return(structure(1e20, beta = beta0,
                         fail = paste0("validation negative log-likelihood is not finite for split ", f,
                                       ": some validation observations have zero likelihood under ",
                                       "the training fit (e.g. beyond an estimated GPD/GEV endpoint)")))
      val <- val + vf
      ig <- c(ig, fit$gradient)
    }
    structure(val, beta = betas, gradient = ig)
  }

  ## pieces shared by the gradient and its per-unit decomposition

  .cvpieces <- function(pars, cvdata, f) {
    rho <- as.vector(as.vector(pars) %*% cvdata$A)
    fd <- cvdata$folds[[f]]
    beta <- attr(pars, "beta")[[f]]
    ld <- fd$ld
    spSl <- Map("*", attr(fd$Sdata, "Sl"), exp(rho))
    ld$S <- Reduce("+", spSl)
    Hd <- .Hdata(.hess.pen(beta, ld, fd$fns))
    list(fd = fd, beta = beta, db = as.matrix(.d1beta(rho, beta, spSl, Hd)$d1))
  }

  ## gradient: uses the betas already found by .cvfn at these pars

  .cvgr <- function(pars, cvdata) {
    g <- numeric(nrow(cvdata$A))
    for (f in seq_along(cvdata$folds)) {
      p <- .cvpieces(pars, cvdata, f)
      gv <- as.vector(.gH.nopen(p$beta, p$fd$vld, p$fd$fns, deriv = 1)[[1]])
      g <- g + as.vector(cvdata$A %*% crossprod(p$db, gv))
    }
    g
  }

  ## gradient contributions per validation unit (rows: units; cols: pars)

  .cvunits <- function(pars, cvdata) {
    out <- NULL
    for (f in seq_along(cvdata$folds)) {
      p <- .cvpieces(pars, cvdata, f)
      U <- as.matrix(.gH.nopen(p$beta, p$fd$vld, p$fd$fns, sandwich = TRUE)[[1]])
      psi <- t(cvdata$A %*% crossprod(p$db, U))      # n_valid x nsp
      out <- rbind(out, rowsum(psi, p$fd$units))
    }
    rowsum(out, rownames(out))                       # combine units across splits
  }

  ## warm-started evaluation at pars, returning pars with betas attached

  .withbeta <- function(pars, cvdata, beta = NULL) {
    attr(pars, "beta") <- beta
    attr(pars, "beta") <- attr(.cvfn(pars, cvdata), "beta")
    pars
  }

  ## optional gradient check at rho0

  gradcheck <- NULL
  if (check.grad) {
    p0 <- .withbeta(rho0, cvdata)
    eps <- 1e-4
    fdg <- numeric(nsp)
    for (i in seq_len(nsp)) {
      ph <- replace(p0, i, p0[i] + eps)
      pl <- replace(p0, i, p0[i] - eps)
      fdg[i] <- (as.numeric(.cvfn(ph, cvdata)) - as.numeric(.cvfn(pl, cvdata))) / (2 * eps)
    }
    gradcheck <- cbind(analytic = .cvgr(p0, cvdata), fd = fdg)
    if (trace >= 0)
      print(gradcheck)
  }

  ## check the criterion is finite at the starting values

  attr(rho0, "beta") <- lapply(cvdata$folds, "[[", "beta")
  f_start <- .cvfn(rho0, cvdata)
  if (!is.null(attr(f_start, "fail")))
    stop("CV criterion not finite at rho0: ", attr(f_start, "fail"))

  ## outer BFGS

  ctrl <- evgam.control(outer = outer.control)$outer
  opt <- .BFGS(rho0, .cvfn, .cvgr, cvdata = cvdata, control = ctrl, trace = trace > 0)

  ## optional approximate variance of the selected log smoothing parameters

  Vr <- NULL
  if (Vrho) {
    p0 <- .withbeta(as.vector(opt$par), cvdata, opt$beta)
    ## Hessian of the criterion by central differences of its gradient
    eps <- 1e-3
    Hcv <- matrix(0, nsp, nsp)
    for (i in seq_len(nsp)) {
      gh <- .cvgr(.withbeta(replace(p0, i, p0[i] + eps), cvdata, attr(p0, "beta")), cvdata)
      gl <- .cvgr(.withbeta(replace(p0, i, p0[i] - eps), cvdata, attr(p0, "beta")), cvdata)
      Hcv[, i] <- (gh - gl) / (2 * eps)
    }
    Hcv <- .5 * (Hcv + t(Hcv))
    ## per-unit gradient contributions
    Psi <- .cvunits(p0, cvdata)
    N <- nrow(Psi)
    Psi <- sweep(Psi, 2, colMeans(Psi))
    Jr <- crossprod(Psi) * N / (N - 1)
    if (any(eigen(Hcv, symmetric = TRUE, only.values = TRUE)$values <= 0))
      warning("Hessian of the CV criterion not positive definite at its minimum; Vrho uses a pseudo-inverse")
    iHcv <- pinv(Hcv)
    Vr <- iHcv %*% Jr %*% iHcv
    Vr <- .5 * (Vr + t(Vr))
  }

  ## final fit to all data

  ntrain <- mean(sapply(valid, function(v) sum(!v)))
  rho_hat <- as.vector(opt$par) + sp.exponent * log(nrow(data) / ntrain)
  out <- .fit(data, exp(as.vector(rho_hat %*% A)), tr = trace, rd = removeData)

  out$cv <- list(rho = as.vector(opt$par),
                 rho_final = rho_hat,
                 rho_reml = rho_reml,
                 criterion = as.numeric(opt$objective),
                 gradient = opt$gradient,
                 report = opt$report,
                 iterations = opt$iterations,
                 gradcheck = gradcheck,
                 Vrho = Vr,
                 valid = valid,
                 folds = folds,
                 ratio = ratio,
                 group = group,
                 sp.exponent = sp.exponent)

  ## optional cluster-robust variance on the final fit

  if (!identical(sandwich, FALSE)) {
    if (removeData)
      stop("sandwich adjustment needs removeData = FALSE")
    out <- evgam_sandwich(out, id = group, type = sandwich)
  }

  out
}
