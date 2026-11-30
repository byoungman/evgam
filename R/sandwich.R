## Sandwich adjustment of the composite (independence) likelihood for
## dependence within clusters (Chandler & Bate, 2007)
#
# An adjustment is defined by three quantities, stored in likdata:
#   k        a scalar that multiplies the negative log-likelihood (magnitude)
#   CH       a matrix C, so that the likelihood is evaluated at
#            beta* = compmode + C (beta - compmode) (curvature)
#   compmode the centre of the curvature adjustment
# .nllh.nopen(), .gH.nopen() and the REML derivatives apply them, so an
# adjustment needs only to supply (k, CH, compmode); the identity adjustment
# is (likdata$k, identity, 0).
#
# .sandwich.adjustment
# --- evaluates the adjustment named by likdata$sandwich.method at beta,
#     which should be the unpenalised maximum composite likelihood estimates
#
# .sandwich.scores
# --- p x N matrix of the clusters' score sums
#
# .sandwich.Hinv
# --- inverse of the unpenalised Hessian, perturbed if not positive definite
#     and force = TRUE
#
# .sandwich.k, .sandwich.C
# --- the magnitude and curvature adjustments, from H and J

############ .sandwich.adjustment ##########################

.sandwich.adjustment <- function(beta, likdata, likfns, family, trace = 0) {
  # H and J, the Hessian and the clusters' score covariance, of the
  # unadjusted negative log-likelihood at beta. At the unpenalised mode the
  # clusters' scores sum to zero, so J needn't be centred
  G <- .gH.nopen(beta, likdata = likdata, likfns = likfns, sandwich = TRUE)
  J <- tcrossprod(.sandwich.scores(G[[1]], likdata, family))
  H <- G[[2]]
  iH <- .sandwich.Hinv(H, likdata$force, trace)
  out <- list(k = likdata$k, CH = likdata$CH, compmode = likdata$compmode, H = H, J = J)
  method <- likdata$sandwich.method
  if (method == "magnitude") {
    out$k <- .sandwich.k(iH, J)
  } else if (method == "curvature") {
    out$CH <- .sandwich.C(H, iH, J, likdata, trace)
    out$compmode <- as.vector(beta)
  } else {
    stop("unknown sandwich adjustment method \"", method, "\"")
  }
  out
}

############ .sandwich.scores ##########################

.sandwich.scores <- function(G, likdata, family) {
  # G: p x n matrix of per-observation contributions to the score. For point
  # process models, the quadrature points' total is shared between clusters
  # in proportion to their numbers of observations
  p <- nrow(G)
  if (family %in% c("pp", "ppexi")) {
    G0 <- rowSums(G[, likdata$ppq, drop = FALSE])
    Gc <- split(as.data.frame(t(G[, !likdata$ppq, drop = FALSE])), likdata$sandwich.split)
    wts <- sapply(Gc, nrow)
    wts <- wts / sum(wts)
    Gc <- matrix(sapply(Gc, colSums), nrow = p)
    Gc + G0 %o% wts
  } else {
    Gc <- split(as.data.frame(t(G)), likdata$sandwich.split)
    matrix(sapply(Gc, colSums), nrow = p)
  }
}

############ .sandwich.Hinv ##########################

.sandwich.Hinv <- function(H, force, trace = 0) {
  cholH <- try(chol(H), silent = TRUE)
  if (!inherits(cholH, "try-error"))
    return(chol2inv(cholH))
  if (!force)
    stop("Hessian of unpenalised MLE not positive definite.\n  Supply `force = TRUE' in `args' to perturb it to be positive definite.")
  if (trace >= 0)
    message("Hessian perturbed to be positive definite for sandwich adjustment.")
  pinv(H)
}

############ .sandwich.k ##########################

.sandwich.k <- function(iH, J) {
  # magnitude: k = p / tr(H^{-1} J)
  1 / mean(diag(crossprod(iH, J)))
}

############ .sandwich.C ##########################

.sandwich.C <- function(H, iH, J, likdata, trace = 0) {
  # curvature: C = M^{-1} M_A, with t(M) M = H and t(M_A) M_A = H_A = H J^{-1} H,
  # so that t(C) H C = H_A
  cholJ <- try(chol(J), silent = TRUE)
  if (!inherits(cholJ, "try-error")) {
    HA <- crossprod(backsolve(cholJ, H, transpose = TRUE))
  } else {
    iHA <- tcrossprod(crossprod(iH, J), iH)
    choliHA <- try(chol(iHA), silent = TRUE)
    if (inherits(choliHA, "try-error")) {
      if (!likdata$force) {
        ncoef <- ncol(J)
        nclus <- length(unique(likdata$sandwich.split))
        msg <- "Sandwich variance not positive definite."
        if (nclus <= ncoef)
          msg <- paste0(msg, "\n  There are ", nclus, " clusters for ", ncoef,
                        " coefficients, so their score covariance is singular; ",
                        "the curvature adjustment needs more clusters than coefficients.")
        stop(msg, "\n  Supply `force = TRUE' in `args' to perturb it to be positive definite.")
      }
      if (trace >= 0)
        message("Sandwich variance perturbed to be positive definite.")
      HA <- pinv(iHA)
    } else {
      HA <- chol2inv(choliHA)
    }
  }
  sH <- svd(H)
  M <- sqrt(sH$d) * t(sH$v)
  sHA <- svd(HA)
  MA <- sqrt(sHA$d) * t(sHA$v)
  solve(M, MA)
}
