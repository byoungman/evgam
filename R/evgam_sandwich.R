#' Cluster-robust (sandwich) variance adjustment for a fitted \code{evgam} object
#'
#' Function \code{evgam_sandwich} adjusts the variance-covariance matrices of a
#' fitted \code{evgam} object for dependence within clusters, e.g. spatial
#' dependence between sites within a year, assuming independence between
#' clusters. Coefficient estimates and smoothing parameters are unchanged.
#'
#' @param object a fitted \code{evgam} object
#' @param id a character string naming the variable in \code{object$data}
#'   that identifies independent clusters; defaults to \code{NULL}, in which
#'   case \code{object$cv$group} is used if \code{object} came from
#'   \link{cvevgam}
#' @param type a character string: \code{"magnitude"} (default) scales the
#'   variance by a single factor; \code{"full"} gives the sandwich
#'   \eqn{H^{-1} J H^{-1}}; \code{"jackknife"} gives a one-step
#'   leave-one-cluster-out jackknife (CR3-type) covariance;
#'   \code{"cvjackknife"} gives the same with each cluster's score evaluated
#'   at its leave-out coefficients; see Details
#' @param Vrho a matrix giving the variance of the log smoothing parameters,
#'   one row/column per smoothing parameter (i.e. \code{length(rho0)} in
#'   \link{cvevgam}); defaults to \code{NULL}, in which case
#'   \code{object$cv$Vrho} is used if present
#' @param bias \code{FALSE} (default), \code{TRUE} or \code{"scaled"}: should
#'   a smoothing bias allowance, \eqn{H^{-1} S_\lambda H^{-1}}, be added to
#'   the covariance, and, with \code{"scaled"}, multiplied by
#'   \eqn{\alpha = \max\{\mathrm{tr}(\hat V) / \mathrm{tr}(V_f), 1\}}, as in
#'   Wood (2026)? Only for \code{type = "full"} or \code{"jackknife"}. See
#'   Details
#'
#' @details
#'
#' Let \eqn{H = H_0 + S_\lambda} be the penalised Hessian of the negative
#' log-likelihood at the estimates, and \eqn{J} the covariance of the
#' per-cluster score sums, centred and with a factor \eqn{N / (N - 1)}
#' for \eqn{N} clusters.
#'
#' With \code{type = "magnitude"} the posterior covariance \eqn{H^{-1}} is
#' divided by \eqn{k = \mathrm{tr}(H^{-1} H_0) / \mathrm{tr}(H^{-1} J)}, the
#' ratio of the model-based and cluster-robust effective degrees of freedom.
#' This is equivalent to scaling the log-likelihood by \eqn{k} and the
#' smoothing parameters by \eqn{k}, so estimates and effective degrees of
#' freedom are unchanged. It remains stable when there are fewer clusters than
#' coefficients.
#'
#' With \code{type = "full"} the covariance is \eqn{H^{-1} J H^{-1}}, which is
#' rank-deficient when there are fewer clusters than coefficients, and
#' doesn't account for smoothing bias.
#'
#' With \code{type = "jackknife"} the covariance is
#' \deqn{\frac{N - 1}{N} \sum_{c=1}^N (\delta_c - \bar\delta)(\delta_c - \bar\delta)^T,
#' \qquad \delta_c = (H - H_{0,c})^{-1} g_c,}
#' where \eqn{g_c} and \eqn{H_{0,c}} are cluster \eqn{c}'s contributions to
#' the score and to \eqn{H_0}, so that \eqn{\delta_c} is a one Newton step
#' approximation to the change in the estimates when cluster \eqn{c} is
#' removed, with smoothing parameters fixed. This is the analogue of the CR3
#' cluster-robust covariance of linear regression (Bell & McCaffrey, 2002).
#' Using \eqn{H - H_{0,c}} rather than \eqn{H} inflates each cluster's
#' contribution according to its leverage, which reduces the downward bias of
#' \code{type = "full"} when there are few clusters, or clusters with high
#' leverage. It needs one extra Hessian evaluation and one inversion per
#' cluster, and the same caveats as for \code{type = "full"} apply.
#'
#' With \code{type = "cvjackknife"}, \eqn{\delta_c} is replaced by
#' \eqn{H^{-1} g_c(\hat\beta_{-c})}, cluster \eqn{c}'s score evaluated at its
#' one-step leave-out coefficients \eqn{\hat\beta_{-c} = \hat\beta + \delta_c},
#' i.e. a cross-validated score, analogous to Wood's (2026) inflation of
#' perturbations by cross-validated residuals. To first order in
#' \eqn{\delta_c} the two are equal, since
#' \eqn{g_c(\hat\beta_{-c}) \approx H (H - H_{0,c})^{-1} g_c}, so they differ only where
#' the log-likelihood is far from quadratic over the leave-out change, e.g.
#' for extreme quantiles. If a cluster's score isn't finite at its leave-out
#' coefficients (e.g. outside the support), its score at \eqn{\hat\beta} is
#' used; the number of such clusters is returned as \code{sandwich$cv_fail}.
#'
#' With \code{bias = TRUE}, \eqn{H^{-1} S_\lambda H^{-1}} is added to the
#' \code{"full"} or \code{"jackknife"} covariance. This is the difference
#' between the Bayesian covariance, \eqn{H^{-1}}, and the frequentist
#' covariance under independence, \eqn{H^{-1} H_0 H^{-1}}, and is what gives
#' Bayesian intervals for smooths close to nominal coverage averaged across
#' the function, despite smoothing bias (Nychka, 1988; Marra & Wood, 2012).
#' The cluster-robust covariance accounts for dependence but, without this
#' term, not for smoothing bias, so intervals tend to under-cover where the
#' function has sharp features. Like Bayesian intervals, the allowance
#' targets coverage averaged across the function rather than pointwise
#' coverage: sharp peaks may still under-cover slightly, and flat regions
#' over-cover. With \code{type = "magnitude"}, \eqn{H^{-1} / k} already includes
#' a scaled version of this term.
#'
#' With \code{bias = "scaled"}, the allowance is multiplied by
#' \eqn{\alpha = \max\{\mathrm{tr}(\hat V) / \mathrm{tr}(V_f), 1\}}, where
#' \eqn{\hat V} is the \code{"full"} or \code{"jackknife"} covariance and
#' \eqn{V_f = H^{-1} H_0 H^{-1}} the frequentist covariance under
#' independence, so \eqn{\alpha} measures how much the dependence inflates
#' the variance. This is the allowance used with neighbourhood
#' cross-validation by Wood (2026), who calls \eqn{1 / \alpha} the learning
#' rate. Under strong dependence \eqn{\alpha} can be large, and the scaled
#' allowance correspondingly wider. \eqn{\alpha} is returned as
#' \code{sandwich$bias_scale}.
#'
#' If \code{Vrho} is available, \code{Vc} additionally includes smoothing
#' parameter uncertainty, as \eqn{V_p + (\partial\hat\beta/\partial\rho)
#' V_\rho (\partial\hat\beta/\partial\rho)^T}.
#'
#' @return The \code{evgam} object with \code{Vp}, \code{Vc}, \code{Vlsp} and
#'   simulation covariance updated, and a component \code{sandwich} recording
#'   the adjustment.
#'
#' @seealso \link{evgam}, \link{cvevgam}
#'
#' @references
#'
#' Wood, S. N. (2026). On neighbourhood cross validation. Statistical
#' Science, 41(4), 827-846.
#'
#' Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors
#' for linear regression with multi-stage samples. Survey Methodology, 28(2),
#' 169-181.
#'
#' Chandler, R. E., & Bate, S. (2007). Inference for clustered data
#' using the independence loglikelihood. Biometrika, 94(1), 167-183.
#'
#' Marra, G., & Wood, S. N. (2012). Coverage properties of confidence
#' intervals for generalized additive model components. Scandinavian Journal
#' of Statistics, 39(1), 53-74.
#'
#' Nychka, D. (1988). Bayesian confidence intervals for smoothing splines.
#' Journal of the American Statistical Association, 83(404), 1134-1143.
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
#' m_gev2 <- evgam(fmla_gev2, data=COprcp_gev, family="gev")
#' ## treat years as independent clusters, sites within a year as dependent
#' m_gev2_sw <- evgam_sandwich(m_gev2, id = "year", type = "full")
#' ## ratio of sandwich to model-based standard errors
#' range(sqrt(diag(m_gev2_sw$Vp) / diag(m_gev2$Vp)))
#' ## CR3-type jackknife, and its ratio to the full sandwich standard errors
#' m_gev2_jk <- evgam_sandwich(m_gev2, id = "year", type = "jackknife")
#' range(sqrt(diag(m_gev2_jk$Vp) / diag(m_gev2_sw$Vp)))
#' ## jackknife plus smoothing bias allowance
#' m_gev2_jkb <- evgam_sandwich(m_gev2, id = "year", type = "jackknife", bias = TRUE)
#' ## with the allowance scaled as in Wood (2026)
#' m_gev2_jks <- evgam_sandwich(m_gev2, id = "year", type = "jackknife", bias = "scaled")
#' m_gev2_jks$sandwich$bias_scale
#' range(sqrt(diag(m_gev2_jkb$Vp) / diag(m_gev2_jk$Vp)))
#'
#' }
#'
#' @export
#'
evgam_sandwich <- function(object, id = NULL, type = c("magnitude", "full", "jackknife", "cvjackknife"),
                           Vrho = NULL, bias = FALSE) {

  type <- match.arg(type)
  if (length(bias) != 1 || is.na(bias) ||
      !(is.logical(bias) || identical(bias, "scaled")))
    stop("'bias' should be TRUE, FALSE or \"scaled\"")
  scaled <- identical(bias, "scaled")
  use_bias <- scaled || isTRUE(bias)
  if (use_bias && type == "magnitude")
    stop("'bias' only applies to type = 'full', 'jackknife' or 'cvjackknife'")

  ## checks

  if (!is.null(object$sandwich))
    stop("evgam_sandwich() has already been applied to 'object'")
  if (isTRUE(object$likdata$adjust > 0))
    stop("'object' already uses evgam's built-in sandwich adjustment")
  if (isTRUE(object$sparse))
    stop("evgam_sandwich() doesn't currently support sparse = TRUE")
  if (object$family == "pp")
    stop("evgam_sandwich() doesn't currently support family = 'pp'")
  if (isTRUE(object$compacted))
    stop("evgam_sandwich() doesn't currently support compact = TRUE")
  if (!isTRUE(all.equal(object$likdata$k, 1)))
    stop("evgam_sandwich() doesn't currently support gamma != 1")
  if (is.null(id))
    id <- object$cv$group
  if (is.null(id))
    stop("Supply 'id', the variable in data identifying independent clusters")
  data <- object$data
  if (is.null(data))
    stop("'object' has no data: refit with removeData = FALSE")
  if (!(id %in% names(data)))
    stop(paste0("'", id, "' not in names(object$data)"))
  if (is.null(Vrho))
    Vrho <- object$cv$Vrho

  ## Hessians and per-observation scores at the estimates

  ld <- object$likdata
  beta <- as.vector(object$coefficients)
  G <- .gH.nopen(beta, ld, object$likfns, sandwich = TRUE)
  H0 <- G[[2]]
  S <- if (is.null(ld$S)) 0 * H0 else ld$S
  Hd <- .Hdata(H0 + S)
  iH <- Hd$iH

  U <- as.matrix(G[[1]])                          # nb x n
  if (ncol(U) != nrow(data))
    stop("Per-observation scores don't match the rows of object$data")

  ## clustered, centred score covariance

  Jy <- rowsum(t(U), data[[id]])
  N <- nrow(Jy)
  if (N < 2)
    stop("Need at least two clusters")
  Jc <- sweep(Jy, 2, colMeans(Jy))
  J <- crossprod(Jc) * N / (N - 1)

  edf <- sum(diag(iH %*% H0))
  k <- edf / sum(diag(iH %*% J))

  cv_fail <- NULL
  if (type == "magnitude") {
    Vp <- iH / k
  } else if (type == "full") {
    Vp <- iH %*% J %*% iH
  } else {
    Vp <- .jackknife_cov(object, beta, H0 + S, H0, Jy, data[[id]],
                         cvscore = type == "cvjackknife")
    cv_fail <- attr(Vp, "cv_fail")
    attr(Vp, "cv_fail") <- NULL
  }
  ## smoothing bias allowance: Bayesian minus frequentist (independence)
  ## covariance, H^{-1} - H^{-1} H0 H^{-1} = H^{-1} S H^{-1}
  ## and, if scaled, multiplied by alpha = max(tr(Vhat) / tr(Vf), 1), with
  ## Vf = H^{-1} H0 H^{-1} (Wood, 2026)
  bias_scale <- NULL
  if (use_bias) {
    bias_scale <- 1
    if (scaled) {
      Vf <- as.matrix(iH %*% H0 %*% iH)
      ev <- eigen(.5 * (Vp + t(Vp)), symmetric = TRUE, only.values = TRUE)$values
      bias_scale <- max(sum(ev[ev > 0]) / sum(diag(Vf)), 1)
    }
    Vp <- Vp + bias_scale * as.matrix(iH %*% S %*% iH)
  }
  Vp <- .5 * (Vp + t(Vp))

  ## smoothing parameter uncertainty

  Vc <- Vp
  if (!is.null(Vrho) && !is.null(object$Sdata)) {
    Sdata <- object$Sdata
    A <- attr(Sdata, "A")
    Vrho <- as.matrix(Vrho)
    if (!all(dim(Vrho) == nrow(A)))
      stop(paste("Vrho should be a", nrow(A), "x", nrow(A), "matrix"))
    rho <- numeric(ncol(A))
    rho[attr(Sdata, "rho_rep")] <- log(object$sp)   # undo .finalise's reordering
    spSl <- Map("*", attr(Sdata, "Sl"), exp(rho))
    db <- as.matrix(.d1beta(rho, beta, spSl, Hd)$d1)  # nb x nS
    VrS <- crossprod(A, Vrho %*% A)                   # per-S_j scale
    Vc <- Vp + db %*% VrS %*% t(db)
    Vc <- .5 * (Vc + t(Vc))
  } else {
    Vrho <- NULL
  }

  ## write into the slots .swap and .finalise fill

  for (i in seq_len(object$ngam)) {
    idi <- object$idpars == i
    object[[i]]$Vp <- Vp[idi, idi, drop = FALSE]
    object[[i]]$Vc <- Vc[idi, idi, drop = FALSE]
  }
  object$Vp <- Vp
  object$Vc <- Vc
  object$Vlsp <- Vrho
  object$simulate$Sigma <- Vp
  object$sandwich <- list(type = type, k = k, id = id, nclust = N,
                          edf = edf, Vrho = !is.null(Vrho), bias = bias,
                          bias_scale = bias_scale, cv_fail = cv_fail)
  object
}

## One-step leave-one-cluster-out jackknife (CR3-type) covariance.
##
## For cluster c, with score contribution g_c (row c of Jy) and contribution
## H0_c to the unpenalised Hessian H0, the estimates without cluster c are
## approximately beta - delta_c, delta_c = (H - H0_c)^{-1} g_c, where H is the
## penalised Hessian and smoothing parameters are held fixed. The covariance
## is (N - 1) / N times the centred sum of squares of the delta_c. Signs of
## g_c are irrelevant, as only centred outer products are used.

.jackknife_cov <- function(object, beta, H, H0, Jy, cluster, cvscore = FALSE) {

  ld <- object$likdata
  fns <- object$likfns
  data <- object$data
  ## design matrices for every row of data, subset per cluster below
  Xall <- lapply(predict(object, newdata = data, type = "lpmatrix"), as.matrix)
  yall <- as.matrix(data[, object$response.name, drop = FALSE])

  w_all <- ld$args$weights
  if (!is.null(w_all)) {
    w_all <- as.matrix(w_all)
    if (nrow(w_all) != nrow(data))
      stop("can't match the fit's weights to the rows of object$data")
  }
  ## likdata for rows of data, as cvevgam() builds validation likdata
  ld_rows <- function(rows) {
    out <- ld
    Xr <- lapply(Xall, function(X) X[rows, , drop = FALSE])
    out$X <- Xr
    out[paste0("X", seq_along(Xr))] <- Xr
    out$y <- yall[rows, , drop = FALSE]
    out$nobs <- length(rows)
    out$dupid <- 0
    out$duplicate <- 0
    ## the fit's weights for these rows (all 1 if it has none)
    out$args$weights <- if (is.null(w_all)) 0 * out$y + 1 else w_all[rows, , drop = FALSE]
    out$k <- 1
    out
  }

  labs <- rownames(Jy)                       # rowsum() sorts cluster labels
  rows_by <- split(seq_len(nrow(data)), as.character(cluster))[labs]
  N <- length(labs)
  delta <- matrix(NA, N, length(beta))
  H0sum <- 0 * H0
  for (c in seq_len(N)) {
    H0c <- as.matrix(.gH.nopen(beta, ld_rows(rows_by[[c]]), fns)[[2]])
    H0sum <- H0sum + H0c
    delta[c, ] <- as.vector(.Hdata(H - H0c)$iH %*% Jy[c, ])
  }

  ## the cluster Hessians should add up to H0; if not, the per-cluster
  ## likdata doesn't match the fit (e.g. non-unit weights)
  if (!isTRUE(all.equal(H0sum, as.matrix(H0), tolerance = 1e-6, check.attributes = FALSE)))
    stop("cluster Hessians don't sum to the full Hessian; type = 'jackknife' ",
         "doesn't support this fit")

  ## cross-validated scores: each cluster's score at its one-step
  ## leave-out coefficients, beta_{-c}, rather than at beta, mapped by
  ## H^{-1}. To first order this equals delta_c; it differs where the
  ## likelihood is far from quadratic. This is the analogue of Wood's (2026)
  ## inflation of perturbations by cross-validated residuals.
  nfail <- 0
  if (cvscore) {
    iH <- .Hdata(H)$iH
    ## delta_c is the leave-out change up to a sign fixed by how the scores
    ## are defined: choose the sign that lowers cluster 1's training objective
    f_tr <- function(b, rows) .nllh.pen(b, ld, fns) - as.numeric(fns$d0(b, ld_rows(rows)))
    r1 <- rows_by[[1]]
    sgn <- if (f_tr(beta + delta[1, ], r1) <= f_tr(beta - delta[1, ], r1)) 1 else -1
    dcv <- delta
    for (c in seq_len(N)) {
      rc <- ld_rows(rows_by[[c]])
      gc <- try(as.vector(.gH.nopen(beta + sgn * delta[c, ], rc, fns, deriv = 1)[[1]]),
                silent = TRUE)
      if (inherits(gc, "try-error") || any(!is.finite(gc))) {
        ## e.g. the cluster outside the support at beta_{-c}: use its score at beta
        nfail <- nfail + 1
        gc <- Jy[c, ]
      }
      dcv[c, ] <- as.vector(iH %*% gc)
    }
    delta <- dcv
  }

  dc <- sweep(delta, 2, colMeans(delta))
  structure(crossprod(dc) * (N - 1) / N, cv_fail = nfail)
}
