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
#'   \eqn{H^{-1} J H^{-1}}; see Details
#' @param Vrho a matrix giving the variance of the log smoothing parameters,
#'   one row/column per smoothing parameter (i.e. \code{length(rho0)} in
#'   \link{cvevgam}); defaults to \code{NULL}, in which case
#'   \code{object$cv$Vrho} is used if present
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
#' Chandler, R. E., & Bate, S. (2007). Inference for clustered data
#' using the independence loglikelihood. Biometrika, 94(1), 167-183.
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
#'
#' }
#'
#' @export
#'
evgam_sandwich <- function(object, id = NULL, type = c("magnitude", "full"), Vrho = NULL) {

  type <- match.arg(type)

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

  if (type == "magnitude") {
    Vp <- iH / k
  } else {
    Vp <- iH %*% J %*% iH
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
                          edf = edf, Vrho = !is.null(Vrho))
  object
}
