#' Fitting generalised additive extreme-value family models
#'
#' Function \code{evgam} fits generalised additive extreme-value models. It allows 
#' the fitting of various extreme-value models, including the generalised 
#' extreme value and Pareto distributions. It can also perform quantile regression
#' via the asymmetric Laplace distribution.
#'
#' @param formula a list of formulae for location, scale and shape parameters, as in \link[mgcv]{gam}
#' @param data a data frame
#' @param family a character string giving the type of family to be fitted; defaults to \code{"gev"}
#' @param correctV logical: should the variance-covariance matrix include smoothing parameter uncertainty? Defaults to \code{TRUE}
#' @param rho0 a scalar or vector of initial log smoothing parameter values; a scalar will be repeated if there are multiple smoothing terms
#' @param inits a vector or list giving initial values for constant basis coefficients; if a list, a grid is formed using \link[base]{expand.grid}, and the `best' used; defaults to \code{NULL}, so initial values are automatically found
#' @param outer a character string specifying the outer optimiser is full \code{"Newton"}, \code{"BFGS"} or uses finite differences, \code{"FD"}; defaults to \code{"BFGS"}
#' @param control a list of lists of control parameters to pass to inner and outer optimisers; defaults to \code{evgam.control()}
#' @param removeData logical: should \code{data} be removed from \code{evgam} object? Defaults to \code{FALSE}
#' @param trace an integer specifying the amount of information supplied about fitting, with \code{-1} suppressing all output; defaults to \code{0}
#' @param knots passed to \link[mgcv]{s}; defaults to \code{NULL}
#' @param maxdata an integer specifying the maximum number of \code{data} rows. \code{data} is sampled if its number of rows exceeds \code{maxdata}; defaults to \code{1e20}
#' @param maxspline an integer specifying the maximum number of \code{data} rows used for spline construction; defaults to \code{1e20}
#' @param compact logical: should duplicated \code{data} rows be compacted? Defaults to \code{FALSE}
#' @param gpd.args a list of arguments for \code{family="gpd"}; see Details
#' @param ald.args a list of arguments for \code{family="ald"}; see Details
#' @param exi.args a list of arguments for \code{family="exi"}; see Details
#' @param pp.args a list of arguments for \code{family="pp"}; see Details
#' @param bgev.args a list of arguments for \code{family="bgev"}; see Details
#' @param sandwich.args a list of arguments for sandwich adjustment; see Details
#' @param egpd.args a list of arguments for extended GPD; see Details
#' @param custom.fns a list of functions for a custom family; see Details
#' @param sp a vector of fixed smoothing parameters
#' @param gamma a total penalty adjustment, such that higher values (>1) give smoother overall fits; defaults to 1 (no adjustment)
#' @param sparse logical: should matrices be coerced to be recognised as sparse? Defaults to \code{FALSE}
#' @param args a list of arguments to supply to the likelihood. Default to none, which is \code{list()}.
#'   For \code{family = "gev2"}, \code{args$weights} gives observation weights: a vector with one
#'   element per row of \code{data}, a matrix with one row per row of \code{data} (for a matrix
#'   response), or the name of a column of \code{data}
#' @param jitter logical: should initial rho values be jittered before they're optimized? Defaults to \code{TRUE}
#' 
#' @details
#' 
#' See \code{\link{family.evgam}} for details of distributions that can be fitted with 
#' \code{evgam} using \code{family = "..."} and details of \code{gpd.args}, \code{ald.args},  
#' \code{exi.args}, \code{pp.args}, \code{bgev.args} and \code{egpd.args} and see 
#' \code{\link{custom.family.evgam}} for details of using \code{family = "custom"}
#' with \code{custom.fns}.
#' 
#' Arguments for the sandwich adjustment are given by \code{sandwich.args}. A character
#' string \code{id} can be supplied to the list, which identifies the name of the 
#' variable in \code{data} such that independence will be assumed between its values. The
#' \code{method} for the adjustment is supplied as \code{"magnitude"} (default) or \code{"curvature"};
#' see Chandler & Bate (2007) for their definitions.
#' 
#' @references 
#' 
#' Chandler, R. E., & Bate, S. (2007). Inference for clustered data
#' using the independence loglikelihood. Biometrika, 94(1), 167-183.
#'
#' Wood, S. N., Pya, N., & Safken, B. (2016). Smoothing parameter and model 
#' selection for general smooth models. Journal of the American Statistical 
#' Association, 111(516), 1548-1563.
#'
#' Youngman, B. D. (2022). evgam: An R Package for Generalized Additive Extreme
#' Value Models. Journal of Statistical Software. \doi{10.18637/jss.v103.i03}
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#'
#' \donttest{
#' 
#' data(COprcp)
#'
#' ## fit generalised Pareto distribution to excesses on 20mm
#'
#' COprcp <- cbind(COprcp, COprcp_meta[COprcp$meta_row,])
#' threshold <- 20
#' COprcp$excess <- COprcp$prcp - threshold
#' COprcp_gpd <- subset(COprcp, excess > 0)
#' fmla_gpd <- list(excess ~ s(lon, lat, k=12) + s(elev, k=5, bs="cr"), ~ 1)
#' m_gpd <- evgam(fmla_gpd, data=COprcp_gpd, family="gpd")
#'
#' ## fit generalised extreme value distribution to annual maxima
#'
#' COprcp$year <- format(COprcp$date, "%Y")
#' COprcp_gev <- aggregate(prcp ~ year + meta_row, COprcp, max)
#' COprcp_gev <- cbind(COprcp_gev, COprcp_meta[COprcp_gev$meta_row,])
#' fmla_gev2 <- list(prcp ~ s(lon, lat, k=30) + s(elev, bs="cr"), ~ s(lon, lat, k=20), ~ 1)
#' m_gev2 <- evgam(fmla_gev2, data=COprcp_gev, family="gev")
#' summary(m_gev2)
#' plot(m_gev2)
#' predict(m_gev2, newdata=COprcp_meta, type="response")
#' 
#' ## fit point process model using r-largest order statistics
#'
#' # we have `ny=30' years' data and use top 45 order statistics
#' pp_args <- list(id="id", ny=30, r=45)
#' m_pp <- evgam(fmla_gev2, COprcp, family="pp", args=pp_args)
#'
#' ## estimate 0.98 quantile using asymmetric Laplace distribution
#'
#' fmla_ald <- prcp ~ s(lon, lat, k=15) + s(elev, bs="cr")
#' m_ald <- evgam(fmla_ald, COprcp, family="ald", args=list(tau=.98))
#'
#' }
#'
#' @seealso \link{predict.evgam}
#'
#' @return An object of class \code{evgam}
#' 
#' @export
evgam <- function(formula, data, family="gev", correctV=TRUE, rho0, 
                  inits=NULL, outer = NULL, control = evgam.control(), removeData=FALSE, trace=0, 
                  knots=NULL, maxdata=1e20, maxspline=1e20, compact=FALSE, gpd.args = list(),
                  ald.args=list(), exi.args=list(), pp.args=list(), bgev.args = list(),
                  sandwich.args=list(), egpd.args=list(), custom.fns=list(), 
                  sp = NULL, gamma = 1, sparse = FALSE, args = list(), jitter = TRUE) {

  ## setup family
  family.info <- .setup.family(family, gpd.args, pp.args, egpd.args, formula, custom.fns, args)
  family <- family.info$family
  
  ## setup formulae
  formula <- .setup.formulae(formula, family.info$npar, family.info$npar2, data, trace, family.info$nms)
  response.name <- attr(formula, "response.name")
  
  ## setup mgcv objects and data
  temp.data <- .setup.data(data, response.name, formula, family, family.info$nms, 
                           removeData, gpd.args, exi.args, ald.args, pp.args, knots, maxdata, 
                           maxspline, compact, sandwich.args, outer, trace, gamma, 
                           bgev.args, sparse, args, control, jitter)
  data <- temp.data$data
  
  ## initialise inner iteration
  beta <- .setup.inner.inits(inits, temp.data$lik.data, family.info$lik.fns, 
                             family.info$npar, family, args, trace)
  lik.data <- .sandwich(temp.data$lik.data, beta)
  if (family == 'gpdab')
    lik.data$gpdab <- attr(beta, 'ab')
  if (trace > 0 & lik.data$adjust > 0) cat(paste("\n Sandwich correct lambda =", signif(lik.data$k, 3), "\n"))
  
  ## check whether any smoothing parameters need estimating
  
  smooths <- length(temp.data$gotsmooth) > 0
  
  if (smooths) {
    
    ## initialise outer iteration
    S.data <- .joinSmooth(temp.data$gams, sparse)
    nsp <- attr(S.data, "nsp")
    
    if (missing(rho0)) {
      rho0 <- 0
    } else {
      lik.data$jitter <- FALSE
      if (is.null(rho0)) {
        diagSl <- sapply(attr(S.data, "Sl"), diag)
        rho0 <- apply(diagSl, 2, function(y) uniroot(.guess, c(-1e2, 1e2), d=attr(beta, "diagH"), s=y)$root)
      } 
    }

    if (length(rho0) == 1) {
      rho00 <- rho0
      rho0 <- rep(rho0, nsp)
      attributes(rho0) <- attributes(rho00)
    }
      
    sp0 <- exp(as.vector(rho0) %*% attr(S.data, 'A'))
    
    ## check for fixed smoothing parameters
    if (!is.null(sp)) {
      if (length(sp) != ncol(attr(S.data, 'A')))
        stop('Wrong number of smoothing parameters in argument "sp"')
      fixed <- sp >= 0
      if (any(fixed)) {
        replacer <- list(fixed = fixed)
        replacer$rho_change <- which(rowSums(attr(S.data, 'A')[, !fixed, drop = FALSE]) > 0)
        replacer$start <- numeric(nsp)
        rho0 <- rho0[replacer$rho_change]
        replacer$rho_fixed <- log(sp[fixed])
        lik.data$replacer <- replacer
        lik.data$some_sp_fixed <- TRUE
        sp0 <- exp(.pars2rho(rho0, lik.data, S.data))
        if (all(fixed))
          lik.data$outer <- "fixed"
      }
      lik.data$jitter <- FALSE
    }
    
    lik.data$S <- .makeS(S.data, sp0)
    
    ## perform outer iteration
    fit.reml <- .outer(rho0, beta, family.info$lik.fns, lik.data, S.data, control, correctV, lik.data$outer, trace)
    
    sp <- exp(.pars2rho(fit.reml$par, lik.data, S.data))
    lik.data$S <- .makeS(S.data, sp)
    
  } else {
    
    S.data <- NULL
    fit.reml <- .outer.nosmooth(beta, family.info$lik.fns, lik.data, control, trace)
    
  }
  
  ## covariance matrices
  VpVc <- .VpVc(fit.reml, family.info$lik.fns, lik.data, S.data, correctV=correctV, sandwich=temp.data$sandwich, smooths=smooths, trace=trace)
  
  ## effective degrees of freedom
  edf <- .edf(fit.reml$beta, family.info$lik.fns, lik.data, VpVc, temp.data$sandwich)
  
  ## update mgcv objects
  names(temp.data$gams) <- family.info$nms
  gams <- .swap(fit.reml, temp.data$gams, lik.data, VpVc, temp.data$gotsmooth, edf, smooths, S.data)
  
  ## add extra things that make an evgam object
  ## differ from a list of mgcv objects
  
  gams <- .finalise(gams, data, family.info$lik.fns, lik.data, S.data, fit.reml, 
                    VpVc, family, temp.data$gotsmooth, formula, response.name, 
                    removeData, edf, family.info$nms2, family.info$respnms)
  
  return(gams)
                  
}

#' Create control parameters for evgam fitting
#'
#' @description
#' Defines and updates optimization settings for both the inner and outer iterations 
#' used in extreme value generalized additive models (`evgam`).
#'
#' @param inner An optional named \code{list} of control parameters to override 
#'   the default values for the inner optimization loop. Defaults to \code{NULL}.
#' @param outer An optional named \code{list} of control parameters to override
#'   the default values for the outer optimization loop. Defaults to \code{NULL}.
#' @param inits An optional named \code{list} of control parameters to override
#'   the default values for finding initial basis coefficients; see Details.
#'   Defaults to \code{NULL}.
#'
#' @details 
#' The function returns a nested list containing settings for \code{outer} and 
#' \code{inner} optimization. Each sub-list can configure the following parameters:
#' \itemize{
#'   \item \code{steptol} Step length tolerance. Iteration terminates if the
#'     Euclidean norm of a proposed step falls below this value.
#'     Defaults: outer = \code{1e-4}, inner = \code{1e-12}.
#'   \item \code{itlim} Maximum number of iterations allowed.
#'     Defaults: outer = \code{100}, inner = \code{100}.
#'   \item \code{fntol} Function convergence tolerance. Iteration terminates
#'     if the absolute change in the objective is below this value.
#'     Defaults: outer = \code{1e-6}, inner = \code{1e-8}.
#'   \item \code{gradtol} Gradient convergence tolerance. Iteration terminates
#'     if the maximum absolute gradient is below this value.
#'     Defaults: outer = \code{1e-2}, inner = \code{1e-5}.
#'   \item \code{stepmax} Maximum step size. Steps are rescaled so that their
#'     largest absolute element is at most this value, to prevent excessive
#'     jumps. Defaults: outer = \code{3}, inner = \code{100}.
#'   \item \code{alpha0} Initial step length multiplier for backtracking line
#'     searches in Newton iterations; BFGS iterations start from 1.
#'     Defaults: outer = \code{10}, inner = \code{1}.
#'   \item \code{dgradtol} Gradient stagnation tolerance. Iteration terminates
#'     if the maximum absolute gradients of the last four iterations differ
#'     by less than this value. Defaults: outer = \code{1e-4}, inner = \code{1e-6}.
#'   \item \code{rho0} Backtracking factor for line searches in Newton
#'     iterations: after a rejected step, the step length multiplier is
#'     multiplied by this value (or by 0.1 when it equals 1); BFGS iterations
#'     halve it. Defaults: outer = \code{0.5}, inner = \code{0.5}.
#' }
#'
#' The \code{inits} sub-list controls how initial basis coefficients are found
#' before the inner iterations start, using \link[stats]{optim}'s default
#' Nelder-Mead method on the unpenalized negative log-likelihood:
#' \itemize{
#'   \item \code{neldermead} An integer giving how much Nelder-Mead
#'     optimization is used. With \code{0}, none is used; with \code{1}, the
#'     constant (intercept-only) model's coefficients, used when
#'     \code{evgam(..., inits = NULL)}, are refined by Nelder-Mead before
#'     Newton iterations; with \code{2}, all initial basis coefficients are
#'     additionally refined by Nelder-Mead, followed by Newton iterations.
#'     Values above \code{0} can help when Newton iterations from the default
#'     starting values fail, e.g. for distributions with bounded support, at
#'     extra computational cost. Default: \code{0}.
#'   \item \code{maxit} Maximum number of Nelder-Mead iterations, passed to
#'     \link[stats]{optim} as \code{control$maxit}. Default: \code{500}.
#' }
#'
#' @return A nested named \code{list} with three components: \code{outer},
#'   \code{inner} and \code{inits}. Each component contains the finalized
#'   tuning values used by the fitting algorithms.
#' 
#' @export
#' 
#' @examples
#' # Generate default control parameters
#' default_control <- evgam.control()
#' 
#' # Customise specific inner loop parameters
#' custom_control <- evgam.control(inner = list(itlim = 500, gradtol = 1e-6))
#'
#' # Refine initial values with Nelder-Mead
#' nm_control <- evgam.control(inits = list(neldermead = 1, maxit = 1000))
#'
evgam.control <- function(inner = NULL, outer = NULL, inits = NULL) {
  out <- list(outer = list(steptol = 1e-4, 
                           itlim = 1e2, 
                           fntol = 1e-6, 
                           gradtol = 1e-2, 
                           stepmax = 3, 
                           alpha0 = 10, 
                           dgradtol = 1e-4,
                           rho0 = .5),
              inner = list(steptol = 1e-12, 
                           itlim = 1e2, 
                           fntol = 1e-8, 
                           gradtol = 1e-5, 
                           stepmax = 1e2, 
                           alpha0 = 1, 
                           dgradtol = 1e-6,
                           rho0 = .5),
              inits = list(neldermead = 0,
                           maxit = 500))
  
  if (!is.null(inner)) {
    if (!is.list(inner)) {
      stop("control argument 'inner' must be a list")
    } else {
      for (i in names(inner)) {
        out$inner[i] <- inner[i]
      }
    }
  }
  
  if (!is.null(outer)) {
    if (!is.list(outer)) {
      stop("control argument 'outer' must be a list")
    } else {
      for (i in names(outer)) {
        out$outer[i] <- outer[i]
      }
    }
  }
  
  if (!is.null(inits)) {
    if (!is.list(inits)) {
      stop("control argument 'inits' must be a list")
    } else {
      for (i in names(inits)) {
        out$inits[i] <- inits[i]
      }
    }
  }
  
  out
  
}

#' Extract Model Fitted Values
#'
#' @param object a fitted \code{evgam} object
#' @param ... not used
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' fitted(m_gev)
#'
#' @return Fitted values extracted from the object `object'.
#' 
#' @export
#' 
fitted.evgam <- function(object, ...) {
  predict(object)
}

#' Simulations from a fitted \code{evgam} object
#'
#' @param object a fitted \code{evgam} object
#' @param nsim an integer giving the number of simulations
#' @param seed an integer giving the seed for simulations
#' @param newdata a data frame
#' @param type a character string, as in \code{predict.evgam}; defaults to \code{"quantile"}
#' @param probs a scalar or vector of probabilities for quantiles; defaults to NULL
#' @param threshold a scalar, vector or matrix, which is added to each simulation if \code{family == "gpd"}; defaults to 0
#' @param marginal a logical: should simulations integrate out smoothing parameter uncertainty? Defaults to TRUE
#' @param ... arguments to be passed to \code{predict.evgam}
#'
#' @return Simulations of parameters or quantiles
#'
#' @seealso \link{predict.evgam}
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' # simulations of link GEV parameters for fremantle data
#' simulate(m_gev, nsim=5)
#' # simulations for Year 1989
#' y1989 <- data.frame(Year = 1989)
#' # link GEV parameter simulations
#' simulate(m_gev, nsim=5, newdata = y1989)
#' # GEV parameter simulations
#' simulate(m_gev, nsim=5, newdata = y1989, type = "response")
#' # 10-year return level simulations
#' simulate(m_gev, nsim=5, newdata = y1989, type= "quantile", prob = .9)
#' # 10- and 100-year return level simulations
#' simulate(m_gev, nsim=5, newdata = y1989, type= "quantile", prob = c(.9, .99))
#'
#' @export
#' 
simulate.evgam <- function(object, nsim=1e3, seed=NULL, newdata, 
                           type="link", probs=NULL, threshold=0, marginal=TRUE, ...) {
  family <- object$family
  
  # customs <- c("custom", "bgev", "gev2", "condex", "beta", "rlarge", "rlargec", 
  #                             "ltgamma", "ltgammab", "gevr", "weibull3", "gamma", "gamma3", "gpd2")
  # 
  # if (family %in% customs) {
    q_fn <- object$likfns$q
    unlink_fns <- object$likfns$unlink
    rnms <- object$rnms
  # }
    
  if (type == "quantile" & is.null(probs)) 
    stop("non-NULL `prob' required if `type = quantile'")
    
  if (is.null(q_fn) & type == 'quantile' & family != 'custom')
    stop(paste("type = 'quantile' not currently supported for family = '", family, "'", sep = ''))
    
               
  if (!is.null(probs)) 
    type <- "quantile"
  # if (is.null(newdata)) newdata <- object$data
  if (type %in% c("link", "response", "quantile")) {
    if(!exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
      runif(1) # initialize the RNG if necessary
    if(is.null(seed)) {
      RNGstate <- get(".Random.seed", envir = .GlobalEnv)
    } else {
      R.seed <- get(".Random.seed", envir = .GlobalEnv)
      set.seed(seed)
      RNGstate <- structure(seed, kind = as.list(RNGkind()))
      on.exit(assign(".Random.seed", R.seed, envir = .GlobalEnv))
    }
    if (marginal) {
      V.type <- "Vc" 
    } else {
      V.type <- "Vp"
    }
    if (!object$sparse) {
      B <- .pivchol_rmvn(nsim, object$coefficients, object[[V.type]])
    } else {
      B <- .pivchol_rmvn_sparse(nsim, object$coefficients, object[[V.type]])
    }
    idpars <- object$idpars
    X <- predict.evgam(object, newdata, type = "lpmatrix")
    nms <- names(X)
    B <- lapply(seq_along(X), function(i) B[idpars == i, , drop=FALSE])
    X <- lapply(seq_along(X), function(i) X[[i]] %*% B[[i]])
    names(X) <- nms
    if (type == "response") {
      # if (family != "exi") {
        # if (family %in% customs) {
          for (i in seq_along(nms)) {
            if (!is.null(unlink_fns[[i]]))
              X[[i]] <- unlink_fns[[i]](X[[i]])
          }
        # } else {
        #   unlink <- which(substr(nms, 1, 3) == "log")
        #   for (i in unlink) {
        #     X[[i]] <- exp(X[[i]])
        #     if (substr(nms[i], 1, 5) == "logit")
        #       X[[i]] <- X[[i]] / (1 + X[[i]])
        #   }
        # }
      # } else {
      #     X[[i]] <- object$linkfn(X[[i]])
      # }
    }
    # nms <- gsub("cloglog", "", nms)
    # nms <- gsub("probit", "", nms)
    # nms <- gsub("logit", "", nms)
    # nms <- gsub("log", "", nms)
    names(X) <- rnms
  }
  if (type == "quantile") {
    
    fmls <- formalArgs(q_fn)
    out0 <- X
    names(out0) <- paste('pars', seq_along(out0), sep = '')
    out <- list()
    
    for (i in seq_along(probs)) {
      
      out0$p <- probs[i]
      out[[i]] <- do.call(q_fn, out0)
      
    }
      
    names(out) <- paste("q", probs, sep=":")
    if (length(probs) == 1) {
      X <- out[[1]]
    } else {
      if (nrow(X[[1]]) == 1) {
        X <- t(sapply(out, c))
      } else {
        X <- out
      }
    }
  }
  return(X)
}

#' Log-likelihood, AIC and BIC from a fitted \code{evgam} object
#'
#' @param object a fitted \code{evgam} object
#' @param ... not used
#'
#' @return A scalar
#'
#' @examples
#' 
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' logLik(m_gev)
#' AIC(m_gev)
#' BIC(m_gev)
#'
#' @export
#' 
logLik.evgam <- function(object, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  out <- object$logLik
  attr(out, "df") <- attr(object, "df")
  attr(out, "nobs") <- nobs(object)
  class(out) <- "logLik"
  out
}

#' Plot a fitted \code{evgam} object
#'
#' @param x a fitted \code{evgam} object
#' @param onepage logical: should all plots be on one page, or on separate pages? Defaults to \code{TRUE}
#' @param which a vector of integers identifying which smooths to plot. The default \code{NULL} plots all smooths
#' @param main a character string or vector of plot titles for each plot. If not supplied default titles are used
#' @param ask logical: ask to show next plots if too many figures for current device?
#' @param ... extra arguments to pass to \link[mgcv]{plot.gam}
#'
#' @return Plots representing all one- or two-dimensional smooths
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' plot(m_gev)
#'
#' @export
#' 
plot.evgam <- function(x, onepage = TRUE, which = NULL, main, ask = !onepage, ...) {
  x <- x[x$gotsmooth]
  if (is.null(which)) {
    nplot <- sum(unlist(lapply(x, function(x) as.integer(sapply(x$smooth, function(y) y$plot.me)))))
    which <- seq_len(nplot)
  } else {
    nplot <- length(which)
  }
  if (onepage) {
    omfrow <- par("mfrow")
    #   nmfrow <- n2mfrow(nplot, asp = 3) # use when R 4.0.0 is old version
    nmfrow <- rev(n2mfrow(nplot))
    par(mfrow = nmfrow)
  }
  
  if (ask) {
    oask <- par("ask")
    if (nplot > prod(par("mfrow")) && dev.interactive()) {
      par(ask = TRUE)
    } else {
      ask <- FALSE
    }
  }
  
  current <- 1
  for (i in seq_along(x)) {
    for (j in seq_along(x[[i]]$smooth)) {
      if (current %in% which) {
        if (missing(main)) {
          mgcv::plot.gam(x[[i]], select = j, main = paste(names(x)[i], x[[i]]$smooth[[j]]$label, sep = ": "), ...)
        } else {
          mgcv::plot.gam(x[[i]], select = j, ...)
        }
      }
      current <- current + 1
    }
  }
  if (onepage)
    par(mfrow = omfrow)
  if (ask)
    par(ask = oask)
}

#' Summary method for a fitted \code{evgam} object
#'
#' @param object a fitted \code{evgam} object
#' @param ... not used
#'
#' @details
#' 
#' The key part of summary.evgam is p-values for smooths.
#' The tests use code directly taken from \code{mgcv 1.8-14}. This is 
#' to avoid use of \code{mgcv:::...} . Tests implement the method of
#' Wood (2013).
#'
#' @references
#'
#' Wood, S. N., (2013) On p-values for smooth components of an extended
#' generalized additive model, Biometrika 100(1) 221--228
#'
#' @return A \code{summary.evgam} object
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' summary(m_gev)
#'
#' @name summary.evgam
#'
#' @export
#' 
summary.evgam <- function(object, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  out <- list()
  out[[1]] <- .parametric.summary.evgam(object)
  out[[2]] <- .smooth.summary.evgam(object)
  class(out) <- "summary.evgam"
  out
}

#' @param x a \code{summary.evgam} object
#'
#' @rdname summary.evgam
#' 
#' @export
#' 
print.summary.evgam <- function(x, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  cat("\n")
  cat("** Parametric terms **")
  tab <- lapply(x[[1]], .tidyParametricTable)
  cat("\n")
  for (i in seq_along(tab)) {
    cat("\n")
    cat(names(tab)[[i]])
    cat("\n")
    print(tab[[i]])
  }
  cat("\n")
  cat("** Smooth terms **")
  tab <- lapply(x[[2]], .tidySmoothTable)
  cat("\n")
  for (i in seq_along(tab)) {
    cat("\n")
    cat(names(tab)[[i]])
    cat("\n")
    print(tab[[i]])
  }
  invisible(x)
}

#' Print a fitted \code{evgam} object
#'
#' @param x a fitted \code{evgam} object
#' @param ... not used
#'
#' @return The call of the \code{evgam} object
#'
#' @examples
#'
#' data(fremantle)
#' fmla_gev <- list(SeaLevel ~ s(Year, k=5, bs="cr"), ~ 1, ~ 1)
#' m_gev <- evgam(fmla_gev, fremantle, family = "gev")
#' print(m_gev)
#'
#' @export
#' 
print.evgam <- function(x, ...) {
  if (!missing(...)) warning("extra arguments discarded")
  print(x$call)
  invisible(x)
}

#' Bind a list of data frames
#'
#' @param x a list of data frames
#'
#' @return A data frame
#'
#' @examples
#'
#' z <- list(data.frame(x=1, y=1), data.frame(x=2, y=2))
#' dfbind(z)
#'
#' @seealso \link[base]{rbind}
#'
#' @export
#' 
dfbind <- function(x) {
  nms <- names(x[[1]])
  cls <- sapply(x[[1]], class)
  x <- lapply(nms, function(i) unlist(lapply(x, function(y) y[,i])))
  x <- as.data.frame(x)
  dt <- cls == "Date"
  if (any(dt)) {
    for (i in which(dt)) x[,i] <- as.Date(x[,i], origin="1970-01-01")
  }
  names(x) <- nms
  x
}

#' Scatter plot, with variable-based point colours
#'
#' @param x a vector of x coordinates
#' @param y a vector of y coordinates
#' @param z a variable for defining colours
#' @param n an integer giving the number of colour levels, supplied to \link[base]{pretty}
#' @param breaks a vector or breaks for defining color intervals; defaults to \code{NULL}, so \link[base]{pretty} and \code{n} are used on \code{z}
#' @param palette a function for the color palette, or colors between \code{breaks}; defaults to \link[grDevices]{heat.colors}
#' @param rev logical: should the palette be reversed? Defaults to \code{TRUE}
#' @param pch an integer giving the plotting character, supplied to \link[graphics]{plot}
#' @param add should this be added to an existing plot? Defaults to \code{FALSE}
#' @param z.lim xxx
#' @param ... other arguments passed to \link[graphics]{plot}
#' @param legend should a legend be added? Defaults to \code{FALSE}
#' @param n.legend an integer giving the approximate number of legend entries; defaults to 6
#' @param legend.pretty logical: should the legend values produced by \link[base]{pretty}? Otherwise they are exact. Defaults to \code{TRUE}
#' @param legend.x passed to \link[graphics]{legend}'s \code{x} argument
#' @param legend.y passed to \link[graphics]{legend}'s \code{y} argument
#' @param legend.horiz passed to \link[graphics]{legend}'s \code{horiz} argument
#' @param legend.bg passed to \link[graphics]{legend}'s \code{bg} argument
#' @param legend.plot passed to \link[graphics]{legend}'s \code{plot} argument
#'
#' @return A plot
#'
#' @examples
#'
#' x <- runif(50)
#' y <- runif(50)
#' colplot(x, y, x * y)
#' colplot(x, y, x * y, legend=TRUE, legend.x="bottomleft")
#' colplot(x, y, x * y, legend=TRUE, legend.pretty=FALSE, n.legend=10, 
#'   legend.x="bottomleft", legend.horiz=TRUE)
#'
#' @export
#' 
colplot <- function(x, y, z, n = 20, z.lim = NULL, breaks = NULL, palette = heat.colors, rev = TRUE, 
                    pch = 21, add = FALSE, ..., legend = FALSE, n.legend = 6, legend.pretty = TRUE, 
                    legend.plot = TRUE, legend.x, legend.y = NULL, legend.horiz = FALSE, legend.bg = par("bg")) {
  if (!is.null(breaks)) {
    brks <- breaks
  } else {
    if (!is.null(z.lim)) {
      brks <- pretty(z.lim, n)
    } else {
      brks <- pretty(z, n)
    }
  }
  n <- length(brks[-1])
  if (inherits(palette, "function")) {
    pal <- palette(n)
    if (rev) 
      pal <- rev(pal)
  } else {
    pal <- palette
    if (length(pal) != length(breaks) - 1)
      stop("length(palette) != length(breaks) - 1.")
  }  
  col <- pal[as.integer(cut(z, brks))]
  if (!add) 
    plot(x, y, type="n", ...)
  if (pch %in% 21:25) {
    points(x, y, bg=col, pch=pch, ...)
  } else {
    points(x, y, col=col, pch=pch, ...)
  }
  if (legend) {
    if (!legend.pretty) {
      brks2 <- seq(brks[1], brks[length(brks)], l=n.legend)
    } else {
      brks2 <- pretty(brks, n.legend)
    }
    n.legend <- length(brks2[-1])
    pal2 <- palette(n.legend)
    if (rev) pal2 <- rev(pal2)
    brks2 <- format(brks2, width=3, flag="0")
    lg <- paste(brks2[1:(n.legend - 1)], brks2[2:n.legend], sep=" - ")
    if (pch %in% 21:25) {
      lg <- legend(x=legend.x, y=legend.y, legend=lg, pch=pch, pt.bg=pal2,
                   horiz=legend.horiz, bg=legend.bg, plot=legend.plot)
    } else {
      lg <- legend(x=legend.x, y=legend.y, legend=lg, pch=pch, col=pal2,
                   horiz=legend.horiz, bg=legend.bg, plot=legend.plot)
    }
  }
  if (!legend.plot) 
    lg
}

#' Moore-Penrose pseudo-inverse of a matrix
#'
#' @param x a matrix
#' @param tol a scalar
#' 
#' @details
#' 
#' This function is merely a wrapper for Armadillo's pinv function with its
#' default settings, which, in particular uses the divide-and-conquer
#' method. If \code{tol} isn't provided Armadillo's default for pinv is used.

#' \code{ginv.evgam} mimics \link[MASS]{ginv} using Armadillo's pinv.
#'
#' @return A matrix
#' 
#' @references
#'
#' http://arma.sourceforge.net/docs.html#pinv
#'
#' @seealso \link[MASS]{ginv}
#'
#' @export
#' 
pinv <- function(x, tol=-1) {
  armapinv(x, tol)
}

#' @rdname pinv
#'
#' @export
#' 
ginv.evgam <- function(x, tol=sqrt(.Machine$double.eps)) {
  armaginv(x, tol)
}

#' More Sequence Generation
#'
#' Generate a sequence of values between a range.
#'
#' @param x a 2-vector
#' @param length an integer
#'
#' @return A vector
#'
#' @seealso \link[base]{seq}, \link[base]{seq_len}, \link[base]{seq_along}
#'
#' @examples
#'
#' seq_between(c(1, 9))
#' seq_between(range(runif(10)), 5)
#'
#' @export
#' 
seq_between <- function(x, length=NULL) {
  if (is.null(length)) {
    return(seq(x[1], x[2]))
  } else {
    return(seq(x[1], x[2], length=length))
  }
}

#' Convert a response vector in a data frame to a matrix
#'
#' @param x a data frame
#' @param formula a formula
#' 
#' @details
#' 
#' This function identifies repeated combinations of explanatory variables
#' in a \code{mgcv} \code{formula} and then creates a \eqn{n \times m} 
#' \code{matrix} response variable in which each row corresponds to one of 
#' \eqn{n} unique explanatory variable combinations and each column to one of 
#' \eqn{m} replicates with the combination. Here \eqn{m} is the maximum number
#' of replicates for an explanatory variable combination; rows of the \code{matrix}
#' are padded with \code{NA}s at the end where there are fewer than \eqn{m}
#' replicates.
#' 
#' @return A \code{data.frame}
#' 
#' @seealso \link{match}, \link{unique}, \link{duplicated}
#' 
#' @examples
#'
#' df0 <- expand.grid(x = 1:2, y = 3:4)
#' df1 <- rbind(df0, df0)
#' df1$z <- runif(nrow(df1))
#' df2matdf(df1, z ~ x + y)
#'
#' @export
#' 
df2matdf <- function(x, formula) {
  x <- as.data.frame(x)
  if (inherits(formula, 'formula'))
    formula <- list(formula)
  int <- mgcv::interpret.gam(formula)
  cols <- unique(unlist(lapply(int[seq_along(formula)], function(x) x[['fake.names']])))
  x2 <- x[, cols]
  x3 <- as.data.frame(lapply(x2, function(x) as.integer(as.factor(x))))
  x4 <- do.call(paste, c(x3, sep = ':'))
  ux4 <- !duplicated(x4)
  mtch <- match(x4, x4[ux4])
  resp <- int$response
  y <- split(as.vector(x[, resp]), mtch)
  nj <- sapply(y, length)
  nc <- max(nj)
  m <- matrix(NA, length(y), nc)
  m[cbind(rep(seq_along(y), nj), unlist(lapply(y, seq_along)))] <- unlist(y)
  ux2 <- x2[ux4, ]
  ux2[, resp] <- m
  ux2
}

#' Generate Random Multivariate Normal Draws via Pivoted Cholesky
#'
#' @description
#' An internal utility to simulate from a MVN distribution. By using a 
#' pivoted Cholesky decomposition, the function can handle semi-definite 
#' covariance matrices by effectively reducing the dimensionality to the 
#' numerical rank of the matrix.
#'
#' @param n Integer; the number of samples to generate.
#' @param mu Numeric vector; the mean vector of length \code{p}.
#' @param Sig Numeric matrix; the \code{p x p} covariance matrix.
#'
#' @return A matrix of dimension \code{n x p} where each row is a 
#'   random draw from the specified MVN distribution.
#'
#' @details 
#' The function extracts the pivoting index and the numerical rank from 
#' the result of \code{chol(Sig, pivot = TRUE)}. It then generates 
#' independent standard normal draws of dimension \code{r} (the rank) 
#' and transforms them using the Cholesky factor to match the target 
#' covariance and mean.
#'
#' @export
#' 
rmvnorm <- function(n, mu, Sig) {
  R <- suppressWarnings(chol(Sig, pivot = TRUE))
  piv <- order(attr(R, "pivot"))  ## reverse pivoting index
  r <- attr(R, "rank")  ## numerical rank
  V <- R[1:r, piv]
  Y <- crossprod(V, matrix(rnorm(n * r), r))
  t(Y + as.vector(mu))
}
