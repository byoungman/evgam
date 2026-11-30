## Setup and fitting functions
#
# .setup.family
# --- identifies family, its # parameters, their names and its functions
#
# .smooth_info
# --- uses mgcv:::interpret.gam to obtain vectors of smoothing parameter names
# and smoothing basis types
#
# .setup.formula
# --- takes evgam formula and returns something useful for fitting
#
# .predictable.gam
# --- takes a gam(..., fit=FALSE) object and adds stuff so that mgcv::predict.gam works
#
# .X.evgam
# --- gives design matrices for a evgam object
#
# .setup.data
# --- takes data and evgam argument and return something useful for fitting
#
# .setup.pp.data
# --- takes data and converts to something useful for point process model with quadrature points
#
# .sandwich.C
# --- forms C matrix from curvature adjustment as in Chandler & Bate (2007)
#
# .setup.inner.inits
# --- gives initial basis coefficients, having first fitted constant model
#
# .guess
# --- guesses initial log smoothing parameters
#
# .sandwich
# --- updates fitting data if sandwich correction is to be used
#
# .outer
# --- performs outer iterations, i.e. smoothing parameter estimation
#
# .VpVc (in sparse.R now)
# --- computes variance-covariance matrices for basis coefficients
#
# .edf
# --- computes effective degrees of freedom
#
# .swap
# --- swaps elements in early GAM objects, created for fitting, with final estimates
#
# .finalise
# --- adds other useful things to final objects for user functions
#
# .re_process
# --- process stuff if any s(..., bs = 're')

############ .setup.family ##########################

.setup.family <- function(family, gpd, pp, egpd, formula, likfns, args) {
  
  big_list <- list()
  
  # family = 'gev'
  big_list$gev <- list(
    lik.fns = .gevfns, 
    npar = 3, 
    nms = c("mu", "lpsi", "xi"), 
    nms2 = c('location', 'logscale', 'shape'),
    respnms = c('location', 'scale', 'shape')
  )
  
  respnms <- character(0)
  
  if (is.null(args$aggregated)) {
    
    if (family == "gev") {
      lik.fns <- .gevfns
      npar <- 3
      nms <- c("mu", "lpsi", "xi")
      nms2 <- c('location', 'logscale', 'shape')
      respnms <- c('location', 'scale', 'shape')
    } 
      
    if (family == "gpd") {
      if (is.null(gpd$lower)) {
        lik.fns <- .gpdfns
        npar <- 2
        nms <- c("lpsi", "xi")
        nms2 <- c('logscale', 'shape')
        respnms <- c('scale', 'shape')
      } else {
        family <- 'gpdab'
        lik.fns <- .gpdabfns
        npar <- 2
        nms <- c("psi0", "xi0")
        nms2 <- c('logitscale', 'logitshape')
        respnms <- c('scale', 'shape')
      } 
    } 
    
    if (family == "gpd2") {
      lik.fns <- .gpd2fns
      npar <- 2
      nms <- c("lpsi", "txi")
      nms2 <- c('logscale', 'transshape')
      respnms <- c('scale', 'shape')
    } 

    if (family == "modgpd") {
      stop("'family='modgpd'' will return; in the mean time use `family='gpd''")
      # gone, but not forgotten
      lik.fns <- NULL
      npar <- 2
      nms <- c("lmodpsi", "xi")
      nms2 <- c('logscale', 'shape')
      respnms <- c('scale', 'shape')
    }
    
    if (family == "pp") {
      lik.fns <- .ppfns
      npar <- 3
      nms <- c("mu", "lpsi", "xi")
      nms2 <- c('location', 'logscale', 'shape')
      respnms <- c('location', 'scale', 'shape')
    }
    
    if (family == "gamma3") {
      lik.fns <- .gamma3fns
      npar <- 3
      nms <- c("mu", "ltheta", "lalpha")
      nms2 <- c('location', 'logscale', 'logshape')
      respnms <- c('location', 'scale', 'shape')
    }

    if (family == "gamma") {
      lik.fns <- .gammafns
      npar <- 2
      nms <- c("ltheta", "lalpha")
      nms2 <- c('logscale', 'logshape')
      respnms <- c('scale', 'shape')
    }

    if (family == "negbin") {
      lik.fns <- .negbinfns
      npar <- 2
      nms <- c("lmu", "lalpha")
      nms2 <- c('logmean', 'logsize')
      respnms <- c('mean', 'size')
    }

    if (family == "weibull") {
      lik.fns <- .weibfns
      npar <- 2
      nms <- c("llambda", "lk")
      nms2 <- c('logscale', 'logshape')
      respnms <- c('scale', 'shape')
    }
    
    if (family == "exi") {
      if (is.null(args$type))
        args$type <- 'logistic'
      if (args$type == 'logistic') {
        lik.fns <- .exilfns
      } else {
        if (args$type == 'probit') {
          lik.fns <- .exipfns
        } else {
          lik.fns <- .exicfns
        }
      }
    npar <- 1
    nms <- c("location")
    nms2 <- c('translocation')
    respnms <- c('location')
    }
    
    if (family == "ald") {
      lik.fns <- .aldfns
      npar <- 2
      nms <- c("mu", "lsigma")
      nms2 <- c('location', 'logscale')
      respnms <- c('location', 'scale')
    }
    
    if (family == "ltgamma") {
      lik.fns <- .ltgammafns
      npar <- 2
      nms <- c("lalpha", "lbeta")
      nms2 <- c('logshape', 'lograte')
      respnms <- c('shape', 'rate')
    }
    
    if (family == "ltgammab") {
      lik.fns <- .ltgammabfns
      npar <- 1
      nms <- c("lbeta")
      nms2 <- c('lograte')
      respnms <- c('rate')
    }
    
    if (family == "orthoggpd") {
      stop("'family='orthoggpd'' may not return")
      # gone, and possibly forgotten
      lik.fns <- NULL#ogpdfns
      npar <- 2
      nms <- c("lnu", "xi")
      nms2 <- c('logscale', 'shape')
      respnms <- c('scale', 'shape')
    }
    
    if (family == "transxigpd") {
      stop("'family='transxigpd'' may not return")
      # gone, and possibly forgotten
      lik.fns <- NULL#txigpdfns
      npar <- 2
      nms <- c("lpsi", "xi")
      nms2 <- c("logscale", "shape")
      respnms <- c("scale", "shape")
    }
    
    if (family == "transgev") {
      stop("'family='transgev'' may not return")
      # gone, and possibly forgotten
      lik.fns <- NULL#transgevfns
      npar <- 6
      nms <- c("mu", "lpsi", "xi", "A", "lB", "C")
      nms2 <- c('location', 'logscale', 'shape', 'A', 'logB', 'C')
      respnms <- c('location', 'scale', 'shape', 'A', 'B', 'C')
    }
    
    if (family == "exponential") {
      lik.fns <- .expfns
      npar <- 1
      nms <- c("llambda")
      nms2 <- c('lograte')
      respnms <- c('rate')
    }
    
    if (family == "poisson") {
      lik.fns <- .poisfns
      npar <- 1
      nms <- c("lmu")
      nms2 <- c('location')
      respnms <- c('location')
    }
    
    if (family == "gauss") {
      lik.fns <- .gaussfns
      npar <- 2
      nms <- c("mu", "logsigma")
      nms2 <- c('location', 'logscale')
      respnms <- c('location', 'scale')
    }
    
    if (family == "gw") {
      lik.fns <- .gwfns
      npar <- 2
      nms <- c("scale", "shape")
      nms2 <- c('logscale', 'shape')
      respnms <- c("scale", "shape")
    }

    if (family == "aggauss") {
      lik.fns <- .aggaussfns
      npar <- 4
      nms <- c("nu", "lkappa1", "lkappa2", "ldelta")
      nms2 <- c('location', 'logscale1', 'logscale2', 'shape')
      respnms <- c('location', 'scale1', 'scale2', 'shape')
    }

    if (family == "logitgauss") {
      lik.fns <- .logitgaussfns
      npar <- 2
      nms <- c("mu", "logsigma")
      nms2 <- c('location', 'logscale')
      respnms <- c('location', 'scale')
    }
    
    if (family == 'bgev') {
      lik.fns <- .bgevfns
      npar <- 3
      nms <- c("qalpha", "lsbeta", "transxi")
      nms2 <- c('location', 'logscale', 'transshape')
      respnms <- c('location', 'scale', 'shape')
    }
    
    if (family == 'condex') {
      
      if (is.null(args$distribution))
        args$distribution <- 'gaussian'
      
      if (args$distribution == 'aggauss') {

        lik.fns <- .condexaggfns
        npar <- 6
        nms <- c("talpha", "tbeta", "nu", "tkappa1", "tkappa2", "tdelta")
        nms2 <- c('alpha', 'beta', 'location', 'scale1', 'scale2', 'shape')
        respnms <- c('alpha', 'beta', 'location', 'scale1', 'scale2', 'shape')
        
      } else {
        
        lik.fns <- .condexfns
        npar <- 4
        nms <- c("talpha", "tbeta", "mu", "tsigma")
        nms2 <- c('alpha', 'beta', 'location', 'scale')
        respnms <- c('alpha', 'beta', 'location', 'scale')
        
      }
    }
    
    if (family == 'beta') {
      lik.fns <- .betafns
      npar <- 2
      nms <- c("lshape1", "lshape2")
      nms2 <- c('shape1', 'shape2')
      respnms <- c('shape1', 'shape2')
    }
    
    if (family == 'gev2') {
      lik.fns <- .gev2fns
      npar <- 3
      nms <- c("mu", "lpsi", "txi")
      nms2 <- c('location', 'logscale', 'transshape')
      respnms <- c('location', 'scale', 'shape')
    }

    if (family == 'gevr') {
      lik.fns <- .gevrfns
      npar <- 3
      nms <- c("mu", "lpsi", "txi")
      nms2 <- c('location', 'logscale', 'transshape')
      respnms <- c('location', 'scale', 'shape')
    }

    if (family == 'rlarge') {
      lik.fns <- .rlargefns
      npar <- 3
      nms <- c("mu", "lpsi", "txi")
      nms2 <- c('location', 'logscale', 'transshape')
      respnms <- c('location', 'scale', 'shape')
    }
    
    if (family == 'rlargec') {
      lik.fns <- .rlargecfns
      npar <- 3
      nms <- c("mu", "lpsi", "txi")
      nms2 <- c('location', 'logscale', 'transshape')
      respnms <- c('location', 'scale', 'shape')
    }
    
    if (family == 'weibull3') {
      lik.fns <- .weib3fns
      npar <- 3
      nms <- c("mu", "llambda", "lkappa")
      nms2 <- c('location', 'logscale', 'logshape')
      respnms <- c('location', 'scale', 'shape')
    }
    
    if (family == "egpd") {
      if (length(egpd) > 0)
        args[names(egpd)] <- egpd
      if (is.null(args$model))
        args$model <- 1
      if (args$model == 1) {
        lik.fns <- .egpd1fns
        npar <- 3
        nms <- c("lpsi", "xi", "lkappa")
        nms2 <- c('logscale', 'shape', 'logkappa')
        respnms <- c('scale', 'shape', 'kappa')
        attr(family, "type") <- 1
      } else {
        if (args$model == 2) {
          lik.fns <- .egpd2fns
          npar <- 5
          nms <- c("lpsi", "xi", "lkappa1", "lkappa2", "logitp")
          nms2 <- c('logscale', 'shape', 'logkappa1', 'logkappa2', 'logitp')
          respnms <- c('scale', 'shape', 'kappa1', 'kappa2', 'p')
          attr(family, "type") <- 2
        } else {
          if (args$model == 3) {
            lik.fns <- .egpd3fns
            npar <- 3
            nms <- c("lpsi", "xi", "ldelta")
            nms2 <- c('logscale', 'shape', 'logdelta')
            respnms <- c('scale', 'shape', 'delta')
            attr(family, "type") <- 3
          } else {
            lik.fns <- .egpd4fns
            npar <- 4
            nms <- c("lpsi", "xi", "ldelta", "lkappa")
            nms2 <- c('logscale', 'shape', 'logdelta', 'logkappa')
            respnms <- c('scale', 'shape', 'delta', 'kappa')
            attr(family, "type") <- 4
          }
        }
      }
    }
    
    if (length(likfns)) {
      lik.fns <- likfns
      family <- "custom"
      npar <- length(formula)
      if (is.null(names(formula))) {
        nms <- paste("par", seq_along(formula), sep = "_")
      } else {
        nms <- names(formula)
      }
    nms2 <- nms
    }
  } else {
    lik.fns <- .gevaggfns
    npar <- npar2 <- 4
    nms <- c("mu", "lpsi", "xi", "ltheta")
    nms2 <- c("location", "logscale", "shape", "logitdep")
    respnms <- c("location", "scale", "shape", "dep")
  }
  if (!exists("lik.fns"))
    stop(paste('family', family, 'unrecognised'))
  if (length(respnms) == 0)
    respnms <- nms2
  out <- list(npar=npar, npar2=npar, lik.fns=lik.fns, nms=nms, family=family, 
              nms2 = nms2, respnms = respnms)
}

############ .smooth.info ##########################

.smooth_info <- function(formula) {
  
  info <- mgcv::interpret.gam(formula)
  info <- info[1:(length(info) - 4)]
  
  cinfo <- unlist(info)
  
  get.smooth.n <- function(x) {
    if (length(x$margin)) {
      out <- length(sapply(x$margin, class))
    } else {
      out <- 1
    }
    out
  }
  
  get.smooth.spec <- function(x) {
    if (length(x$margin)) {
      out <- sapply(x$margin, class)
    } else {
      out <- class(x)
    }
    out
  }
  
  get.smooth.label <- function(x) {
    if (length(x$margin)) {
      out <- paste(x$label, sapply(x$margin, function(y) y$label), sep = ':')
    } else {
      out <- x$label
    }
    out
  }
  
  n.smooth.list <- sapply(info, function(x) sapply(x$smooth.spec, get.smooth.n))
  
  n.smooth <- unlist(n.smooth.list)
  
  out <- list(id = rep(seq_along(n.smooth), n.smooth))
  
  out$basis <- unlist(sapply(info, function(x) sapply(x$smooth.spec, get.smooth.spec)))
  
  out$names <- unlist(sapply(info, function(x) sapply(x$smooth.spec, get.smooth.label)))
  
  par.id <- sapply(n.smooth.list, function(x) ifelse(is.numeric(x), x, 0))
  
  out$par.id <- rep(seq_along(par.id), par.id)
  
  out
  
}

################ .setup.formula ##########################

.setup.formulae <- function(formula, npar, npar2, data, trace, nms) {
  # turn formula into list, which will be repeated.
  if (inherits(formula, "formula"))
    formula <- lapply(seq_len(npar), function(i) formula)
  smooth.specs <- .smooth_info(formula)
  # if (inherits(formula, "formula"))
  #   formula <- list(formula)
  # get variable names
  if (npar == 1) {
    if (!(length(formula) %in% c(npar, 1)))
      stop("length(formula) for this family should be 1")
  } else {
    if (!(length(formula) %in% c(npar, 1)))
      stop(paste("length(formula) for this family should be", npar, "(or 1 if all parameters are to have the same formula)"))
  }
  pred.vars <- unique(unlist(lapply(lapply(formula, mgcv::interpret.gam), "[[", "fake.names")))
  # pred.vars <- unique(unlist(lapply(formula, all.vars)))
  # check they're all in data or .GlobalEnv
  if (!all(pred.vars %in% names(data))) {
    missing.vars <- pred.vars[!(pred.vars %in% names(data))]
    missing.vars <- missing.vars[!(missing.vars %in% ls(.GlobalEnv))]
    if (length(missing.vars) > 0)
      stop(paste("Variable(s) '", paste(missing.vars, collapse=", "), "' not in `data' or `.GlobalEnv'.", sep=""))
  }
  # check if first element of list has response; otherwise get response name
  terms.list <- lapply(formula, terms.formula, specials=c("s", "te", "ti"))
  got.specials <- sapply(lapply(terms.list, function(x) unlist(attr(x, "specials"))), any)
  termlabels.list <- lapply(terms.list, attr, "term.labels")
  got.intercept <- sapply(terms.list, attr, "intercept") == 1
  for (i in seq_along(termlabels.list)) {
    if (length(termlabels.list[[i]]) == 0) {
      if (got.intercept[i]) {
        termlabels.list[[i]] <- "1"
      } else {
        stop(paste("formula element", i, "incorrectly specified"))
      }
    }
  }
  got.response <- sapply(terms.list, attr, "response") == 1
  if (!got.response[1]) {
    stop("formula has no response")
  } else {
    response.name <- as.character(formula[[1]])[2]
  }
  if (any(!got.response)) {
    for (i in which(!got.response)) {
      formula[[i]] <- reformulate(termlabels=termlabels.list[[i]], response=response.name)
    }
  }
  stripped.formula <- lapply(termlabels.list, function(x) reformulate(termlabels=x))
  censored <- FALSE
  # now allow for the possibility of a [a, b] response
  if (substr(response.name, 1, 5) == "cens(") {
    response.name <- substr(response.name, 6, nchar(response.name) - 1)
    response.name <- gsub(" ", "", response.name)
    response.name <- strsplit(response.name, ",")[[1]]
    if (length(response.name) > 2)
      stop("Censored response can only contain two variables.")
    rr <- response.name[2]
    # new_formula <- function(x) {
    #   fd <- deparse(x)
    #   fd2 <- strsplit(fd, '~')[[1]]
    #   fd2[1] <- response.name[1]
    #   fd3 <- paste(fd2, collapse = ' ~')
    #   as.formula(fd3)
    # }
    # formula <- lapply(formula, new_formula)
    formula <- lapply(termlabels.list, function(x) reformulate(termlabels=x, response=rr))
    censored <- TRUE
  }
  #
  attr(formula, "response.name") <- response.name
  pred.vars <- pred.vars[!(pred.vars %in% response.name)]
  attr(formula, "predictor.names") <- pred.vars
  attr(formula, "stripped") <- stripped.formula
  attr(formula, "censored") <- censored
  attr(formula, "smooths") <- got.specials
  attr(formula, "npar") <- npar
  for (i in seq_along(formula)) {
    attr(formula[[i]], "intercept") <- got.intercept[i]
    attr(formula[[i]], "smooth") <- got.specials[i]
  }
  names(formula) <- nms
  int_list <- mgcv::interpret.gam(formula)[which(got.specials)]
  spnms <- unlist(lapply(lapply(int_list, function(x) x$smooth.spec), function(y) lapply(y, function(z) z$label)))
  spspecs <- unlist(lapply(lapply(int_list, function(x) x$smooth.spec), function(y) lapply(y, function(z) attr(z, 'class'))))
  attr(formula, 'smooth.specs') <- smooth.specs
  formula
}

############ .predictable.gam ##########################

.predictable.gam <- function(G, formula) {
  keep <- c("dev.extra", "pterms", "nsdf", "X", "terms", "mf", "smooth", "sp", "term.names")
  G <- G[keep]
  G$nb <- ncol(G$X)
  G$coefficients <- numeric(G$nb)
  old <- c("mf", "pP", "cl")
  new <- c("model", "paraPen", "call")
  is.in <- !is.na(match(old, names(G)))
  if (any(is.in)) names(G)[match(old[is.in], names(G))] <- new[is.in]
  G$formula <- formula
  class(G) <- "gamlist"
  G
}

############ .X.evgam ##########################

.X.evgam <- function(object, newdata = NULL, sparse = FALSE) {
  object <- object[sapply(object, inherits, what="gamlist")]
  if (is.null(newdata)) {
    X <- lapply(object, function(x) x$X)
  } else {
    for (i in seq_along(object)) 
      class(object[[i]]) <- "gam"
    X <- lapply(object, mgcv::predict.gam, newdata=newdata, type="lpmatrix")
  }
  for (i in seq_along(X))
    colnames(X[[i]]) <- object[[i]]$term.names
  if (sparse) 
    X <- lapply(X, as, 'dgCMatrix')
  names(X) <- names(object)
  X
}

############ .setup.data ##########################

## Observation weights for a family's likelihood functions, as a matrix the
## same dimension as the response: from likdata$args$weights if given (a
## matrix like the response, or a vector with one weight per row of it),
## otherwise all 1. Used by the likelihood functions of families that
## support weights (currently gev2 and gpd2), which pass it to C++ as wmat.
.wmat <- function(likdata) {
  y <- as.matrix(likdata$y)
  w <- likdata$args$weights
  if (is.null(w))
    return(matrix(1, nrow(y), ncol(y)))
  w <- as.matrix(w)
  if (all(dim(w) == dim(y)))
    return(w)
  if (length(w) == nrow(y))
    return(matrix(as.vector(w), nrow(y), ncol(y)))
  stop("weights should be a vector with one element per row of the response, ",
       "or a matrix the same dimension as the response")
}

.setup.data <- function(data, responsename, formula, family, nms, removeData, 
                        gpdargs, exiargs, aldargs, pp, knots, maxdata, maxspline, compact, sargs, 
                        outer, trace, gamma, bgevargs, sparse, args, ctrl, jitter) {
  
  # data
  
  deprecated_args <- c(gpdargs, exiargs, aldargs, sargs, bgevargs, pp)
  if (length(deprecated_args) > 0)
    warning('Use of ***.args = ... is deprecated. Use evgam(..., args = ...) instead.')
  args <- c(args, deprecated_args)
  
  for (i in seq_along(responsename)) {
    if (!(responsename[i] %in% names(data))) {
      if (responsename[i] %in% ls(.GlobalEnv)) {
        data[[responsename[i]]] <- get(responsename[i], envir = .GlobalEnv)
      } else {
        stop(paste('Cannot find', responsename[i], "in `data' or `.GlobalEnv'"))
      }
    }
  }

  ## weights, as a column of data so that they're dropped and subsampled
  ## with their rows below; a column name, or one row per row of data
  if (!is.null(args$weights)) {
    if (family %in% c("pp", "ppexi"))
      stop("weights aren't currently supported for family = 'pp'")
    w <- args$weights
    if (is.character(w) && length(w) == 1) {
      if (!(w %in% names(data)))
        stop(paste0("weights column '", w, "' not in names(data)"))
      w <- data[[w]]
    }
    w <- as.matrix(w)
    if (nrow(w) != nrow(data))
      stop("'weights' should have one row per row of 'data'")
    if (any(!is.finite(w)) || any(w < 0))
      stop("'weights' should be finite and non-negative")
    data$.evgam_weights <- w
  }

  for (i in seq_along(responsename)) {
    dm <- as.matrix(data[,responsename[i]])
    if (family != 'condex')
      data <- data[rowSums(!is.na(dm)) == ncol(dm), ]
  }
  
  if (family == 'condex')
    args$x <- as.matrix(args$x)
  
  if (nrow(data) > maxdata) {
    id <- sort(sample(nrow(data), maxdata))
    data <- data[id,]
    if (trace >= 0)
      message("`data' truncated to `maxdata' rows. Re-supply `data' to, e.g., `predict.evgam'")
  }
  
  if  (compact) {
    data.undup <- as.list(data[,unique(unlist(lapply(formula, function(y) unlist(lapply(mgcv::interpret.gam(y)$smooth.spec, function(x) x$term))))), drop=FALSE])
    data.undup <- lapply(data.undup, function(x) as.integer(as.factor(x)))
    if (length(data.undup) > 1) for (i in 2:length(data.undup)) data.undup[[1]] <- paste(data.undup[[1]], data.undup[[i]], sep=":")
    data.undup <- data.undup[[1]]
    gc()
    unq.id <- which(!duplicated(data.undup))
    data.unq <- data.undup[unq.id]
    dup.id <- match(data.undup, data.unq)
  }
  
  subsampling <- FALSE
  
  ## gams
  gams <- list()
  
  if (family %in% c("pp", "ppexi")) 
    data <- .setup.pp.data(data, responsename, args)
  
  for (i in seq_along(formula)) {
    if (nrow(data) > maxspline) {
      id <- sample(nrow(data), maxspline)
      gams[[i]] <- mgcv::gam(formula[[i]], data=data[id,], fit=FALSE, knots=knots, method="REML")
    } else {
      datau <- data
      datau[, responsename] <- rowMeans(as.matrix(datau[, responsename]), na.rm = TRUE)
      gams[[i]] <- mgcv::gam(formula[[i]], data=datau, fit=FALSE, knots=knots, method="REML")
    }
    gams[[i]] <- .predictable.gam(gams[[i]], formula[[i]])
  }
  
  gc()
  
  ## likelihood
  lik.data <- list(args = args)
  if (is.null(outer)) {
    if (sparse) {
      outer <- 'fd'
    } else {
      outer <- 'bfgs'
    }
  }
  lik.data$outer <- tolower(outer)
  lik.data$control <- ctrl
  lik.data$y <- as.matrix(data[,responsename, drop=FALSE])
  if (!is.null(data$.evgam_weights)) {
    lik.data$args$weights <- as.matrix(data$.evgam_weights)
    data$.evgam_weights <- NULL
  } else {
    lik.data$args$weights <- 0 * lik.data$y + 1
  }
  lik.data$Mp <- sum(unlist(sapply(gams, function(y) c(1, sapply(y$smooth, function(x) x$null.space.dim)))))
  lik.data$const <- .5 * lik.data$Mp * log(2 * pi)
  lik.data$nobs <- nrow(lik.data$y)
  if (is.null(lik.data$args$sandwich)) {
    lik.data$sandwich <- FALSE
  } else {
    lik.data$sandwich <- lik.data$args$sandwich
  }
  if (attr(formula, "censored")) {
    lik.data$censored <- TRUE
    # check right-censored values not below left censored values
    if (any(!is.finite(lik.data$y)))
      stop('Missing values must be removed prior to fitting a censored model.')
    if (any(lik.data$y[,2] < lik.data$y[,1]))
      stop("For censored response need right >= left in `cens(left, right)'")
    lik.data$cens.id <- lik.data$y[,2] > lik.data$y[,1]
    if (trace >= 0 & sum(lik.data$cens.id) == 0) {
      message("No response data appear to be censored. Switching to uncensored likelihood.")
      lik.data$censored <- FALSE
    }
  } else {
    lik.data$censored <- FALSE
  }
  if (family == "weibull") {
    if (min(lik.data$y) <= 0) 
      stop(expression("Weibull distribution has support (0, \U221E) in evgam."))
  }
  if (family == "gpd") {
    if (min(lik.data$y) <= 0) 
      stop(expression("GPD has support (0, \U221E) in evgam."))
  }
  if (family == "gpdab") {
    lower <- lik.data$args$lower
    if (is.null(lower))
      stop('args$lower and args$upper must be supplied if family = "gpdab"')
    upper <- lik.data$args$upper
    if (is.null(upper))
      stop('args$lower and args$upper must be supplied if family = "gpdab"')
    lik.data$args$lohi <- c(lower, upper)
    lik.data$gpdab <- c(lik.data$args$lohi[1:2], lik.data$args$lohi[3:4] - lik.data$args$lohi[1:2])
  }
  if (family == "exi") {
    if (!is.null(lik.data$args$thresh)) {
      lik.data$args$excid <- as.integer(lik.data$y > lik.data$args$thresh)
    } else {
      if (is.null(lik.data$args$excid)) {
        lik.data$args$excid <- exiargs$id
        if (is.null(lik.data$args$excid))
          stop('args$excid or exiargs$id is missing')
      }   
      if (is.character(lik.data$args$excid))
        lik.data$args$excid <- data[, lik.data$args$excid]
    }
    if (is.null(lik.data$args$nexi)) {
      lik.data$args$nexi <- exiargs$nexi
      if (is.null(lik.data$args$nexi)) {
        if (trace >= 0)
          message("nexi assumed to be 2.")
        lik.data$args$nexi <- 2
      }
    }
    if (is.null(lik.data$args$type)) {
      lik.data$args$type <- exiargs$link
      if (is.null(lik.data$args$type)) {
        lik.data$args$type <- 'logistic'
        if (trace >= 0)
          message("link assumed to be `logistic'.")
      }
    }
    links <- c('probit', 'logistic', 'cloglog')
    lik.data$args$link <- match(lik.data$args$type, links) - 1
    lik.data$y <- as.matrix(lik.data$y)
    }
  if (family %in% c("pp", "ppexi")) {
    lik.data$ppw <- attr(data, "weights") # point process quadrature weights
    if (ncol(lik.data$y) > 1)
      stop('2+-column response data')
    lik.data$y <- as.matrix(c(attr(data, "quad")[, responsename], lik.data$y[, 1]))
    lik.data$ppq <- rep(as.logical(1:0), c(nrow(attr(data, "quad")), nrow(data))) # identify quadrature points
    lik.data$ppcens <- attr(data, "cens")
    lik.data$weights <- attr(data, "cweights")
    lik.data$exi <- attr(data, "exi")
  }
  if (family == "ald") {
    if (is.null(args$tau)) 
      lik.data$args$tau <- .5
    if (is.null(args$C)) 
      lik.data$args$C <- .5
  }
  if (family == "bgev") {
    # defaults
    if (is.null(args$pa)) 
      args$pa <- .05
    if (is.null(args$pb)) 
      args$pb <- .2
    if (is.null(args$alpha)) 
      args$alpha <- .5
    if (is.null(args$beta)) 
      args$beta <- .5
    lik.data$other <- unlist(args[c('pa', 'pb', 'alpha', 'beta')])
  }
  if (lik.data$sandwich) 
    lik.data$sandwich.split <- data[, args$id]
  if (!compact) {
    if (nrow(data) > maxspline) {
      lik.data$X <- .X.evgam(gams, data, sparse)
    } else {
      lik.data$X <- .X.evgam(gams, NULL, sparse)
    }
    if (family %in% c("pp", "ppexi")) {
      ppX <- .X.evgam(gams, attr(data, "quad"), sparse)
      lik.data$X <- lapply(seq_along(ppX), function(i) rbind(ppX[[i]], lik.data$X[[i]]))
    }
    lik.data$dupid <- 0
    lik.data$duplicate <- 0
  } else {
    if (family %in% c("pp", "ppexi"))
      stop("Option compact = TRUE not currently possible for pp model.")
    lik.data$X <- .X.evgam(gams, data[unq.id,], sparse)#lapply(gams, .X.evgam, newdata=data[unq.id,])
    lik.data$dupid <- dup.id - 1
    lik.data$duplicate <- 1
  }
  for (i in seq_along(gams)) {
    if (removeData) 
      gams[[i]]$y <- NULL
  }
  if (length(lik.data$X) == 1 & length(nms) > 1) {
    for (i in 2:length(nms)) {
      lik.data$X[[i]] <- lik.data$X[[1]]
      gams[[i]] <- gams[[1]]
    }
  }
  nbk <- sapply(lik.data$X, ncol)
  lik.data$nb <- sum(nbk)
  lik.data$idpars <- rep(seq_along(lik.data$X), nbk)
  lik.data$LAid <- lik.data$idpars > 0
  lik.data$subsampling <- subsampling
  gotsmooth <- which(sapply(gams, function(x) length(x$sp)) > 0)
  lik.data$k <- 1 / gamma
  if (is.null(args$sandwich)) {
    lik.data$adjust <- 0
  } else {
    if (gamma != 1)
      stop("Can't have gamma != 1 and sandwich adjustment.")
    if (is.null(sargs$method)) 
      sargs$method <- "magnitude"
    if (sargs$method == "curvature") {
      if (trace > 0) 
        message(paste("Sandwich adjustment method: curvature"))
      lik.data$adjust <- 2
    } else {
      if (trace > 0) 
        message(paste("Sandwich adjustment method: magnitude"))
      lik.data$adjust <- 1
    }
  }
  ## aggregation
  if (!is.null(args$aggregated)) {
  if (args$aggregated) {
    agg <- list(agg = data[, args$id])
    if (sum(agg$agg) != length(args$data))
      stop("sum(data[,aggregated.args]) != length(aggregated.args$data)")
    agg$nxy <- sapply(args$data, nrow)
    agg$index <- rep(seq_along(agg$nxy), agg$nxy)
    agg$weights <- rep(1 / agg$nxy, agg$nxy)
    agg$X <- .X.evgam(lik.data$gams, dfbind(args$data))
    lik.data$agg <- agg
  }}
  if (is.null(sargs$force)) 
    sargs$force <- FALSE
  lik.data$force <- sargs$force
  lik.data$npar <- attr(formula, "npar")
  lik.data$sparse <- sparse
  lik.data$some_sp_fixed <- FALSE
  lik.data$jitter <- jitter
  list(lik.data=lik.data, gotsmooth=gotsmooth, data=data, gams=gams, sandwich=lik.data$adjust > 0)
}

############ .setup.pp.data ##########################

.setup.pp.data <- function(data, responsename, pp) {
  
  if (!is.null(pp$new.style)) {
    attr(data, 'quad') <- pp$data
    attr(data, 'weights') <- pp$weights
    attr(data, 'cweights') <- rep(1, nrow(data))
    attr(data, 'cens') <- NULL#rep(c(TRUE, FALSE), c(nrow(data), nrow(pp$data)))
    out <- data
  } else {
    
    nodes <- pp$nodes
    ny <- pp$ny
    weights <- pp$weights
    threshold <- pp$threshold
    r <- pp$r
    
    if (is.null(nodes) & is.null(ny))
      stop("Cannot have NULL pp.args$ny and pp.args$nodes.")
    if (is.null(threshold) & is.null(r)) 
      stop("Both pp$threshold and pp$r cannot be NULL")
    
    if (!is.null(pp$nodes)) { # start stuff with nodes
      
      ## option for integration over nodes added to evgam_0.1.2
      # otherwise integration over pp$id, and assumed constant
      print("Testing pp$nodes")
      
      if (!inherits(nodes, "data.frame")) {
        
        print("Nodes are a list")
        
        # Assume nodes for each variable given, and then use expand.grid
        # to get all combinations
        # Second column of each list element taken as weights, if present
        
        if (!inherits(nodes, "list")) {
          stop('Unrecognized class(pp$nodes)[1] not in c("data.frame", "list")')
        } else {
          nodes <- lapply(nodes, as.matrix)
          for (i in seq_along(nodes)) if (ncol(nodes[[i]]) == 1) nodes[[i]] <- cbind(nodes[[i]], 1)
          wts <- lapply(nodes, function(x) x[,2])
          wts <- Reduce("*", expand.grid(wts))
          nodes <- lapply(nodes, function(x) x[,1])
          nodes <- expand.grid(nodes)
          nd <- nrow(nodes)
          if (is.null(weights)) {
            weights <- 1
          } else {
            if (length(weights) > 1) {
              stop('Cannot have class(pp$nodes)[1] == "list" and length(pp$weights) > 1')
            } else {
              wts <- weights * wts
            }
          }
        }
        
        # Now deal with threshold
        
        if (!is.null(threshold)) {
          if (length(threshold) > 1) {
            stop('Cannot have length(threshold) > 1')
          } else {
            if (inherits(threshold, c("numeric", "integer"))) {
              data <- subset(data, data[,responsename] >= threshold)
              nodes[,responsename] <- threshold
            } else {
              if (inherits(threshold, "character")) {
                if (threshold %in% names(nodes)) {
                  names(nodes)[names(nodes) == threshold] <- responsename
                } else {
                  if (threshold %in% names(data)) {
                    data <- subset(data, data[,responsename] >= data[,threshold])
                  } else {
                    stop(paste(threshold, "not in names(data)"))
                  }
                  stop(paste(threshold, "not in names(nodes)"))
                }
              } else {
                stop('class(pp$threshold) not in c("numeric", "character")')
              }
            }
          }    
        } else {
          if (!is.null(pp$r)) {
            threshold <- sort(data[,responsename], decreasing=TRUE)[pp$r]
            nodes[,responsename] <- threshold
            data <- subset(data, data[,responsename] >= threshold)
          } else {
            stop('Both pp$r and pp$threshold cannot be NULL') # covered at start
          }
        }
        
        #   class(threshold)[1] == "character") {
        #     if (length(threshold) == 1) {
        #       if (threshold %in% names(nodes)) {
        #         if (threshold %in% names(data)) {
        #           data <- subset(data, data[,responsename] >= data[,threshold])
        #         } else {
        #           stop(paste(threshold, "not in names(data)"))
        #         }
        #       } else {
        #         stop(paste(threshold, "not in names(nodes)"))
        #       }
        #     } else {
        #       stop('class(threshold)[1] == "character" but length(threshold) != 1')
        #     }
        #   } else {
        #     if (class(pp$threshold)[1] %in% c("numeric", "integer")) {
        #       if (length(pp$threshold) == 1) {
        #         nodes[,responsename] <- pp$threshold   
        #       } else {
        #         stop('Cannot have class(nodes)[1] == "list" and length(pp$threshold) > 1')
        #       }
        #     } else {
        #       stop('class(pp$threshold)[1] not in c("numeric", "integer")')
        #     }
        #   }
        # } else {
        #   if (!is.null(pp$r)) {
        #     nodes[,responsename] <- sort(data[,responsename], decreasing=TRUE)[pp$r]
        #   } else {
        #     stop('Both pp$r and pp$threshold cannot be NULL')
        #   }
        # }
        
      } else {
        
        print("Nodes are a data.frame")
        
        # Assumes all nodes given
        
        nd <- nrow(nodes)
        
        # make integration weights
        # (this might become a bit more sophisticated, like ppgam, in future)
        if (is.null(pp$weights)) {
          wts <- rep(1, nrow(nodes))
        } else {
          if (length(pp$weights) == 1 & inherits(pp$weights, "character")) {
            wts <- nodes[,pp$weights]
            nodes[,pp$weights] <- NULL
          } else {
            if (length(pp$weights) == 1 & inherits(pp$weights, c("numeric", "integer"))) {
              wts <- rep(pp$weights, nd)
            } else {
              if (length(pp$weights) > 1 & inherits(pp$weights, c("numeric", "integer"))) {
                if (length(pp$weights) != nd) {
                  stop("nrow(pp$nodes) and length(pp$weights) not compatible")
                } else {
                  wts <- pp$weights
                }
              }
            }
          }
        }
        
        # Now deal with threshold
        
        if (!is.null(threshold)) {
          if (length(threshold) > 1) {
            stop('Cannot have length(threshold) > 1')
          } else {
            if (inherits(threshold, c("numeric", "integer"))) {
              nodes[,responsename] <- threshold
              data <- subset(data, data[,responsename] >= threshold)
            } else {
              if (inherits(threshold, "character")) {
                if (threshold %in% names(nodes)) {
                  names(nodes)[names(nodes) == threshold] <- responsename
                } else {
                  if (threshold %in% names(data)) {
                    data <- subset(data, data[,responsename] >= data[,threshold])
                  } else {
                    stop(paste(threshold, "not in names(data)"))
                  }
                  stop(paste(threshold, "not in names(nodes)"))
                }
              } else {
                stop('class(pp$threshold) not in c("numeric", "character")')
              }
            }
          }    
        } else {
          if (!is.null(pp$r)) {
            threshold <- sort(data[,responsename], decreasing=TRUE)[pp$r]
            nodes[,responsename] <- threshold
            data <- subset(data, data[,responsename] >= threshold)
          } else {
            stop('Both pp$r and pp$threshold cannot be NULL') # covered at start
          }
        }
        
        # if (!(responsename %in% names(nodes))) {
        #   if (class(pp$threshold)[1] %in% c("numeric", "integer")) {
        #     if (length(pp$threshold) == 1) {
        #       nodes[,responsename] <- pp$threshold   
        #     } else {
        #       if (length(pp$threshold) != nd) {
        #         stop('Need length(pp$threshold) in c(1, nrow(nodes)) for class(nodes)[1] == "data.frame".')
        #       } else {
        #         nodes[,responsename] <- pp$threshold   
        #       }
        #     }
        #   } else {
        #     if (!is.null(pp$r)) {
        #       nodes[,responsename] <- sort(data[,responsename], decreasing=TRUE)[pp$r]
        #       data <- subset(data, data[,responsename] >= nodes[1, responsename])
        #     } else {
        #       stop('Neither pp$r nor pp$threshold acceptably provided')
        #     }
        #   }
        # }
        
      }
      
      out <- data
      attr(out, "weights") <- wts
      attr(out, "quad") <- nodes
      if (is.null(pp$cens)) {
        attr(out, "cens") <- NULL
      } else {
        attr(out, "cens") <- data[out$row, pp$cens]
      }
      # if (is.null(pp$weights)) {
      attr(out, "cweights") <- rep(1, nrow(out))
      # } else {
      # #   attr(out, "cweights") <- pp$weights[out$row]
      #   attr(out, "cweights") <- rep(pp$weights, nrow(out))
      # }
      if (!is.null(pp$exi)) attr(out, "exi") <- data[,pp$exi]
      print(attributes(out)[c("weights", "quad", "cens")])
      
      # last line of stuff with nodes
      
    } else {
      ## simple constant partial point process
      data$row <- seq_len(nrow(data))
      ds <- split(data, data[,pp$id])
      wts <- pp$ny
      if (length(wts) == 1) {
        wts <- rep(wts, length(ds))
      } else {
        wts <- wts[match(names(ds), names(wts))]
      }
      nobs2 <- sapply(ds, nrow)
      ## start of original r-largest order statistic stuff
      data.quad <- do.call(rbind, lapply(ds, function(x) x[1,]))
      if (!is.null(pp$r)) {
        enough <- nobs2 > pp$r
        if (any(!enough)) warning(paste(sum(!enough), "unique pp.args$id removed for having fewer than r observations."))
        ds <- ds[enough]
        wts <- wts[enough]
        nid <- sum(enough)
        data.quad <- data.quad[enough,]
        if (pp$r != -1) {
          du <- sapply(ds, function(x) x[order(x[,responsename], decreasing=TRUE)[pp$r], responsename])
        } else {
          du <- sapply(ds, function(x) min(x[, responsename]))
        }
        ## end of ...
      } else {
        ## start of specified threshold stuff
        du <- sapply(ds, function(x) x[1, pp$threshold])
        nid <- length(du)
        ## end of specified threshold stuff
      }
      data.quad[,responsename] <- du
      ds <- lapply(seq_len(nid), function(i) subset(ds[[i]], ds[[i]][,responsename] >= du[i]))
      out <- dfbind(ds)
      attr(out, "weights") <- wts
      attr(out, "quad") <- data.quad
      if (is.null(pp$cens)) {
        attr(out, "cens") <- NULL
      } else {
        attr(out, "cens") <- data[out$row, pp$cens]
      }
      if (is.null(pp$weights)) {
        attr(out, "cweights") <-rep(1, length(out$row))
      } else {
        attr(out, "cweights") <- pp$weights[out$row]
      }
    }
  }
  out
}

############ .sandwich.C ##########################

.sandwich.C <- function(H, J) {
  iJ <- pinv(J)
  HA <- crossprod(H, crossprod(iJ, H))
  sH <- svd(H)
  M <- sqrt(sH$d) * t(sH$v)
  sHA <- svd(HA)
  MA <- sqrt(sHA$d) * t(sHA$v)
  solve(M, MA)
}

############ .setup.inner.inits ##########################

.setup.inner.inits <- function(inits, likdata, likfns, npar, family, args) {
  
  likdata0 <- likdata
  likdata0$sparse <- FALSE
  likdata0$X <- lapply(seq_along(likdata$X), function(i) matrix(1, nrow=nrow(likdata$X[[i]]), ncol=1))
  # likdata0$pp$X <- lapply(seq_along(likdata$pp$X), function(x) matrix(1, nrow=nrow(likdata$pp$X[[x]]), ncol=1))
  if (!is.null(likdata$args$aggregated))
    likdata0$agg$X <- lapply(seq_along(likdata$agg$X), function(i) matrix(1, nrow=nrow(likdata$agg$X[[i]]), ncol=1))
  likdata0$S <- diag(0, npar)
  likdata0$idpars <- seq_len(npar)
  
  if (is.null(inits)) {
    # if (!is.null(likfns$initfn)) {
      inits <- likfns$initfn(likdata0)
    # } else {
    # if (family == "egpd") {
    #   # inits <- numeric(npar)
    #   # inits[1:2] <- c(log(mean(likdata$y[,1])), .05)
    #   # if (attr(family, "type") == 2)
    #   #   inits <- c(inits[1:2], -1, 1, .25)
    # } else {
    #   if (npar == 1) {
    #     if (family == 'poisson') {
    #       # inits <- log(mean(likdata0$y[, 1]))
    #     } else {
    #       inits <- 2
    #     }
    #   }
    #   if (npar == 2) {
    #     if (family == "ald") {
    #       # inits <- c(quantile(likdata0$y[,1], likdata0$tau), log(sd(likdata0$y[,1])))
    #     } else {
    #       inits <- c(log(mean(likdata$y[,1])), .05)
    #       if (family == "transxigpd") 
    #         inits[2] <- .9
    #       # if (family == "gpdab") {
    #       #   if (inits[1] < likdata$gpdlohi[1] | inits[1] > likdata$gpdlohi[3])
    #       #     inits[1] <- mean(likdata$gpdlohi[c(1, 3)])
    #       #   if (inits[2] < likdata$gpdlohi[2] | inits[2] > likdata$gpdlohi[4])
    #       #     inits[2] <- mean(likdata$gpdlohi[c(2, 4)])
    #       #   inits[1] <- exp(inits[1])
    #       #   if (likdata$gpdlohi[4] < 0) {
    #       #     inits[2] <- likdata$gpdlohi[2] + .95 * (likdata$gpdlohi[4] - likdata$gpdlohi[2])
    #       #     inits[1] <- -1.1 * inits[2] * max(likdata$y[, 1])
    #       #   }
    #       #   likdata$ab <- c(likdata$gpdlohi[1:2], likdata$gpdlohi[3:4] - likdata$gpdlohi[1:2])
    #       #   inits <- -log(likdata$ab[3:4] / (inits - likdata$ab[1:2]) - 1)
    #       # }
    #       if (family == 'beta') {
    #         # ybar <- mean(likdata0$y, na.rm = TRUE)
    #         # vbar <- var(as.vector(likdata0$y), na.rm = TRUE)
    #         # t1 <- (ybar * (1 - ybar) / vbar - 1)
    #         # inits <- log(c(ybar * t1, (1 - ybar) * t1))
    #       }
    #       if (family %in% c('gauss', 'logitgauss')) {
    #         # if (family == 'logitgauss')
    #         #   likdata0$y <- 1 / (1 + exp(-likdata0$y))
    #         # inits <- c(mean(likdata0$y, na.rm = TRUE), log(sd(likdata0$y, na.rm = TRUE)))
    #       }
    #       if (family == 'ltgamma') {
    #         # ybar <- mean(likdata0$y - likdata0$args$left, na.rm = TRUE)
    #         # vbar <- var(as.vector(likdata0$y - likdata0$args$left), na.rm = TRUE)
    #         # inits <- ybar / vbar
    #         # inits <- c(log(ybar * inits), log(inits))
    #         # inits <- c(0, -log(ybar))
    #       }
    #       if (family == 'gamma') {
    #         # ybar <- mean(likdata0$y, na.rm = TRUE)
    #         # vbar <- var(as.vector(likdata0$y), na.rm = TRUE)
    #         # inits <- vbar / ybar
    #         # inits <- c(inits, c(ybar / inits))
    #         # inits <- log(inits)
    #       }
    #       if (family == 'gpd2') {
    #         # ybar <- mean(likdata0$y, na.rm = TRUE)
    #         # inits <- c(log(ybar), -log(.36))
    #       }
    #       if (family == 'gw') {
    #         # ybar <- -log(mean(likdata$args$p, na.rm = TRUE)) * mean(likdata0$y, na.rm = TRUE)
    #         # inits <- c(log(ybar), .1)
    #       }
    #       if (family == 'negbin') {
    #         # ybar <- mean(likdata0$y, na.rm = TRUE)
    #         # inits <- c(log(ybar), -5)
    #       }
    #     }
    #   }
    #   if (npar %in% 3:4) {
    #     if (family == "bgev") {
    #       # inits <- quantile(likdata0$y, .5, na.rm = TRUE)
    #       # inits <- c(inits, log(diff(quantile(likdata0$y, c(.25, .75), na.rm = TRUE))))
    #       # inits <- c(inits, -.5)
    #     } else {
    #       col <- ifelse(family == 'rlargec', likdata0$args$drop + 1, 1)
    #       inits <- c(sqrt(6) * sd(as.matrix(likdata0$y)[, col]) / pi, .05)
    #       inits <- c(mean(as.matrix(likdata0$y)[, col]) - .5772 * inits[1], log(inits[1]), inits[2])
    #       if (family %in% c("gev2", "rlarge", "rlargec", "gevr"))
    #         inits[3] <- .85
    #       if (npar == 4) 
    #         inits <- c(inits, .1)
    #       # if (family == 'condex')
    #       #   inits <- c(0, -1, mean(likdata0$y, na.rm = TRUE), log(sd(likdata0$y, na.rm = TRUE)))
    #       # if (family == 'aggauss')
    #       #   inits <- c(mean(likdata0$y, na.rm = TRUE), log(sd(likdata0$y, na.rm = TRUE)), log(sd(likdata0$y, na.rm = TRUE)), log(2))
    #       # if (family == 'weibull3') {
    #       #   yy <- likdata0$y
    #       #   inits <- min(yy) - .1
    #       #   yy <- yy - inits
    #       #   inits <- c(inits, log(mean(yy)), .5)
    #       # }
    #       # if (family == 'gamma3') {
    #       #   yy <- likdata0$y
    #       #   loc <- min(yy) - .1
    #       #   yy <- yy - loc
    #       #   ybar <- mean(yy, na.rm = TRUE)
    #       #   vbar <- var(as.vector(yy), na.rm = TRUE)
    #       #   inits <- vbar / ybar
    #       #   inits <- c(inits, c(ybar / inits))
    #       #   inits <- log(inits)
    #       #   inits <- c(loc, inits)
    #       # }
    #     }
    #   }
    #   if (npar == 6) {
    #     if (family == 'condex') {
    #       # inits <- c(0, -1, mean(likdata0$y, na.rm = TRUE), log(sd(likdata0$y, na.rm = TRUE)))
    #       # mu0 <- median(likdata0$y, na.rm = TRUE)
    #       # sigma1 <- mad(mu0 - likdata0$y[likdata0$y <= mu0])
    #       # sigma2 <- mad(likdata0$y[likdata0$y > mu0] - mu0)
    #       # if (args$distribution == 'aggauss')
    #       #   inits <- c(0, -2, mu0, log(1.5), log(sigma1), log(sigma2))
    #     } else {
    #       inits <- c(sqrt(6) * sd(likdata0$y[,1]) / pi, .05)
    #       inits <- c(mean(likdata0$y[,1]) - .5772 * inits[1], log(inits[1]), inits[2])
    #       inits <- c(inits, 0, 0, 1)
    #     }
    #   }
    # }
    # }
    likdata0$CH <- diag(length(inits))
    likdata0$compmode <- numeric(length(inits))
    if (likdata$control$inits$neldermead >= 1)
      inits <- optim(inits, .nllh.nopen, likdata=likdata0, likfns=likfns, control = list(maxit = likdata$control$inits$maxit))$par
    beta0 <- .newton_step_inner(inits, .nllh.nopen, .search.nopen, likdata=likdata0, likfns=likfns, control=likdata$control$inner)$par
  } else {
    if (is.list(inits)) {
      betamat <- expand.grid(inits)
      betanllh <- numeric(nrow(betamat))
      for (i in seq_len(nrow(betamat))) {
        beta0 <- unlist(betamat[i,])
        betanllh[i] <- likfns$nllh(beta0, likdata0)
      }
      beta0 <- betamat[which.min(betanllh),]
      print(beta0)
    } else {
      beta0 <- inits
    }
  }
  beta0 <- unlist(lapply(seq_len(npar), function(i) c(beta0[i], rep(0, ncol(likdata$X[[i]]) - 1))))
  compmode <- 0 * beta0
  k <- likdata$k
  if (!likdata$sparse) {
    CH <- diag(compmode + 1)
  } else {
    CH <- Matrix::Diagonal(length(beta0), compmode + 1)
  }
  likdata[c("k", "CH", "compmode")] <- list(k, CH, compmode)
  if (!likdata$sparse) {
    diagH <- diag(.gH.nopen(beta0, likdata=likdata, likfns=likfns)[[2]])
  } else {
    # diagH <- Matrix::Diagonal(length(beta0), .gH.nopen(beta0, likdata=likdata, likfns=likfns)[[2]])
    diagH <- Matrix::Diagonal(length(beta0))
  }
  if (likdata$sandwich) {
    beta0 <- .newton_step(beta0, .nllh.nopen, .search.nopen, likdata=likdata, likfns=likfns, control=likdata$control$inner)$par
    H <- .gH.nopen(beta0, likdata=likdata, likfns=likfns, sandwich=TRUE)
    if (family == "pp") {
      J0 <- H[[1]]
      J <- J0[,!likdata$ppq]
      J0 <- rowSums(J0[,likdata$ppq])
      J <- split(as.data.frame(t(J)), likdata$sandwich.split)
      wts <- sapply(J, nrow)
      wts <- wts / sum(wts)
      J <- sapply(J, colSums)
      J <- J + J0 %o% wts
      J <- tcrossprod(J)
    } else {
      J <- split(as.data.frame(t(H[[1]])), likdata$sandwich.split)
      J <- sapply(J, colSums)
      J <- tcrossprod(J)
    }
    H <- H[[2]]
    diagH <- diag(H)
    cholH <- try(chol(H), silent=TRUE)
    if (inherits(cholH, "try-error")) {
      if (!likdata$force) {
        stop("Hessian of unpenalised MLE not positive definite.\n  Supply `force=TRUE' to `sandwich.args' to perturb it to be positive definite.")
      } else {
        if (trace >= 0)
          message("Hessian perturbed to be positive definite for sandwich adjustment.")
        iH <- pinv(H)
      }
    } else {
      iH <- chol2inv(cholH)
    }
    if (likdata$adjust == 2) {
      cholJ <- try(chol(J), silent=TRUE)
      if (inherits(cholJ, "try-error") & likdata$adjust == 2) {
        HA <- crossprod(backsolve(cholJ, H, transpose=TRUE))
      } else {
        iHA <- tcrossprod(crossprod(iH, J), iH)
        choliHA <- try(chol(iHA), silent=TRUE)
        if (inherits(choliHA, "try-error")) {
          if (!likdata$force) {
            stop("Sandwich variance not positive definite.\n  Supply `force=TRUE' to `sandwich.args' to perturb it to be positive definite.")
          } else {
            if (trace >= 0)
              message("Sandwich variance perturbed to be positive definite.")
            HA <- pinv(iHA)
          }
        } else {
          HA <- chol2inv(choliHA)
        }
      }
      sH <- svd(H)
      M <- sqrt(sH$d) * t(sH$v)
      sHA <- svd(HA)
      MA <- sqrt(sHA$d) * t(sHA$v)
      CH <- solve(M, MA)
      compmode <- beta0
    } else {
      k <- 1 / mean(diag(crossprod(iH, J)))
    }
  }
  if (likdata$control$inits$neldermead >= 2) {
    likdata$CH <- CH
    likdata$compmode <- compmode
    beta0 <- optim(beta0, .nllh.nopen, likdata=likdata, likfns=likfns, control = list(maxit = likdata$control$inits$maxit))$par
    beta0 <- .newton_step_inner(beta0, .nllh.nopen, .search.nopen, likdata=likdata, likfns=likfns, control=likdata$control$inner)$par
  }
  if (family == 'gpdab')
    attr(beta0, 'ab') <- attr(inits, 'ab')
  attr(beta0, "k") <- k
  attr(beta0, "CH") <- CH
  attr(beta0, "compmode") <- compmode
  attr(beta0, "diagH") <- diagH
  beta0
}

############ .guess ##########################

.guess <- function(x, d, s) {
  okay <- s != 0
  val <- d / (d + exp(x) * s)
  mean(val[okay]) - .4
}

############ .sandwich ##########################

.sandwich <- function(likdata, beta) {
  likdata$k <- attr(beta, "k")
  likdata$CH <- attr(beta, "CH")
  likdata$compmode <- attr(beta, "compmode")
  bigX <- do.call(cbind, likdata$X)
  CHX <- bigX %*% likdata$CH
  CHX <- lapply(unique(likdata$idpars), function(i) CHX[,likdata$idpars == i])
  likdata$CHX <- CHX
  likdata
}

############ .outer ##########################

.outer <- function(rho0, beta, likfns, likdata, Sdata, control, correctV, outer, trace) {
  
  attr(rho0, "beta") <- beta
  
  if (likdata$jitter) {
    rho00 <- rho0
    f0 <- .reml0(rho0, likfns = likfns, likdata = likdata, Sdata = Sdata)
    attr(rho0, "beta") <- attr(f0, 'beta')
    f1 <- 0 * as.vector(rho0)
    for (i in seq_along(rho0)) {
      rho1 <- rho0
      rho1[i] <- rho0[i] + 1
      f1[i] <- .reml0(rho1, likfns = likfns, likdata = likdata, Sdata = Sdata)
    }
    adder <- c(0, 1)[1 + as.numeric(f1 < f0)]
    other_way <- which(f1 > f0)
    if (length(other_way) > 0) {
      for (i in other_way) {
        rho1 <- rho0
        rho1[i] <- rho0[i] - 1
        f1[i] <- .reml0(rho1, likfns = likfns, likdata = likdata, Sdata = Sdata)
      }
      not_adder <- which(f1[other_way] < f0)
      if (length(not_adder) > 0)
        adder[other_way[not_adder]] <- -1
    }
    attr(rho0, "beta") <- attr(f0, 'beta')
    cond <- TRUE
    it <- 0
    while(cond & it < 5) {
      rho1 <- rho0 + adder
      f1 <- .reml0(rho1, likfns = likfns, likdata = likdata, Sdata = Sdata)
      if (f1 < f0) {
        rho0 <- rho1
        f0 <- f1
        attr(rho0, "beta") <- attr(f0, 'beta')
        it <- it + 1
      } else {
        cond <- FALSE
      }
    }
  }
  # if (it == 0) {
  #   cond <- TRUE
  #   while(cond & it < 3) {
  #     rho1 <- rho0 - 1
  #     f1 <- .reml0(rho1, likfns = likfns, likdata = likdata, Sdata = Sdata)
  #     if (f1 < f0) {
  #       rho0 <- rho1
  #       print(as.vector(rho0))
  #       f0 <- f1
  #       attr(rho0, "beta") <- attr(f0, 'beta')
  #       it <- it + 1
  #     } else {
  #       cond <- FALSE
  #     }
  #   }
  # }
  
  if (likdata$sparse)
    correctV <- FALSE
  
  if (outer == "fixed") {
    
    fit.reml <- .reml0(rho0, likfns=likfns, likdata=likdata, Sdata=Sdata)
    fit.reml <- attributes(fit.reml)[c('objective', 'beta')]
    # fit.reml$invHessian <- diag(0 * rho0)
    # fit.reml$gradient <- 0 * rho0
    fit.reml$gradient <- NA
    
  } else {
    
    if (is.null(likfns$d340) & outer != "fd")
      outer <- "fd"
    
    # if (likdata$sparse)
    #   outer <- "fd"
    
    if (outer == 'newton3') {
      ctrl <- likdata$control$outer
      ctrl$itlim <- 10
      fit.reml <- .newton_step_inner(rho0, .reml0, .search.reml_diag, likfns=likfns, likdata=likdata, Sdata=Sdata, control=ctrl, trace=trace > 1)
      rho0 <- fit.reml$par
      attr(rho0, 'beta') <- fit.reml$beta
      outer <- 'newton'
    }
    
    if (outer == 'newton4') {
      ctrl <- likdata$control$outer
      ctrl$itlim <- 5
      fit.reml <- .BFGS(rho0, .reml0, .reml1, likfns = likfns, likdata = likdata, Sdata = Sdata, control = ctrl, trace = trace > 1)
      rho0 <- fit.reml$par
      attr(rho0, 'beta') <- fit.reml$beta
      outer <- 'newton'
    }
    
    if (outer == "newton") {
      fit.reml <- .newton_step_inner(rho0, .reml0, .search.reml, likfns=likfns, likdata=likdata, Sdata=Sdata, control=likdata$control$outer, trace=trace > 1)
    } else {
      if (outer == 'newton2') {
        fit.reml <- .newton_step_inner(rho0, .reml0, .search.reml_diag, likfns=likfns, likdata=likdata, Sdata=Sdata, control=likdata$control$outer, trace=trace > 1)
      } else {
      if (outer == "fd") {
        fit.reml <- .BFGS(rho0, .reml0, .reml1.fd, likfns=likfns, likdata=likdata, Sdata=Sdata, control=likdata$control$outer, trace=trace > 1)
      } else {
        fit.reml <- .BFGS(rho0, .reml0, .reml1, likfns=likfns, likdata=likdata, Sdata=Sdata, control=likdata$control$outer, trace=trace > 1)
      }
      }
    }  
    
    ## Hessian of the REML criterion at the estimates, for Vc. Computed here
    ## for all outer methods: Newton's result carries the attributes of the
    ## last .reml0() value, whose Hessian is the inner (coefficients') Hessian
    if (correctV) {
      rho1 <- fit.reml$par
      attr(rho1, "beta") <- fit.reml$beta
      fit.reml$Hessian <- try(.reml12(rho1, likfns=likfns, likdata=likdata, Sdata=Sdata)[[2]], silent=TRUE)
      if (inherits(fit.reml$Hessian, "try-error")) 
        fit.reml$Hessian <- try(.reml2.fd(rho1, likfns=likfns, likdata=likdata, Sdata=Sdata), silent=TRUE)
      if (inherits(fit.reml$Hessian, "try-error")) 
        fit.reml$Hessian <- .reml2.fdfd(rho1, likfns=likfns, likdata=likdata, Sdata=Sdata)
      fit.reml$invHessian <- .solve_evgam(fit.reml$Hessian)
    }
    
  }
  
  fit.reml$trace <- trace
  
  if (trace == 1 | (outer == 'fixed' & trace > 1)) {
    report <- "\n Final max(|grad|))"
    likdata$S <- .makeS(Sdata, exp(.pars2rho(fit.reml$par, likdata, Sdata)))
    report <- c(report, paste("   Inner:", signif(max(abs(.gH.pen(fit.reml$beta, likdata, likfns)[[1]])), 3)))
    report <- c(report, paste("   Outer:", signif(max(abs(fit.reml$gradient)), 3)))
    report <- c(report, "", "")
    cat(paste(report, collapse="\n"))
  }
  
  fit.reml
  
}

############ .outer.nosmooth ##########################

.outer.nosmooth <- function(beta, likfns, likdata, control, trace) {
  
  # fit.inner <- .newton_step(beta, .nllh.nopen, .search.nopen, likdata=likdata, likfns=likfns, control=likdata$control$inner)
  
  likdata$S <- diag(0 * beta)
  
  fit.inner <- .newton_step(beta, .nllh.pen, .search.pen, likdata=likdata, likfns=likfns, control=likdata$control$inner)
  
  # fit.inner <- nlminb(beta, .nllh.pen, .grad.pen, .hess.pen, likdata=likdata, likfns=likfns)
  
  if (trace > 1) {
  report <- "\n Final max(|grad|))"
  report <- c(report, paste("   Inner:", signif(max(abs(fit.inner$gradient)), 3)))
  report <- c(report, paste("   Outer:", NA))
  report <- c(report, "", "")
  cat(paste(report, collapse="\n"))
  }
  
  list(beta=fit.inner$par)
  
}

############ .edf ##########################

.edf <- function(beta, likfns, likdata, VpVc, sandwich) {
  if (!likdata$sparse) {
    if (VpVc$correctV) {
      out <- base::diag(base::crossprod(VpVc$Vc, VpVc$H0))
    } else {
      out <- base::diag(base::crossprod(VpVc$Vp, VpVc$H0))
    }
  } else {
    # out <- Matrix::diag(Matrix::crossprod(VpVc$Vp, VpVc$H0))
    out <- NULL
  }
  out
}

############ .VpVc ##########################

## inverse of a symmetric matrix restricted to its positive eigenspace, so
## that a smoothing parameter on a flat or non-convex part of the REML
## criterion contributes no uncertainty rather than negative variance
.pos_part_inverse <- function(H) {
  H <- as.matrix(H)
  eH <- eigen(.5 * (H + t(H)), symmetric = TRUE)
  pos <- eH$values > 1e-8 * max(abs(eH$values))
  U <- eH$vectors[, pos, drop = FALSE]
  U %*% (t(U) / eH$values[pos])
}

.VpVc <- function(fitreml, likfns, likdata, Sdata, correctV, sandwich, smooths, trace) {
  if (likdata$outer == 'fixed')
    correctV <- FALSE
  H0 <- .gH.nopen(fitreml$beta, likdata, likfns)[[2]]
  if (smooths) {
    lsp <- .pars2rho(fitreml$par, likdata, Sdata)
    sp <- exp(lsp)
    H <- H0 + likdata$S
  } else {
    H <- H0
  }
  if (!likdata$sparse) {
    Hd <- .Hdata(H)
    if (!likdata$sparse) {
      cholH <- try(chol(H), silent = TRUE)
    } else {
      cholH <- suppressWarnings(try(Matrix::chol(H), silent = TRUE))
    }
    if (inherits(cholH, "try-error") & trace >= 0) {
      message("Final Hessian of negative penalized log-likelihood not numerically positive definite.")
      Vc <- Vp <- pinv(H)
    } else {
      Vc <- Vp <- Hd$iH
    }
    if (smooths) {
      if (correctV) {
        cholVp <- try(chol(Vp), silent=TRUE)
        if (inherits(cholVp, "try-error")) {
          cholVp <- attr(.perturb(Vp), "chol")
        }
        attr(lsp, "beta") <- fitreml$beta
        spSl <- Map("*", attr(Sdata, "Sl"), exp(lsp))
        dbeta <- .d1beta(lsp, fitreml$beta, spSl, Hd)$d1
        # Vrho <- fitreml$invHessian
        A <- attr(Sdata, 'A')
        if (likdata$some_sp_fixed)
          A <- A[likdata$replacer$rho_change, drop = FALSE, ]
        Vrho <- .pos_part_inverse(crossprod(A, fitreml$Hessian %*% A))
        if (!likdata$sparse) {
          Vbetarho <- base::tcrossprod(dbeta %*% Vrho, dbeta)
        } else {
          Vbetarho <- Matrix::tcrossprod(dbeta %*% Vrho, dbeta)
        }
        VR <- matrix(0, nrow=likdata$nb, ncol=likdata$nb)
        Vc <- .perturb(Vp + Vbetarho + VR)
      } else {
        Vrho <- 0
      }
    } else {
      Vrho <- 0
    }
    out <- list(Vp = Vp, Vc = Vc, Vlsp = Vrho, H0 = H0, H = H, correctV = correctV)
  } else {
    out <- list(Vp = Matrix::Diagonal(nrow(H), x = 0), Vc = Matrix::Diagonal(nrow(H), x = 0), 
                Vlsp=NULL, H0 = H0, H = H, correctV = correctV)
  }
  out
}

############ .swap ##########################

.swap <- function(fitreml, gams, likdata, VpVc, gotsmooth, edf, smooths, Sdata) {
  Vp <- VpVc$Vp
  Vc <- VpVc$Vc
  if (smooths) {
    # bug fixed in evgam_0.1.2 if any(diff(gotsmooth)) != 1
    sp <- exp(.pars2rho(fitreml$par, likdata, Sdata))
    spl <- split(sp, unlist(sapply(seq_along(gams), function(x) rep(x, length(gams[[x]]$sp))))) 
    sp <- replace(lapply(seq_along(gams), function(x) NULL), gotsmooth, spl)
  }
  for (i in seq_along(gams)) {
    idi <- likdata$idpars == i
    gams[[i]]$coefficients <- fitreml$beta[idi]
    names(gams[[i]]$coefficients) <- gams[[i]]$term.names
    gams[[i]]$Vp <- Vp[idi, idi, drop = FALSE]
    gams[[i]]$Vc <- Vc[idi, idi, drop = FALSE]
    if (i %in% gotsmooth) gams[[i]]$sp <- sp[[i]]
    gams[[i]]$edf <- edf[idi]
  }
  gams
}

############ .finalise ##########################

.finalise <- function(gams, data, likfns, likdata, Sdata, fitreml, VpVc, family, gotsmooth,
                      formula, responsenm, removeData, edf, linkNames, respNames) {
  smooth.specs <- attr(formula, 'smooth.specs')
  names(gams) <- linkNames
  smooths <- length(gotsmooth) > 0
  Vp <- VpVc$Vp
  Vc <- VpVc$Vc
  if (smooths)
    gams$sp <- exp(.pars2rho(fitreml$par, likdata, Sdata))[attr(Sdata, 'rho_rep')]
  gams$nobs <- likdata$nobs
  gams$logLik <- -1e20
  fit.lik <- list(convergence=0)
  if (fit.lik$convergence == 0) {
    gams$logLik <- -.nllh.nopen(fitreml$beta, likdata, likfns)
    gams$logLik <- gams$logLik - likdata$const
  }
  if (fit.lik$convergence != 0) gams$AIC <- gams$BIC <- 1e20
  attr(gams, "df") <- sum(edf)
  gams$simulate <- list(mu=fitreml$beta, Sigma=Vp)
  gams$family <- family
  gams$idpars <- likdata$idpars
  nms <- names(gams)[seq_along(formula)]
  # tidy up print names a bit
  # if (family != "custom") {
  #   logits <- substr(nms, 1, 5) == "logit"
  #   if (any(logits))
  #     nms[logits] <- gsub("logit", "", nms[logits])
  #   logs <- substr(nms, 1, 3) == "log"
  #   if (any(logs))
  #     nms[logs] <- gsub("log", "", nms[logs])
  #   probits <- substr(nms, 1, 6) == "probit"
  #   if (any(probits))
  #     nms[probits] <- gsub("probit", "", nms[probits])
  # } # end name tidying
  gams$predictor.names <- attr(formula, "predictor.names")
  formula <- attr(formula, "stripped")
  names(formula) <- nms
  gams$call <- formula
  gams$response.name <- responsenm
  gams$gotsmooth <- gotsmooth
  if (!removeData) {
    if (family == "pp") {
      gams$data <- attr(data, "quad")
    } else {
      gams$data <- data
    }
  }
  gams$Vc <- Vc
  gams$Vp <- Vp
  gams$Vlsp <- VpVc$Vlsp
  gams$negREML <- fitreml$objective
  gams$coefficients <- as.vector(fitreml$beta)
  if (family == "ald") gams$tau <- likdata$tau
  if (family == "gpdab") gams$gpdab <- likdata$gpdab
  if (family == "exi") {
    gams$linkfn <- likdata$linkfn
    gams$exi.name <- likdata$exiname
  }
  for (i in seq_along(likdata$X)) {
    gams[[i]]$X <- likdata$X[[i]]
    if (likdata$duplicate == 1) 
      gams[[i]]$X <- gams[[i]]$X[likdata$dupid + 1,]
    gams[[i]]$fitted <- as.vector(likdata$X[[i]] %*% gams[[i]]$coefficients)
    names(gams[[i]]$coefficients) <- colnames(gams[[i]]$X)
  }
  if (!is.null(likdata$gpdab)) {
    likdata$other <- list(a1 = likdata$gpdab[1], 
                          a2 = likdata$gpdab[2], 
                          b1 = likdata$gpdab[1] + likdata$gpdab[3], 
                          b2 = likdata$gpdab[2] + likdata$gpdab[4])
  }
  if (family %in% c('ltgamma', 'ltgammab', 'gw')) 
    likdata$other <- likdata$args
  if (family == 'ald') 
    likdata$tau <- likdata$args$tau
  if (family == 'bgev') 
    likdata$other <- list(pa = likdata$other[1], 
                          pb = likdata$other[2], 
                          alpha = likdata$other[3], 
                          beta = likdata$other[4])
  gams$likdata <- likdata
  gams$likfns <- likfns
  if (smooths) gams$Sdata <- Sdata
  gams$formula <- formula
  gams$compacted <- likdata$duplicate == 1
  if (gams$compacted) gams$compactid <- likdata$dupid + 1
  smooth.terms <- unique(lapply(lapply(gams[gotsmooth], function(x) x$smooth), function(y) lapply(y, function(z) z$term)))
  smooth.terms <- unique(unlist(smooth.terms, recursive=FALSE))
  gams$plotdata <- list()
  for (i in seq_along(smooth.terms)) {
    lsti <- list()
    for (j in seq_along(smooth.terms[[i]])) {
      if (smooth.terms[[i]][j] %in% names(data)) {
        lsti[[j]] <- data[, smooth.terms[[i]][j], drop = FALSE]
      } else {
        lsti[[j]] <- get(smooth.terms[[i]][j], , envir = .GlobalEnv)
      }
    }
    lsti <- lapply(lsti, .matricize)
    gams$plotdata[[i]] <- unique(as.data.frame(lsti))
  }
  names(gams$coefficients) <- unlist(lapply(seq_along(likdata$X), function(i) paste(names(gams)[i], names(gams[[i]]$coefficients), sep = "_")))
  gams$ngam <- length(formula)
  gams$sparse <- likdata$sparse
  for (i in seq_along(gams[nms])[-gotsmooth])
    gams[[i]]$smooth <- NULL
  if (smooths)
    names(gams$sp) <- attr(Sdata, 'label')#smooth.specs$names
  gams$smooth.basis <- smooth.specs$basis
  gams$sp.par.id <- smooth.specs$par.id
  gams$re.info <- .re_process(gams)
  gams$re.some <- ifelse(is.null(gams$re.info), FALSE, TRUE)
  gams$rnms <- respNames
  class(gams) <- "evgam"
  return(gams)
}

.matricize <- function(x) {
  dimx <- dim(x)
  if (is.null(dimx))
    return(x)
  if (length(dimx) > 1) {
    x <- as.data.frame.matrix(x)
  }
  x
}


############ .re_process ######################################

.re_process <- function(obj) {
  basis <- obj$smooth.basis
  if (length(basis)) {
    is.re <- substr(basis, 1, 2) == 're'
    if (any(is.re)) {
      precs <- obj$sp[is.re]
      vars <- 1 / precs
      attr(vars, 'par.id') <- obj$sp.par.id[is.re]
      return(vars)
    }
  }
}
