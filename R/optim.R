## Newton functions

.zerosinvec <- function(x, id) {
  out <- numeric(length(id))
  out[id] <- x
  out
}

.zerosinmat <- function(x, id) {
  out <- matrix(0, length(id), length(id))
  out[id, id] <- x
  out
}

.newton_step_inner <- function(pars, fn, sfn, ..., control, trace=0, kept = NULL,
                               attr2pass = 'beta') {

  steptol <- control$steptol
  itlim <- control$itlim
  fntol <- control$fntol
  gradtol <- control$gradtol
  dgradtol <- control$dgradtol
  stepmax <- control$stepmax
  alpha0 <- control$alpha0
  rho0 <- control$rho0
  ## optional: judge convergence by the final gradient alone
  strict_conv <- isTRUE(control$strict_conv)
  
  if (is.null(dgradtol))
    dgradtol <- 1e-4
  
  nms <- names(pars)
  
  pars0 <- pars
  if (is.null(kept))
    kept <- !logical(length(pars))
  
  it <- 0
  okay <- TRUE
  f0 <- fn(pars, ...)
  step1 <- NULL
  evals <- 1
  attr(pars, 'first') <- FALSE
  
  while (okay) {
    it <- it + 1
    if (!is.null(attr2pass))
      attributes(pars)[attr2pass] <- attributes(f0)[attr2pass]
    if (it == 1) {
      step0 <- sfn(pars, ..., kept = kept)
      gg <- 1e6 * 1:3
    }

    g <- attr(step0, "gradient")
    gg <- c(max(abs(g)), gg)
    
    if (trace)
      .itreport(f0, g, it - 1)
    
    if (gg[1] < gradtol) {
      report <- c("gradient tolerance reached")
      break
    }
    
    if (abs(diff(range(gg[1:4]))) < dgradtol) {
      report <- c("gradient difference tolerance reached")
      break
    }
    
    biggest <- max(abs(step0))
    if (biggest > stepmax)
      step0 <- step0 * stepmax / biggest
    
    alpha <- alpha0
    report <- NULL
    ls <- TRUE
    while(ls & is.null(report)) {
      step <- alpha * step0
      stepokay <- sqrt(sum(step^2)) > steptol
      if (!stepokay) {
        report <- c("step tolerance reached")
      } else {
        ## as.vector(): otherwise arithmetic copies step0's attributes
        ## (gradient, Hessian, cholHessian, ...) onto theta1, and so onto the
        ## returned pars, where the first ones (from the starting point)
        ## would take precedence over those at the solution
        theta1 <- pars - as.vector(step)
        if (!is.null(attr2pass))
          attributes(theta1)[attr2pass] <- attributes(f0)[attr2pass]
        names(theta1) <- nms
        f1 <- fn(theta1, ...)
        evals <- evals + 1
        d <- f1 - f0
        if (!is.finite(d))
          d <- 10
        if (d < 0) {
          if (!is.null(attr2pass))
            attributes(theta1)[attr2pass] <- attributes(f1)[attr2pass]
          step1 <- try(sfn(theta1, ..., kept=kept), silent=TRUE)
          if (inherits(step1, "try-error"))
            d <- 1
          if (any(!is.finite(attr(step1, "gradient"))) | any(!is.finite(attr(step1, "PP"))))
            d <- 1
        }
        if (d < 0) {
          f0 <- f1
          pars <- theta1
          if (!is.null(attr2pass))
            attributes(pars)[attr2pass] <- attributes(f0)[attr2pass]
          ls <- FALSE
          step0 <- step1
          if (abs(d) < fntol)
            report <- c("function tolerance reached")
        } else {
          alpha <- ifelse(alpha == 1, .1 * alpha, rho0 * alpha)
        }
      }
    }
    if (!is.null(report))
      break
    if (it == itlim) {
      report <- c("iteration limit reached")
      okay <- FALSE
    }
  }
  
  if (trace)
    cat(paste("\n ", it, "iterations:", report, "\n"))
  out <- list(par=as.vector(pars), objective=f0)
  ## attributes of pars, except any that step0 or f0 supply for the solution
  ap <- attributes(pars)
  ap <- ap[setdiff(names(ap), c(names(attributes(step0)), names(attributes(f0))))]
  out <- c(out, ap)
  if (!is.null(attr(step0, "PP")))
    kept <- .new.kept(attr(step0, "PP"), kept)
  out$kept <- kept
  out$convergence <- 0
  out$report <- report
  out$iterations <- it
  ## step0 holds the Newton step, and so the gradient, at the returned pars
  out$maxgrad <- max(abs(attr(step0, "gradient")))
  out$gradconv <- if (strict_conv) {
    is.finite(out$maxgrad) && out$maxgrad < gradtol
  } else {
    substr(report, 1, 4) == "grad"
  }
  if (!is.null(attr(f0, 'gradient'))) {
    out <- c(out, attributes(f0))
  } else {
    out <- c(out, attributes(step0))
  }
  out$fevaluations <- evals
  out
}

.rank2drop <- function(x) {
  nc <- ncol(x)
  R <- qr(x)
  r <- R$rank
  if (r < nc) {
    drop <- R$pivot[-seq_len(r)]
  } else {
    drop <- integer(0)
  }
  drop
}

.new.kept <- function(x, kept) {
  x <- x[kept, kept, drop=FALSE]
  nc <- ncol(x)
  R <- qr(x)
  r <- R$rank
  if (r < nc) {
    drop <- R$pivot[-seq_len(r)]
  } else {
    drop <- integer(0)
  }
  if (length(drop) > 0)
    kept[which(kept)[drop]] <- FALSE
  kept
}

.newton_step <- function(pars, fn, sfn, ..., control, trace=0, alpha0 = NULL) {
  
  nkept <- length(pars)
  fit0 <- .newton_step_inner(pars, fn, sfn, ..., control=control, trace=trace)
  nkept1 <- sum(fit0$kept)
  
  while(nkept > nkept1) {
    nkept <- nkept1
    fit0 <- .newton_step_inner(fit0$par, fn, sfn, ..., control=control, trace=trace, kept=fit0$kept)
    nkept1 <- sum(fit0$kept)
  }
  
  fit0
  
}

.itreport <- function(f, g, it) {
  report <- paste("\n Outer iteration ", it, ":", sep="")
  rep1 <- paste("  Outer max(|grad|):", signif(max(abs(g)), 3))
  rep2 <- paste("  Inner max(|grad|): ", signif(max(abs(attr(f, "gradient"))), 3), ".", sep="")
  report <- c(report, paste(rep1, rep2, sep="; "))
  cat(paste(report, collapse="\n"))
}


.BFGS <- function(pars, fn, gfn, ..., control, trace = 0, 
                  attr2pass = 'beta') {

  steptol <- control$steptol
  itlim <- control$itlim
  fntol <- control$fntol
  gradtol <- control$gradtol
  stepmax <- control$stepmax
  dgradtol <- control$dgradtol
  
  if (is.null(dgradtol))
    dgradtol <- 1e-4
  
  ## optional safeguards (control$safe = TRUE): accept descent steps whose
  ## update fails the curvature condition, skipping the update; and, instead
  ## of stopping with a large gradient, reset the inverse Hessian to a scaled
  ## identity and carry on
  safe <- isTRUE(control$safe)
  stall_gradtol <- if (is.null(control$stall_gradtol)) gradtol else control$stall_gradtol
  max_resets <- if (is.null(control$max_resets)) 5 else control$max_resets
  resets <- skipped <- 0
  just_reset <- FALSE
  scale_I <- 1                                   # s'y / y'y from the last good update
  can_reset <- function()
    safe && gg[1] > stall_gradtol && !just_reset && resets < max_resets
  do_reset <- function() {
    iH <<- scale_I * I
    resets <<- resets + 1
    just_reset <<- TRUE
    s0 <- crossprod(iH, g)
    b <- max(abs(s0))
    if (b > stepmax) s0 <- s0 * stepmax / b
    step0 <<- s0
    alpha <<- 1
  }
  
  nms <- names(pars)
  
  it <- 0
  okay <- TRUE
  f0 <- fn(pars, ...)
  if (!is.null(attr2pass) && !all(attr2pass %in% names(attributes(f0))))
    stop("the objective could not be evaluated at the starting values of the outer ",
         "iterations; try other starting values, e.g. through `inits` or the ",
         "starting smoothing parameters, or a simpler model")
  g1 <- NULL
  ## control$iH0 optionally gives a starting inverse Hessian approximation
  I <- diag(length(pars))
  iH <- if (is.null(control$iH0)) I else control$iH0
  updated <- FALSE
  attr(pars, 'first') <- FALSE
  
  while (okay) {
    it <- it + 1
    if (!is.null(attr2pass))
      attributes(pars)[attr2pass] <- attributes(f0)[attr2pass]
    if (it == 1) {
      g <- gfn(pars, ...)
      gg <- 1e6 * 1:3
    } else {
      g <- g1
    }
    gg <- c(max(abs(g)), gg)
    
    if (trace)
      .itreport(f0, g, it - 1)
    
    if (gg[1] < gradtol) {
      report <- c("gradient tolerance reached")
      break
    }
    
    if (abs(diff(range(gg[1:4]))) < dgradtol) {
      if (can_reset()) {
        iH <- scale_I * I
        resets <- resets + 1
        just_reset <- TRUE
        gg[2:4] <- 1e6 * 1:3                     # so it doesn't re-trigger straight away
      } else {
        report <- c("gradient difference tolerance reached")
        break
      }
    }
    
    step0 <- crossprod(iH, g)
    biggest <- max(abs(step0))
    if (biggest > stepmax)
      step0 <- step0 * stepmax / biggest
    alpha <- 1
    report <- NULL
    ls <- TRUE
    while(ls & is.null(report)) {
      step <- alpha * step0
      stepokay <- sqrt(sum(step^2)) > steptol
      if (!stepokay) {
        if (can_reset()) do_reset() else report <- c('step tolerance reached')
      } else {
        theta1 <- pars - step
        if (!is.null(attr2pass))
          attributes(theta1)[attr2pass] <- attributes(f0)[attr2pass]
        names(theta1) <- nms
        f1 <- fn(theta1, ...)
        d <- f1 - f0
        if (d < 0) {
          if (!is.null(attr2pass))
            attributes(theta1)[attr2pass] <- attributes(f1)[attr2pass]
          g1 <- gfn(theta1, ...)
          if (any(!is.finite(g1))) {
            d <- 1
          } else {
            yk <- g1 - g
            denom <- sum(- yk * step)
            if (denom <= 0 || !is.finite(denom)) {
              if (safe) skipped <- skipped + 1 else d <- 1   # safe: accept step, skip update
            } else {
              iH_old <- iH
              ## optional: before the first update, scale the identity by
              ## s'y / y'y (Nocedal & Wright, 2006, eq. 6.20)
              if (isTRUE(control$scale0) && !updated)
                iH <- denom / sum(yk^2) * I
              updated <- TRUE
              t1 <- I - tcrossprod(- step, yk) / denom
              t2 <- I - tcrossprod(yk, - step) / denom
              t3 <- tcrossprod(- step) / denom
              iH <- t1 %*% iH %*% t2 + t3
              if (any(!is.finite(iH))) {
                if (safe) {
                  iH <- iH_old
                  skipped <- skipped + 1
                } else {
                  d <- 1
                }
              } else {
                scale_I <- denom / sum(yk^2)
              }
            }
          }
        }
        if (d < 0) {
          f0 <- f1
          pars <- theta1
          if (!is.null(attr2pass))
            attributes(pars)[attr2pass] <- attributes(f0)[attr2pass]
          ls <- FALSE
          g <- g1
          just_reset <- FALSE
        } else {
          if (abs(d) < fntol) {
            if (can_reset()) do_reset() else report <- 'function tolerance reached'
          } else {
            alpha <- .5 * alpha
          }
        }
      }
    }
    if (!is.null(report)) 
      break
    if (it == itlim) {
      report <- 'iteration limit reached'
      okay <- FALSE
    }
  }
  if (trace) cat(paste("\n ", it, "iterations:", report, "\n"))
  out <- list(par=as.vector(pars), objective=f0)
  out <- c(out, attributes(pars))
  out$convergence <- 0
  out$report <- report
  out$iterations <- it
  if (!is.null(attr(f0, 'gradient'))) {
    out <- c(out, attributes(f0))
  }
  out$gradient <- g
  out$Hessian <- NULL
  out$resets <- resets
  out$skipped_updates <- skipped
  out
}
