## Exponential negative log-likelihood functions

.exp.d0 <- function(pars, likdata) {
ny <- ncol(likdata$y)
out <- lapply(seq_len(ny), function(i) expd0(split(pars, likdata$idpars), likdata$X[[1]], likdata$y[,i], likdata$dupid, likdata$duplicate))
out <- Reduce("+", out) / ny
out
}

.exp.d12 <- function(pars, likdata, sandwich = FALSE) {
ny <- ncol(likdata$y)
out <- lapply(seq_len(ny), function(i) expd12(split(pars, likdata$idpars), likdata$X[[1]], likdata$y[,i], likdata$dupid, likdata$duplicate))
out <- Reduce("+", out) / ny
out
}

.exp.d34 <- function(pars, likdata) {
ny <- ncol(likdata$y)
out <- lapply(seq_len(ny), function(i) expd34(split(pars, likdata$idpars), likdata$X[[1]], likdata$y[,i], likdata$dupid, likdata$duplicate))
out <- Reduce("+", out) / ny
out
}

.expfns <- list(d0=.exp.d0, d120=.exp.d12, d340=.exp.d34)

## link: the single linear predictor is the log rate, log(lambda)

.exp_unlink <- list(function(x) exp(x))
attr(.exp_unlink[[1]], "deriv") <- .exp_unlink[[1]]

## quantile function: for non-exceedance probability p, F^{-1}(p) = -log(1 - p) / lambda

.q_exp <- function(p, pars1) {
  rate <- exp(pars1)
  -log(1 - p) / rate
}

## derivative of the quantile w.r.t. the log rate (for delta-method standard errors)

.dq_exp <- function(p, pars1) {
  cbind(pars1 = log(1 - p) * exp(-pars1))
}

## distribution function

.p_exp <- function(x, pars1, log = FALSE) {
  rate <- exp(pars1)
  x <- pmax(x, 0)
  if (log) {
    out <- log1p(-exp(-rate * x))
  } else {
    out <- 1 - exp(-rate * x)
  }
  out
}

.expfns$q <- .q_exp
.expfns$dq <- .dq_exp
.expfns$unlink <- .exp_unlink
.expfns$p <- .p_exp

.expfns$initfn <- function(lst) {
  - log(mean(lst$y, na.rm = TRUE))
}
