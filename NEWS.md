## evgam 1.0.4

### Changes

* `cvevgam()`, by default for families whose likelihood uses observation weights (currently `gev2` and `gpd2`), now fits each training set with all rows, giving the validation rows a small weight, `holdout.weight` (default 1e-2), through `holdout = "weights"`. Their log-likelihood then acts as a log-barrier that keeps validation data within the support of each training fit, so that the criterion stays finite and smooth where a fit to the training rows alone would exclude validation data, e.g. beyond a GEV or GPD endpoint. `holdout = "subset"` fits the training rows alone, as before.

* `cvevgam()` gains `approx`. With `approx = "onestep"`, each training fit is approximated by `nsteps` Newton steps from the fit to all data, as in neighbourhood cross-validation (Wood, 2026), with step halving to keep all observations within the distribution's support, and the criterion's gradient is found by central differences (step `fd.eps`); this makes many splits, e.g. one per year, cheap. With `approx = "quadratic"`, one Newton step is taken without step halving, and each validation negative log-likelihood is replaced by its quadratic approximation about the fit to all data, as in Wood's (2026) QNCV, which is always finite. Counts of halved steps, and of steps that put validation data outside the support, are returned in `cv$linesearch`. The default, `approx = "exact"`, refits each training set.

* `cvevgam()` gains `train`, for splits given by the user as training rows, and `rho0.offset`, which is added to the REML log smoothing parameters to give the starting values; positive values start from smoother fits, which can help avoid a criterion that is not finite at the start for distributions with bounded support.

* `cvevgam()`'s inner fits are warm-started; a fit that fails or doesn't converge is continued with more iterations (`inner.itlim`), and then refitted from the average of the other splits' coefficients and from its initial coefficients. Inner fits use a tighter gradient tolerance than REML (`inner.gradtol`) and are judged converged by their final gradient. The numbers of unconverged inner fits are returned in `cv$inner`, with a warning if any remain at the selected smoothing parameters.

* `cvevgam()`'s outer BFGS iterations keep descent steps that fail the curvature condition, skipping the update, and reset the inverse Hessian approximation rather than stopping while the gradient is above `gradtol` (reported in `cv$optim`). If they still stop with gradient above `gradtol`, they are restarted from their last point, up to `restarts` times; whether they converged is returned as `cv$converged`. Their starting inverse Hessian approximation, `init.hessian`, is by default the identity scaled before the first update by s'y / y'y (Nocedal and Wright, 2006, eq. 6.20), and can instead be the identity, as for `evgam()`, or, with exact training fits, the inverse of the criterion's Hessian, found by central differences of its gradient. The default `gradtol` is 5e-2. These safeguards are internal options of the optimizer, which are off for `evgam()`.

* `cvevgam(..., Vrho = TRUE)` now only computes the approximate variance of the log smoothing parameters if the optimization converged; near-flat directions of the criterion contribute a bounded amount (`Vrho.tol`), and each log smoothing parameter's standard deviation can be capped (`Vrho.maxsd`).

* `cvevgam()`'s argument `sandwich` can now give the `type` for `evgam_sandwich()`. Its argument `check.grad` has been removed.

* `evgam_sandwich()` gains `type = "jackknife"`, which replaces `Vp` by a one-step leave-one-cluster-out jackknife (CR3-type) covariance matrix, reducing the downward bias of the sandwich with few clusters, and `type = "cvjackknife"`, which instead evaluates each cluster's score at its leave-out coefficients and agrees with `"jackknife"` to first order. With `bias = TRUE`, an allowance for smoothing bias, the difference between the Bayesian and frequentist covariance matrices, is added; with `bias = "scaled"`, it is multiplied by the ratio of the traces of the robust and frequentist covariance matrices, as in Wood (2026).

* For `family = "gev2"` and `family = "gpd2"`, `args$weights` gives observation weights, which `cvevgam()` and `evgam_sandwich()` carry into the training, validation and jackknife likelihoods.

* If REML's inner fit doesn't converge, it is now continued from where it got to, via `nlminb()` if possible, and then with more Newton iterations, and fits that fail are caught.

### Bug fixes

* Fixed the inner Newton iterations returning the gradient, Hessian and its Cholesky factor from their starting point rather than from the solution: arithmetic on the coefficients copied the Newton step's attributes onto them. The REML criterion's log-determinant term was therefore evaluated at the starting coefficients, which could stop the outer iterations early, and `trace` reported the starting gradient as the inner gradient.

* Fixed the analytic Hessian of the REML criterion with respect to the log smoothing parameters, which is used for the outer Newton iterations and, through `Vlsp`, for `Vc`. The second derivatives of the coefficients had the wrong sign for the term in the derivative of the Hessian, and indexed the penalised coefficients incorrectly; the second derivative of the penalty term was doubled on the diagonal; and, with some smoothing parameters fixed through `sp`, the Hessian was not reduced to the estimated smoothing parameters (an error, caught silently) or was reduced before rather than after transforming to them. The analytic gradient and Hessian now agree with finite differences.

* Fixed the REML gradient and Hessian for the curvature sandwich adjustment (`sandwich.args = list(method = "curvature")`). The Hessian of the adjusted log-likelihood is C'H(beta*)C, where beta* = compmode + C(beta - compmode), but its derivatives with respect to the log smoothing parameters omitted C' and C, so smoothing parameters didn't maximize the adjusted REML criterion; the second derivatives also omitted C from the second derivatives of the coefficients and from the eigenvectors of the Hessian, and applied it before rather than after the Hessian's preconditioning. Unadjusted and magnitude-adjusted fits were not affected by this.

* `Vc` now uses the inverse of the positive part of the REML Hessian, rather than its pseudo-inverse, so that smoothing parameters on flat or non-convex parts of the criterion contribute no uncertainty rather than negative variance; previously this could give a negative-definite `Vlsp` and hence nonsensical `Vc` and effective degrees of freedom.

* `evgam(..., outer = "newton")` failed when computing `Vc` (`non-conformable arguments`): the Newton iterations' result carried the inner fit's Hessian of the coefficients rather than the REML Hessian of the log smoothing parameters. The REML Hessian for `Vc` is now computed in the same way for all outer methods.

* The finite-difference fallback for the REML Hessian, used if the analytic Hessian fails, no longer fails with more than one smoothing parameter, and now uses central differences that include the dependence of the coefficients on the smoothing parameters.

* The sandwich adjustment's `method` and `force` are now read from `args`, like its other options; previously they were only read from the deprecated `sandwich.args`, so `args = list(sandwich = TRUE, id = ..., method = "curvature")` silently gave a magnitude adjustment. An unrecognised `method` is now an error, as are a missing `id`, or one that isn't a variable in `data`, and `compact = TRUE` or `sparse = TRUE`, which the adjustment doesn't support and which previously failed with internal errors. `args = list(sandwich = FALSE, ...)` now gives an unadjusted fit; previously it set up, but didn't apply, an adjustment.

* Fixed the curvature adjustment's setup, which inverted the result of the Cholesky decomposition of the clusters' score covariance, J: when J was singular, e.g. with fewer clusters than coefficients, it failed with an uninformative error from `svd()`. It now says that more clusters are needed (or perturbs with `force = TRUE`).

* Models with a single coefficient, e.g. `evgam(y ~ 1, family = "exponential")`, failed because their zero penalty matrix had no rows; they now fit, with or without a sandwich adjustment, whose cluster score covariance also had the wrong dimension for a single coefficient. The sandwich adjustment now also handles the quadrature points of `family = "ppexi"` as for `"pp"`.

* If the REML criterion can't be evaluated at the starting smoothing parameters, the outer BFGS iterations now stop with an informative error, rather than failing when the gradient is first evaluated.

## evgam 1.0.3

### Changes

* Added `cvevgam()` for choosing smoothing parameters by cross-validation, as an alternative to REML. Smoothing parameters maximize the cross-validated log-likelihood, using its analytic gradient with respect to the log smoothing parameters. Folds can be K-fold (`folds`) or repeated random splits in a given training-to-validation ratio (`ratio`), and can be blocked by a variable in `data` (`group`), e.g. years, so that dependent observations are not split between training and validation data. The returned object is an ordinary `evgam` object fitted to all data, with an extra component `cv`. Optional arguments give an approximate variance for the selected log smoothing parameters (`Vrho = TRUE`) and a sandwich adjustment of the final fit (`sandwich`).

* Added `evgam_sandwich()` for post-hoc cluster-robust (sandwich) adjustment of the variance-covariance matrices of a fitted `evgam` object, assuming independence between clusters identified by a variable in `data`. With `type = "full"`, `Vp` is replaced by the sandwich covariance matrix; with `type = "magnitude"`, it is scaled by a single factor. Estimates are unchanged. This works with smoothing parameters chosen by REML or by `cvevgam()`.

* `family = "exponential"` now supplies quantile, distribution and inverse-link functions, so `predict()` and `simulate()` support `type = "response"` and `type = "quantile"` for it.

* Documented the `inits` argument of `evgam.control()`, and corrected the descriptions and stated defaults of its `inner` and `outer` control parameters.

### Bug fixes

* Corrected code for the fitting of smooth-free models.

## evgam 1.0.2

### Changes:

* Smooths can now use `id` argument of `mgcv::s()` to allow multiple smooths to have same smoothing parameter.

* Objects in workspace can now be used in `evgam()`'s `formula` argument (as opposed to all variables needing to be part of `data`).

* Added function and class `geoevgam` with S3 method `plot` for fitting and plotting geometric extreme value models. (Thanks to Callum Murphy-Barltrop, Jenny Wadsworth and Miguel de Carvalho.)

* Added `type = 'qqplot2'` to `predict()` for residual-based QQ-plots. (Thanks to Jenny Wadsworth.)

* Added `family = 'gw'` for fitting generalised Weibull distribution. (Thanks to Cees de Valk.)

* Added `family = 'poisson'` for fitting Poisson distribution.

* Added `args(dist = 'aggauss')` for fitting `family = 'condex'` with asymmetric generalised Gaussian residuals. (Thanks again to Kristina Bratkova and Aiden Farrell.)

* Added `family = 'aggauss'` for fitting asymmetric generalised Gaussian distribution. (Thanks to Kristina Bratkova and Aiden Farrell.)

* GPD model with shape parameter constrained to [-0.5, 1.0] added with `family = "gpd2"`.

* Added `ltgamma` and `ltgammab` families for the left truncated gamma distribution with unknown and know shape, respectively. Use `args = list(lower = )` to give the scalar, vector or matrix of left-truncation points, and `args = list(alpha = )` to give scalar, vector or matrix of gamma distribution shape parameters with family `ltgammab`.

* Added `condex` family, for conditional extreme value model of Heffernan and Tawn (2004, https://doi.org/10.1111/j.1467-9868.2004.02050.x). For an example see https://byoungman.github.io/evgam/condex/.

* Added `beta` and `logitgauss` families.

* Added option `sparse = TRUE`, which coerces matrices to sparse matrices through package `Matrix` where possible. Particularly useful for `bs = 're'` or `bs = 'mrf'`.

* Added `df2matdf()` for turning a vector response to a matrix response if explanatory variable combinations are repeated.

* Added functionality to fit extended generalised Pareto distribution through `evgam(..., family = "egpd")`. See Naveau et al. (W2016, https://doi.org/10.1002/2015WR018552) and `family.evgam`. (Thanks to Touqeer Ahmad.)

* Added functionality to fit blended generalised extreme value (GEV) distribution through `evgam(..., family = "bgev")`. See Castro-Camilo et al. (2022, https://doi.org/10.1002/env.2742) and `family.evgam`. (Thanks to Jordan Richards.)

* Also added `dbgev()`, `pbgev()`, `qbgev()` and `rbgev()` for density, distribution function, quantile function and random generation, respectively, for the blended GEV distribution.

* Added functionality to fit models via custom likelihood functions, i.e. extending those available in `evgam` through `family = ...`. See `custom.family.evgam`.

* Added functionality to constrain both GPD parameters using `gpd.args = list(lower = ..., upper = ...)`. (Thanks to Callum Murphy-Barltrop.)

* GEV model with shape parameter constrained to [-0.5, 1.0] added with `family = "gev2"`.

### Bug fixes:

* Slight change to calculation of log determinant of penalty matrices and their derivatives for tensor smooths. Should implement algorithm in Appendix B of Wood (2011, https://doi.org/10.1111/j.1467-9868.2010.00749.x)

* That only variables are checked as being supplied to `data` is now properly detected. (Thanks, Simon Brown.)

* That values of smoothing parameters supplied to `evgam()` are properly recognised has been fixed.

## evgam 1.0.1

### Changes:

* Makevars and Makevars.win updated.

## evgam 1.0.0

### Changes:

* Version increased to 1.0.0 to reflect publication of Youngman (2022, JSS, \doi{10.18637/jss.v103.i03}).

* References to Youngman (2022, JSS, \doi{10.18637/jss.v103.i03}) added, where appropriate.

### Bug fixes:

* That all variables have been supplied to `data` is now properly detected.

## evgam 0.1.4

### Changes:

* None.

### Bug fixes:

* An error is thrown if there are fewer than r data for any pp.args$id, as opposed to r + 1 incorrectly implemented previously. (Thanks, Yousra El Bachir.)

## evgam 0.1.3

### Changes:

* `plot()` for an evgam object now calls `mgcv::plot.gam()` to plot smooths (with thanks to Debbie Dupuis for triggering this). `plot()` no longer has the `addMap` option, for adding map outlines via `maps::map()`; instead using one-figure devices with `maps::map()` separately is recommended.

* Calculations of log(|S|_+) for penalty matrix S now fully implements Wood (JRSSB, 2011(73)1, Appendix B).

* Calculations of log(|H|) for Hessian H now use diagonality simpifications; see Wood (book: GAMs in R 2nd ed. (2017) pp. 286).

## evgam 0.1.2

### Changes:

* The Fremantle data from package ismev have been added, and are used for examples. Usage is `data(fremantle)`, as in ismev.

* `colplot()` adds the option to add a legend, which defaults to `FALSE`.

* `logLik.evgam()` now returns an object of class `'logLik'`, allowing, e.g., `AIC()` and `BIC()` to be used.

* `extremal0()` has gone, as `extremal()` can now do the same.

* `evgam()`'s trace argument now allows -1, which suppresses any information on the console.

### Bug fixes:

* Negative response data now work okay with `family = "ald"`.

* `evgams()`'s formula argument may have smooths and parametric-only terms in any order. (Previously, smooths had
    to come first, so `formula = list(response ~ s(), ~ 1, ~ s())` broke.)
    
* `predict.evgam(object)` with `missing(newdata)` only gave one set predictions for `object$data`. It now gives predictions
   for all rows of `object$data` (as it should).

## evgam 0.1.1

### Changes:

* `plot.evgam()` now has informative y-axis labels for one-dimensional smooths.

### Bug fixes:

* Compilation flag with clang++ in gradHess.cpp addressed.

* `simulate.evgam()` correctly labels variables for `family = "response"`.

## evgam 0.1.0

* Initial release.
