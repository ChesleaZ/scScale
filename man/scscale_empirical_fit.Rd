\name{scscale_empirical_fit}
\alias{scscale_empirical_fit}
\alias{predict.scscale_empirical_fit}
\alias{coef.scscale_empirical_fit}
\alias{print.scscale_empirical_fit}
\title{Fit Manuscript Equations 2--4 Independently}
\usage{
scscale_empirical_fit(data, axis = c("umi", "cell", "batch"),
  x_col = NULL, mi_col = "I_empirical", level_col = NULL,
  weighting = NULL, n_starts = 30L, seed = 1,
  A_bounds = c(1e-12, 1e12), D_bounds = c(0, 1e12),
  control = list(maxit = 10000))
\method{predict}{scscale_empirical_fit}(object, newdata, ...)
\method{coef}{scscale_empirical_fit}(object, ...)
\method{print}{scscale_empirical_fit}(x, ...)
}
\description{Fit the cell-number, UMI-depth and batch-number laws directly to observed information scores, without sharing parameters across axes. The spike-model functions are separate.}
\arguments{
\item{data}{Observations for one method-target pair, holding other design variables fixed.}
\item{axis}{Resource axis: UMI depth, cell number or batch number.}
\item{x_col, mi_col}{Axis and information columns. Axis defaults to U, n or B.}
\item{level_col}{Optional grouping for goodness-of-fit scoring, such as planned thinning rate. Fitting groups remain distinct observed axis values.}
\item{weighting}{inverse_variance (default for UMI/cell), equal (equal level weights), or equal_replicate. Missing level variances cause equal-level fitting. Batch fits use equal replicate weights.}
\item{n_starts, seed}{Number of UMI shape-optimizer starting values and seed for additional starts beyond the deterministic 30-start grid.}
\item{A_bounds, D_bounds}{Finite search intervals for A and D. A must be positive; D nonnegative. D applies only to UMI. Defaults span 1e-12 to 1e12 for A and 0 to 1e12 for D.}
\item{control}{UMI optimizer controls, including maxit.}
\item{object, x}{An empirical fit.}
\item{newdata}{Numeric axis values or a data frame containing the axis column.}
\item{...}{Reserved S3 arguments.}
}
\details{
The cell law (Eq. 2) is I_infinity - C log(1+A/n).
The UMI law (Eq. 3) is I_infinity - C log(1+A/(U+D)).
The batch law (Eq. 4) is I_B1 - C log(1+A(B-1)).
Thus cell and batch have three free coefficients, and UMI has four.
C is constrained to be nonnegative, A positive and D nonnegative; intercepts are not capped. UMI predictions require U+D>0.
At fixed shape parameters, the intercept and C are solved by constrained weighted linear regression. Cell/batch use a 401-point log-A profile with local refinement. UMI uses multiple bounded shape starts and refinement. Boundary diagnostics report sensitivity to configured search limits; fitted asymptotes can be weakly identified even when R squared is high.
UMI/cell use level means, with inverse variance-of-mean weighting when all level variances are available. The variance floor is 5 percent of the median positive variance, bounded below by machine precision. Batch fitting weights level means by replicate counts, equivalent to equal-weight least squares on replicates. Batch-wise centering must precede information-score calculation; this function does not correct scores retrospectively.
R squared is ordinary centered R squared across scoring-level means; predictions are evaluated at mean measured axis values. Constant scores return NA. No clipping is applied.
Version 0.2.0 removes the old empirical d, n_reference and B_bounds arguments. Old saved empirical fits must be refitted; spike fits are unchanged.
}
\value{Coefficients, calibration data, search bounds, boundary and convergence diagnostics, and goodness-of-fit metrics. Use predict() for curves and coef() for parameters.}
\examples{
z <- data.frame(U = c(25, 50, 100, 250, 500, 1000, 2500))
z$I_empirical <- 4 - 0.8 * log1p(500/(z$U + 60))
f <- scscale_empirical_fit(z, "umi")
coef(f)
predict(f, c(100, 1000))
}
