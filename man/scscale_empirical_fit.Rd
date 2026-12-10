\name{scscale_empirical_fit}
\alias{scscale_empirical_fit}
\alias{predict.scscale_empirical_fit}
\alias{coef.scscale_empirical_fit}
\alias{print.scscale_empirical_fit}
\title{Fit an Independent UMI or Cell-Number Law}
\usage{
scscale_empirical_fit(data, axis = c("umi", "cell"),
  x_col = NULL, mi_col = "I_empirical", level_col = NULL,
  d = NULL, n_reference = NULL, weighting = NULL,
  n_starts = NULL, seed = 1, B_bounds = c(1e-12, 1e12), ...)
\method{predict}{scscale_empirical_fit}(object, newdata, ...)
\method{coef}{scscale_empirical_fit}(object, ...)
\method{print}{scscale_empirical_fit}(x, ...)
}
\description{Fit each axis independently to observed information scores. No coefficients are transferred between axes.}
\arguments{
\item{data}{Observations for one method-target pair, with other design variables fixed.}
\item{axis}{UMI depth or cell number.}
\item{x_col, mi_col}{Axis and information columns. The axis defaults to U or n.}
\item{level_col}{Optional grouping for goodness-of-fit scoring, such as planned thinning rate. It does not change fitting groups.}
\item{d, n_reference}{Fixed feature dimension and cell count for the UMI model.}
\item{weighting}{inverse_variance (default) or equal. Missing level variances cause equal-weight fitting.}
\item{n_starts, seed}{UMI optimizer starts (default 30) and seed.}
\item{B_bounds}{Positive bounds for the cell-law shape parameter.}
\item{object, x}{A fitted empirical model.}
\item{newdata}{Numeric axis values or a data frame containing the fitted axis column.}
\item{...}{UMI optimizer controls, such as control = list(maxit = 10000).}
}
\details{The cell law is I_infinity - C log(1+B/n). The UMI law uses effective recoverability with a smooth signal floor. Fits use level means. Diagnostics retain parameter-boundary information; accurate curves can have weakly identified coefficients. R squared is centered and calculated across level means.}
\value{Coefficients, calibration observations, diagnostics and metrics. Use \code{predict()} for a curve and \code{coef()} for parameters.}
\examples{
z <- data.frame(n = c(250, 500, 1000, 2000, 4000))
z$I_empirical <- 3 - 0.7 * log1p(150/z$n)
f <- scscale_empirical_fit(z, "cell")
predict(f, c(500, 1500))
}
