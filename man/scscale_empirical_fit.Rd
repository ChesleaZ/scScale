\name{scscale_empirical_fit}
\alias{scscale_empirical_fit}
\alias{predict.scscale_empirical_fit}
\alias{coef.scscale_empirical_fit}
\alias{print.scscale_empirical_fit}
\title{Fit an Independent Empirical Scaling Law}
\usage{
scscale_empirical_fit(data, axis = c("umi", "cell", "batch"),
  x_col = NULL, mi_col = "I_empirical", level_col = NULL,
  d = NULL, n_reference = NULL, weighting = NULL,
  n_starts = NULL, seed = 1, B_bounds = c(1e-12, 1e12), ...)
\method{predict}{scscale_empirical_fit}(object, newdata, ...)
\method{coef}{scscale_empirical_fit}(object, ...)
\method{print}{scscale_empirical_fit}(x, ...)
}
\arguments{
\item{data}{Observations for one method-target pair, with other experimental axes fixed.}
\item{axis}{The independently fitted design axis.}
\item{x_col, mi_col}{Axis and information columns; the axis defaults to U, n, or B.}
\item{level_col}{Optional planned-level column for scoring only, e.g. rho.}
\item{d}{Fixed representation dimension for the UMI model.}
\item{n_reference}{Fixed cell count for UMI or batch fitting.}
\item{weighting}{UMI/cell: inverse_variance or equal; batch: replicate.}
\item{n_starts}{Default 30 for UMI and 24 for batch.}
\item{seed}{UMI optimizer seed.}
\item{B_bounds}{Positive bounds for the independent cell shape parameter.}
\item{object, x}{A fitted object.}
\item{newdata}{Numeric axis values or a data frame with the original axis column.}
\item{...}{UMI or batch optimizer options, e.g. control; unused by prediction.}
}
\description{Fits UMI, cell or batch information curves without transferring parameters between axes.}
\details{The cell law is I_infinity - C log(1+B/n). The batch law is I_B1 - C_B log(1+A_B(B-1)/n_reference). UMI retains the five-parameter effective recoverability law and smooth signal floor. UMI/cell use level means and inverse mean-variance weights with a floor of 0.05 times the median positive variance, or equal weights when unavailable. Batch uses all replicates. R squared is centered, unweighted, and computed over level means; constant outcomes yield NA. Diagnostics report optimizer and shape-boundary information; high R squared does not establish parameter identifiability.}
\value{An object with coefficients, calibration, scoring, metrics, diagnostics and underlying engine.}
\examples{
z <- data.frame(n = c(100, 200, 500, 1000, 2000))
z$I_empirical <- 3 - 0.7 * log1p(150/z$n)
f <- scscale_empirical_fit(z, "cell")
predict(f, c(300, 1500))
}
