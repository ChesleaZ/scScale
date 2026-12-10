\name{scscale_effective_fit}
\alias{scscale_effective_fit}
\alias{scscale_effective_cell_calibrate}
\alias{scscale_effective_cell_calibrate_B}
\alias{scscale_effective_mi}
\alias{scscale_effective_recoverability}
\alias{scscale_effective_signal}
\alias{predict.scscale_effective_fit}
\alias{print.scscale_effective_fit}
\title{Fit a UMI-Anchored Effective Scaling Model}
\description{
Legacy UMI engine and deprecated sequential calibration helpers. For new analyses use \code{scscale_empirical_fit()} with independent axes. The sequential helpers are retained only for compatibility.

Fits the five-parameter effective model
\eqn{(I_\infty,C,\theta_Y,a,b)} to empirical UMI-scaling mutual information.
The nonlinear optimizer varies only \eqn{(\theta_Y,a,b)}. At every objective
evaluation, \eqn{(I_\infty,C)} are solved by constrained weighted least
squares. An optional sixth parameter calibrates cell-number scaling without
changing the five UMI-fit coefficients. The held-out representation workflow
estimates \eqn{B_{ref}} directly; the same-sample calibration estimates
\eqn{\gamma}.
}
\usage{
scscale_effective_fit(
  data,
  d = NULL,
  n_reference = NULL,
  U_reference = NULL,
  U_col = "U",
  mi_col = "I_empirical",
  weighting = c("inverse_variance", "equal"),
  start = NULL,
  n_starts = 1L,
  seed = 1,
  I_infinity_max_factor = 2,
  control = list(maxit = 5000)
)

scscale_effective_recoverability(q, n, d)

scscale_effective_signal(q_linear, n, d)

scscale_effective_cell_calibrate(
  object,
  data,
  n_col = "n",
  U_col = "U",
  mi_col = "I_empirical",
  weighting = c("equal", "inverse_variance"),
  gamma_bounds = c(0, 1e4)
)

scscale_effective_cell_calibrate_B(
  object,
  data,
  n_col = "n",
  U_col = "U",
  mi_col = "I_empirical",
  weighting = c("equal", "inverse_variance"),
  B_bounds = c(1e-12, 1e12)
)

scscale_effective_mi(
  n, U, d, I_infinity, C, theta_Y, a, b
)

\method{predict}{scscale_effective_fit}(
  object,
  newdata = NULL,
  n = NULL,
  U = NULL,
  type = c("response", "all"),
  ...
)

\method{print}{scscale_effective_fit}(x, ...)
}
\arguments{
  \item{data}{A data frame containing UMI levels and empirical MI observations.
  For cell calibration, it contains cell-number and empirical MI observations.
  Replicate rows at the same level are summarized automatically.}
  \item{d}{Fixed representation dimension. Inferred when \code{data} is an
  \code{scscale_representation_mi_grid}.}
  \item{n_reference}{Cell number used for the UMI calibration experiment.
  Inferred from a representation MI grid.}
  \item{U_reference}{Reference depth used for cell-number prediction. Defaults
  to the largest observed UMI level.}
  \item{U_col,mi_col}{Names of the UMI and empirical MI columns.}
  \item{weighting}{Use inverse variance of replicate means when available, or
  equal weights.}
  \item{n_col}{Name of the cell-number column.}
  \item{gamma_bounds}{Two nonnegative values bounding the one-dimensional
  optimization of \eqn{\gamma}.}
  \item{B_bounds}{Two positive values bounding the one-dimensional
  optimization of \eqn{B_{ref}}.}
  \item{start}{Optional list containing starting values for
  \code{theta_Y}, \code{a}, and \code{b}.}
  \item{n_starts}{Number of nonlinear optimization starts. One is the default.}
  \item{seed}{Random seed used only when \code{n_starts > 1}.}
  \item{I_infinity_max_factor}{Upper bound for \eqn{I_\infty}, expressed as
  a multiple of the maximum empirical MI. The default is 2; use \code{Inf}
  to disable the upper bound. A fit reaching the bound is marked as not
  identified and emits a warning.}
  \item{control}{Control list passed to \code{optim}.}
  \item{q}{Linear effective signal strengths before applying the smooth floor.}
  \item{q_linear}{Linear effective signal strengths.}
  \item{n}{Positive cell numbers. For prediction, values are crossed with
  \code{U}.}
  \item{U}{Nonnegative median UMI counts per cell.}
  \item{I_infinity,C,theta_Y,a,b}{Effective-model parameters.}
  \item{object,x}{A fitted \code{scscale_effective_fit} object.}
  \item{newdata}{Optional data frame containing paired \code{n} and \code{U}
  columns.}
  \item{type}{Return fitted MI values or all intermediate quantities.}
  \item{...}{Unused.}
}
\details{
The linear signal, smoothly floored signal, and recoverability are
\deqn{q_{lin}(U)=a+bU, \qquad q_0(n)=\sqrt{d/n},}
\deqn{
q(n,U)=q_0(n)+q_0(n)\log\left[1+\exp\left(
\frac{q_{lin}(U)-q_0(n)}{q_0(n)}\right)\right],
}
\deqn{
\theta_X(n,U)=\frac{q(n,U)^2-d/n}{q(n,U)[q(n,U)+1]}.
}
The shifted softplus is monotone, stays strictly above \eqn{\sqrt{d/n}}, and
approaches the linear signal for strong signals. Its width is fixed by the
same RMT scale, so it introduces no additional fitted parameter or phase
transition.
The fitted mutual information is
\deqn{
I(n,U)=I_\infty-C\log\left[
\frac{1-\theta_X(n,U)\theta_Y}{1-\theta_Y}
\right].
}
Only UMI-scaling observations at \code{n_reference} enter the initial fit.
For an \code{scscale_representation_mi_grid}, rows marked \code{"umi"} or
\code{"both"} are selected automatically. Cell calibration similarly selects
rows marked \code{"cell"} or \code{"both"}.
\code{scscale_effective_cell_calibrate()} holds those five parameters fixed and
estimates only \eqn{\gamma} from cell-number observations, using
\deqn{
A_n(n,U)=\frac{\theta_Y d}
{q(n,U)\{q(n,U)+1\}\{1-\theta_Yq(n,U)/(q(n,U)+1)\}},
}
and replacing \eqn{A_n(n,U)} by \eqn{\gamma A_n(n,U)} in the cell-number
law. With \eqn{I_0} denoting the empirical MI at the observed reference point
\eqn{(n_0,U_0)}, the prediction is
\deqn{
I_\gamma(n,U)=I_0+C
\log\left\{\frac{1+\gamma A_n(n,U)/n_0}{1+\gamma A_n(n,U)/n}\right\}.
}
The five UMI-fit parameters are held fixed and only \eqn{\gamma} is estimated.
The empirical anchor is observed rather than fitted, so it adds no free
parameter. No BBP indicator or additional gate is applied to the cell-number
correction.

For held-out representation MI, \code{scscale_effective_cell_calibrate_B()}
uses the largest disjoint training set as \eqn{n_0}, preserves the original
UMI experiment cell count in \code{umi_n_reference}, and estimates only
\eqn{B_{ref}}. Let \eqn{q_r=q(U)/q(U_0)} and
\eqn{h=(1-\theta_Y)q(U_0)}. The depth-dependent cell scale and prediction are
\deqn{
B(U)=B_{ref}\frac{1+h}{q_r(1+hq_r)},
}
\deqn{
I_B(n,U)=I_0(U)+C\left\{\log[1+B(U)/n_0]-\log[1+B(U)/n]\right\}.
}
The five UMI coefficients remain fixed, and the empirical held-out value at
\eqn{n_0} supplies the anchor offset. Inverse-variance weighting is recommended
when replicate measurements are available.
}
\value{
\code{scscale_effective_fit()} returns an object containing coefficients,
the summarized calibration data, fit metrics, and optimization diagnostics.
\code{scscale_effective_cell_calibrate()} returns the same object with
\code{gamma}, the empirical and theoretical values in \code{cell_anchor},
cell calibration data, and cell fit metrics added.
\code{scscale_effective_cell_calibrate_B()} returns the same object with
\code{B_reference}, held-out split metadata when available, the empirical
cell anchor, and cell fit metrics added.
\code{predict()} returns fitted MI values or a data frame containing
\code{n}, \code{U}, and \code{I_fitted}, together with either the
\code{B_U} held-out calibration quantities or the same-sample calibration
quantities.
}
\examples{
U <- c(100, 200, 400, 800, 1600, 3200)
truth <- scscale_effective_mi(
  n = 2000, U = U, d = 10,
  I_infinity = 1.5, C = 0.7, theta_Y = 0.6,
  a = 0.1, b = 0.001
)
fit <- scscale_effective_fit(
  data.frame(U = U, I_empirical = truth),
  d = 10,
  n_reference = 2000
)
predict(fit, n = c(500, 1000, 2000), U = max(U))
}
