\name{scscale_fit}
\alias{scscale_fit}
\title{Fit the MP Bulk and Spectral Spikes}
\usage{
scscale_fit(x,
  input = c("counts", "normalized", "representation", "eigenvalues"),
  n = NULL, p = NULL, target_depth = 1e4,
  count_transform = c("log1p_cpm", "pearson_residual", "log1p"),
  center = TRUE, scale = FALSE, n_features = NULL, min_cells = 10,
  mp_max_iter = 300, mp_grid_n = 20000,
  mp_stop_metric = c("qq_rmse_log", "ks", "neg_log_likelihood", "none"),
  mp_stop_tol = 1e-4, mp_min_iter = 2, mp_gap_z_threshold = 6,
  mp_quiet_z_threshold = 5, mp_quiet_run = 20, mp_background_skip = 25,
  mp_background_window = 500, mp_central_quantiles = c(0.10, 0.70),
  r = NULL, force_spikes = FALSE, fit_umi = FALSE, store_matrix = FALSE)
}
\description{Estimate MP noise variance, identify spectral spikes and calculate BBP recoverability.}
\arguments{
\item{x}{Feature-by-cell numeric matrix, sparse Matrix, or complete eigenvalue vector.}
\item{input}{Input type.}
\item{n, p}{True cell and feature counts; required for eigenvalue input.}
\item{target_depth, count_transform, center, scale, n_features, min_cells}{Count normalization, centering, scaling and feature-selection controls.}
\item{mp_max_iter, mp_grid_n, mp_stop_metric, mp_stop_tol, mp_min_iter,
mp_gap_z_threshold, mp_quiet_z_threshold, mp_quiet_run, mp_background_skip,
mp_background_window, mp_central_quantiles}{MP bulk fitting and spectral-gap controls. Tutorial defaults reproduce the example.}
\item{r, force_spikes}{Optional retained component count and forced-spike flag.}
\item{fit_umi}{Must be FALSE. Calibrate depth separately with \code{scscale_spike_calibrate}.}
\item{store_matrix}{Retain the normalized matrix in the result.}
}
\value{A spectral fit containing \code{bulk}, \code{spikes}, \code{spectrum}, \code{theta_X}, and dimensions.}
\examples{
data(combat_s1)
f <- scscale_fit(combat_s1$spectra[[1]], input = "eigenvalues",
  n = combat_s1$n, p = combat_s1$p, fit_umi = FALSE)
f$bulk$tau2
}
