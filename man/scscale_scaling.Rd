\name{scscale_scaling}
\alias{scscale_cell_scaling}
\alias{scscale_umi_scaling}
\title{Evaluate Spike-Model Scaling Curves}
\usage{
scscale_cell_scaling(fit, n)
scscale_umi_scaling(fit, sampling_rate = NULL, U = NULL)
}
\description{Predict information along one axis using a calibrated spike model. These functions do not fit the observed information scores.}
\arguments{
\item{fit}{Calibrated spike object, such as \code{combat_s1$scaling$spike_fit}. The tutorial reconstructs its component calibration and target recovery from the bundled inputs.}
\item{n}{Positive cell counts.}
\item{sampling_rate}{Positive fractions of reference RNA depth. Defaults to the calibration rates.}
\item{U}{RNA UMI depths, as an alternative to sampling_rate.}
}
\details{Cell number changes the RNA aspect ratio. UMI changes component strengths through q(U)=a+bU. Reference overlap and target recoverability remain fixed.}
\value{A data frame containing inputs, \code{I_theory}, and \code{I_infinity}.}
\examples{
data(combat_s1)
f <- combat_s1$scaling$spike_fit
scscale_cell_scaling(f, n = c(500, 2000, 4000))
scscale_umi_scaling(f, sampling_rate = c(0.1, 0.5, 1))
}
