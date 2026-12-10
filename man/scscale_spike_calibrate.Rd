\name{scscale_spike_calibrate}
\alias{scscale_spike_calibrate}
\title{Calibrate Fixed-Reference Spike Strengths Across UMI Depth}
\usage{scscale_spike_calibrate(calibration, level_col = "fraction",
  through_origin = FALSE)}
\arguments{
\item{calibration}{Data frame with component, U, q_X and a depth-group column.}
\item{level_col}{Column identifying the planned thinning rate.}
\item{through_origin}{Use a zero intercept instead of the Figure S1 affine fit.}
}
\description{Averages replicates at each planned depth and fits q = a + b U independently for each fixed component using equally weighted depth means. q must already be computed from projected variance and fixed-reference residual noise.}
\value{Component intercepts, slopes and ordinary centered R squared.}
