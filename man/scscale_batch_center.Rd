\name{scscale_batch_center}
\alias{scscale_batch_center}
\title{Center a Representation Within Batch}
\usage{scscale_batch_center(x, batch)}
\arguments{\item{x}{Finite numeric features-by-cells matrix. Sparse input is converted to dense.}\item{batch}{One nonmissing batch label per cell, in matrix order.}}
\description{Subtracts within-batch feature means, equivalent to linear-regression residuals for a full categorical batch design. Apply to native representations before subspace extraction. Biological differences between batch means are also removed.}
\value{A dense centered matrix with original dimensions and dimnames.}
