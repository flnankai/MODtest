\name{ca_mod_test}
\alias{ca_mod_test}
\title{Covariance-Adjusted Maximum-of-Differences Test}
\description{
Tests whether two or more independent samples have the same multivariate
distribution. The statistic is the maximum squared score after a linear
adjustment of the pointwise standardized neighborhood differences.
}
\usage{
ca_mod_test(x, group, tau = NULL, xi = 0.5, alpha = 0.05,
            calibration = c("finite", "gumbel"), ties = NULL,
            seed = NULL, details = FALSE)
}
\arguments{
  \item{x}{A numeric matrix or data frame with observations in rows, a vector of univariate observations, or a \code{dist}
  object in the same observation order. Matrix input uses Euclidean distances.}
  \item{group}{A vector of group labels. Each of the two or more groups must
  contain at least two observations. Group sizes may differ.}
  \item{tau}{A nonnegative fixed radius, or \code{NULL} to estimate the
  radius from all unordered pairs of observations.}
  \item{xi}{Quantile level in the open unit interval. For \code{tau = NULL},
  the empirical quantile is the smallest distance with cumulative
  proportion at least \code{xi}.}
  \item{alpha}{Significance level in the open unit interval.}
  \item{calibration}{Use \code{"finite"} for the independent squared normal
  reference distribution or \code{"gumbel"} for the limiting law.}
  \item{ties}{Optional vector of independent standard normal tie breakers,
  one per input row. The default draws a fresh vector. Pass the same
  values in the corresponding row order to reproduce a calculation.}
  \item{seed}{Optional seed for generating tie breakers. It has no effect
  if \code{ties} is supplied.}
  \item{details}{Logical. Return individual scores and the row ordering.}
}
\details{
The procedure sorts observations by degree, average squared distance
and tie breaker. It forms blocks of \eqn{\lceil K\log n\rceil} consecutive
observations and partitions each block into nonempty cells by group.
The last block may be shorter. Each cell contributes a mean and orthonormal
Helmert contrasts. Two aggregate scores replace the first two mean scores.
Their variances are calculated analytically for fixed group sizes.
If the largest eigenvalue of the centered adjacency matrix is repeated,
the leading direction is the normalized projection of the vector of average
squared distances onto the leading eigenspace. If this vanishes, the same
projection is applied to the tie breakers. A zero-variance aggregate is set
to zero.

Let \eqn{m} be the number of contrasts. For a statistic \eqn{t \ge 0},
the finite-sample reference distribution function is
\deqn{[2\Phi(\sqrt{t})-1]^{\max(m,1)}.}
This is an approximation. The Gumbel reference distribution function is
\deqn{\exp\{-\pi^{-1/2}\exp[-(t-2\log n+\log\log n)/2]\}.}
The test rejects for a statistic strictly above the selected critical value.
The symmetric eigendecomposition uses quadratic storage and up to cubic
time in the number of observations.
}
\value{
An object of class \code{"htest"}. Its \code{statistic} is the largest
squared score. The selected calibration determines the reported
\code{p.value}, the cutoff in \code{critical.value} and the decision
in \code{reject}. The object records the radius, level, group sizes,
number of cells and number of contrasts.

With \code{details = TRUE}, the vector \code{scores} gives the final
scores. The result also includes the two aggregate scores, the original
cell scores and their divisors. The vector \code{order} gives the input
indices in cell order. The first entry of each cell is a mean. Subsequent entries in each cell are Helmert contrasts.
The pointwise scores, leading vector, tie breakers and graph matrices
are returned in the original observation order.
}
\seealso{\code{\link{mod_test}}}
\examples{
x <- cbind(c(1, 4, 2, 7, 9, 2, 3, 8), c(5, 8, 1, 2, 3, 4, 6, 7))
g <- c(1, 2, 1, 2, 2, 1, 2, 2)
fit <- ca_mod_test(x, g, seed = 104, details = TRUE)
fit
ca_mod_test(stats::dist(x), g, ties = fit$ties, calibration = "gumbel")
}
