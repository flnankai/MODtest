\name{mod_test}
\alias{mod_test}
\title{Pointwise standardized maximum-of-differences test}
\usage{
mod_test(x, group, tau = NULL, xi = 0.5, alpha = 0.05,
         B = 9999L, seed = NULL, details = FALSE)
}
\arguments{
\item{x}{A finite numeric matrix with observations in rows, a numeric vector,
a numeric data frame, or a \code{dist} object. Use \code{as.dist} on a distance matrix.}
\item{group}{One group label per row. Each of at least two groups needs at least two observations.}
\item{tau}{A fixed nonnegative distance threshold. If NULL, use the empirical quantile.}
\item{xi}{Quantile level strictly between zero and one, ignored when \code{tau} is supplied.}
\item{alpha}{Nominal level strictly between zero and one.}
\item{B}{Number of independent Gaussian reference draws.}
\item{seed}{Optional nonnegative integer seed. A supplied seed leaves the calling RNG state unchanged.}
\item{details}{Return the pointwise scores, graph, Gaussian covariance matrix and simulated maxima.}
}
\description{Tests equality of multivariate distributions for independent groups.
All observations contribute as centers. A constant row receives score zero.}
\details{
With \eqn{N=n(n-1)/2} pairs, the empirical radius is the order statistic of rank
\eqn{\lceil N\xi\rceil}. All pairs at the threshold are included.
The numerator is the between-group minus the within-group connection proportion.
For a center in a group of size \eqn{m}, divide by the square root of
\eqn{(1/(n-m)+1/(m-1))(1+1/n)q(1-q)}, where \eqn{q} is its pooled proportion.
The maximum squared score is calibrated from the elementwise product of
the neighborhood correlation and group contrast matrices. The square root
of this covariance can be singular. Draws are generated in batches.
The p-value estimates the Gaussian upper tail by the fraction of simulated
maxima at least as large as the observed value. It can equal zero.
The decision uses at most \eqn{\lfloor B\alpha\rfloor} exceedances.
}
\value{An \code{htest} with statistic, p.value, critical.value, reject, method,
data.name, tau, alpha, B, exceedances and group.sizes. With details, the additional
fields are pointwise, gamma, adjacency, normalized, difference, standard.error
and null.draws.}
\seealso{\code{\link{ca_mod_test}}, \code{\link{leverage_residuals}}}
\examples{
x <- cbind(1:12, sin(1:12))
g <- rep(1:3, c(3, 4, 5))
mod_test(x, g, B = 199L, seed = 31)
mod_test(dist(x), g, tau = 3, B = 199L, seed = 31)
}
