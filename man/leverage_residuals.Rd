\name{leverage_residuals}
\alias{leverage_residuals}
\title{Adjust regression residuals for leverage and retain group intercepts}
\usage{leverage_residuals(x, group, W)}
\arguments{
\item{x}{Numeric responses in columns with observations in rows.}
\item{group}{One group label per observation. Group sizes may differ.}
\item{W}{Numeric matrix or vector of covariates, in the same row order
as \code{x}. Supply only the slope covariates. The function adds a column
of ones within each group.}
}
\description{Fit a multivariate regression with an intercept by QR
decomposition in each group. The adjusted observations retain the
fitted group intercepts and can be passed to the two neighborhood tests.}
\details{
For one group let \eqn{Z=[1,W]} denote the augmented design, and let
\eqn{h_i} be diagonal entry \eqn{i} of its hat matrix. Write \eqn{r}
for the first diagonal entry of \eqn{(Z^\top Z)^{-1}}. Let
\eqn{\widehat{a}} be the intercept estimate and \eqn{e_i} the fitted
residual vector. The function returns rows
\deqn{y_i=\widehat{a}+\sqrt{(1-r)/(1-h_i)}\,e_i.}
On a regular design, shifting the responses in one group by a vector
shifts every adjusted observation in that group by the same vector.
A common shift therefore preserves all pairwise distances. For independent
errors with a common covariance matrix, independent of the design,
each adjusted row has that covariance conditional on the design.
Rows within a group can still be dependent.

The null theory in Section 3 assumes a fixed number of slope covariates.
Within each group the random covariates have population mean zero.
For fixed designs the column means of \code{W} are zero. The common
error mean can be arbitrary. The routine uses the supplied covariates
in their original coordinates and evaluates each intercept at zero.

For \eqn{d} slope covariates each group needs at least \eqn{d+2} rows.
If any augmented design is rank deficient, a leverage reaches one or
\eqn{r} reaches or exceeds one, the function warns and returns zeros
for all groups. Values within 32 machine epsilons of one are treated
as one.
}
\value{A numeric matrix in original row order with the same dimensions
as the matrix of responses.}
\examples{
g <- rep(1:2, c(7, 11))
i <- seq_along(g)
W <- cbind(sin(i) + 0.15, cos(0.7 * i) - 0.07)
x <- cbind(i \%\% 4, cos(i), sin(3 * i))
y <- leverage_residuals(x, g, W)
shifted <- leverage_residuals(x + 5, g, W)
stopifnot(max(abs(shifted - y - 5)) < 1e-10)
mod_test(y, g, B = 99, seed = 13)
ca_mod_test(y, g, seed = 14)
}
\seealso{\code{\link{mod_test}}, \code{\link{ca_mod_test}},
\code{\link{comparison_tests}}}
