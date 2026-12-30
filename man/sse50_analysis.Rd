\name{sse50_analysis}
\alias{sse50_analysis}
\title{Weekday comparisons for returns and leverage-adjusted residuals}
\description{
Apply MOD and CA-MOD to weekday groups using a distance archive or a
matrix of daily returns. Compute the empirical median separately in the
two analyses and optionally plot the absolute differences in proportions.
}
\usage{
sse50_analysis(
  path = system.file("extdata", "distances.npz",
                     package = "MODtest"),
  returns = NULL, market = NULL, dates = NULL, B = 9999L,
  alpha = 0.05, seed = 2026122901L, plot = FALSE
)
}
\arguments{
\item{path}{Local path to the study's NumPy archive. The default uses the
installed file containing pairwise distances for the 243 trading days
in 2020. Omit this argument when supplying a return panel.}
\item{returns}{Optional numeric matrix or data frame of daily returns
with one row per trading day and one column per stock. Supply together
with \code{market} and \code{dates}. Each missing entry coded \code{NA}
is set to zero before regression.}
\item{market}{Numeric vector of finite market returns in the same row order.}
\item{dates}{Distinct dates, as a \code{Date} vector or ISO dates
(YYYY-MM-DD), in the same row order. Use weekdays only, with at least
two days for each weekday.}
\item{B}{Number of Gaussian draws for each MOD test. The paper uses
\code{5000000L}. The default is smaller for interactive use.}
\item{alpha}{Significance level strictly between zero and one.}
\item{seed}{Integer seed for MOD on raw returns. The adjusted analysis
uses the next integer. CA-MOD uses a separate fixed seed for tie breaking.}
\item{plot}{If true, draw two grayscale weekday boxplots on the current
graphics device. Open diamonds indicate days with a missing return
filled by zero.}
}
\details{
The study uses the 50 constituents of the SSE 50 as of December 31, 2019.
For each stock, the weekday regressions use the CSI 300 return as the
sole regressor, without an intercept. Each fitted residual vector is
divided by the square root of one minus its leverage. The archived
distances already incorporate the four zero replacements and retain
all trading days. Individual return series are unnecessary for this input.

The alternative input fits the same model to the supplied panel, sorted
by date. It can have a different number of stocks and trading days.
The market regressor in each group must have full rank and leave all
leverages strictly below one. Both tests use the same distances within
each analysis. CA-MOD uses its finite-sample reference. The MOD reference
uses an R random stream, so the Gaussian estimates can differ from
those of the archived Python analysis.
}
\value{
A list containing the two-row results table \code{summary}, daily
neighborhood counts and scores in \code{days}, and two lists of test
objects named \code{raw} and \code{adjusted}. The weekday codes are 1 for
Monday through 5 for Friday. The indicator \code{filled} identifies rows
with a zero replacement in the original panel. The column \code{leverage}
is populated for adjusted observations.
}
\examples{
days <- as.Date("2024-01-01") + rep(0:4, 3) + rep(7 * (0:2), each = 5)
x <- matrix(sin(1:45), 15, 3)
x[1, 2] <- NA
fit <- sse50_analysis(returns = x, market = cos(1:15), dates = days,
                      B = 39, seed = 17)
fit$summary
}
\seealso{\code{\link{mod_test}}, \code{\link{ca_mod_test}},
\code{\link{leverage_residuals}}}
