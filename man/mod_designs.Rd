\name{mod_designs}
\alias{mod_designs}
\alias{mod_sample}
\alias{mod_simulate}
\title{Generate and run the two- and six-sample designs}
\description{
Construct a grid of direct or regression comparisons, generate one sample,
or estimate rejection frequencies by independent replications. All selected
tests use the same observations within each replication.
}
\usage{
mod_designs(setting = c("all", "I", "II", "Kim", "S.10", "S.9"))

mod_sample(K, n, p, case = 0L, setting = "I", parameter = NULL,
           seed = NULL)

mod_simulate(designs, reps = 1L, B = 9999L, alpha = 0.05,
             seed = 1L,
             methods = c("MOD", "CA-MOD", "CA-MOD_Gumbel"),
             keep = FALSE)
}
\arguments{
\item{setting}{For the grid, \code{"I"} gives 215 direct comparisons,
\code{"II"} gives 64 regression comparisons and \code{"all"} combines these.
\code{"Kim"} gives the 15 plotted locations for the neighborhood tests in
the comparison with Kim (2021) in Figure S.2. \code{"S.10"} gives the four
extended two-group regression null designs in Table S.10. The legacy
argument \code{"S.9"} returns the same grid. For the cutoff comparison
in Table S.9, select rows with \code{case == 0} from \code{mod_designs("II")}.
For one sample use \code{"I"} or \code{"II"}.}
\item{K}{Number of groups, 2 or 6.}
\item{n}{Total sample size. For two groups, use a multiple of three, with
group sizes \eqn{n/3} and \eqn{2n/3}. For six groups, use a multiple of six
with equal group sizes. Each group needs at least two observations in
Setting I and at least four in Setting II.}
\item{p}{Positive integer dimension.}
\item{case}{An integer from 0 through 4. The cases are the Gaussian null,
a mean shift, a covariance shift, standardized multivariate Student errors,
and contamination. Case 4 requires Setting I with two groups.}
\item{parameter}{Signal numerator for Cases 1 and 2, degrees of freedom
greater than two for Case 3, or contamination probability for Case 4.
Use zero for Case 0. A value of \code{NULL} selects the defaults below.}
\item{seed}{Nonnegative integer seed. In \code{mod_sample}, \code{NULL}
uses the current random stream. A supplied seed preserves the caller's
random-number state.}
\item{designs}{A nonempty data frame from \code{mod_designs}, or a subset
of rows. Columns \code{setting}, \code{K}, \code{n}, \code{p}, \code{case},
\code{parameter}, and \code{xi} specify each design. The pooled distance
quantile level \code{xi} must lie strictly between zero and one.}
\item{reps}{Positive integer replication count for each row. The default
is a short run. Use \code{NULL} to take counts from the \code{reps} column,
which defaults to 1,000 in the main grids and 5,000 in \code{"S.10"}.}
\item{B}{Positive integer number of reference draws for MOD.}
\item{alpha}{Nominal significance level strictly between zero and one.}
\item{methods}{Distinct test names. The defaults select MOD, finite-sample
CA-MOD, and CA-MOD with a Gumbel cutoff. The additional choices are
\code{"EC"}, \code{"GEC"}, \code{"WEC"}, \code{"MMCM"} and \code{"GLP"}.
Use \code{"all"} for all applicable choices in each row. The edge-count
tests require two groups. MMCM requires an even sample size.}
\item{keep}{If true, return a trial record as well as the rejection frequencies.}
}
\details{
The first group for \eqn{K=2}, or the first three groups for \eqn{K=6},
have independent standard normal coordinates. Under the null all groups
have that law. For the other groups, let \eqn{a} denote \code{parameter}.
Case 1 adds \eqn{a/\sqrt{p}} to every coordinate. Case 2 adds a common
normal component with variance \eqn{a/\sqrt{p}} to the coordinates of
each observation, independently across observations. Case 3 multiplies
each normal vector by \eqn{\sqrt{(a-2)/U}}, where \eqn{U} is an independent
chi-squared variable with \eqn{a} degrees of freedom. Case 4 replaces an
observation with probability \eqn{a} by a normal vector with mean 20 in
each coordinate and covariance three times the identity.

For two groups the defaults in Cases 1 to 3 are 2, 0.8 and 45. The
contamination probability is 0.05. For six groups the defaults are 2.6, 1
and 30 in Setting I, and 1.8, 0.75 and 30 in Setting II. In Setting II
the observations are constructed by adding two independent standard
normal regressors with unit slopes to the specified error vectors.
The true intercept is zero under the null and differs across groups
in the mean shift design. Every fit estimates a separate group
intercept. All methods use the same observations returned by
\code{\link{leverage_residuals}}, which retains the fitted intercept
after leverage adjustment.

The main direct designs use the median and both quartiles. Low-dimensional
null, contamination, Kim and regression designs use the median.
The Kim grid varies the effect in the six-group setting. Its three null
points (zero mean shift, zero covariance shift and infinite degrees of
freedom) share the same sample and calibration. The grid generates
neighborhood-test curves. It does not re-estimate the two historical kernel
curves.

The simulation seed index uses design values and the replication number.
Selecting a subset, changing the order of rows or adding a method preserves
the data stream. Changing \code{xi} reuses the same sample. The first 1,000
replications of each extended regression design match the corresponding
main design when seeds and test settings agree. R and the archived Python
drivers use different random-number generators. Estimates vary by run
and by implementation.
}
\value{
\code{mod_designs} returns a data frame, one row per setting.
\code{mod_sample} returns a list with the tested matrix \code{x}, integer
labels \code{group}, responses \code{y}, regressor matrix \code{W}
(\code{NULL} in Setting I) and \code{errors}.
\code{mod_simulate} returns a data frame of design rows and rejection
frequencies. Columns have their test names, including hyphens.
With \code{keep = TRUE} it returns a list containing \code{rates} and
\code{trials}. Trial records include the sample seed, threshold, squared
maxima, contrast count, replication number and test decisions. An
unrequested statistic or inapplicable comparison is recorded as \code{NA}.
}
\examples{
extended <- mod_designs("S.10")
extended[, c("K", "n", "p", "reps")]
d <- mod_designs("II")[1:2, ]
d$n <- 90L
d$p <- 3L
z <- mod_sample(2, 90, 3, case = 1, setting = "II", seed = 7)
table(z$group)
mod_simulate(d, reps = 2, B = 39, seed = 11)
\dontrun{
# Reproduce a full R design grid. Large runs can take considerable time.
rates <- mod_simulate(mod_designs("II"), reps = NULL, methods = "all")
curves <- mod_simulate(mod_designs("Kim"), reps = NULL)
}
}
\seealso{\code{\link{mod_test}}, \code{\link{ca_mod_test}},
\code{\link{leverage_residuals}}, \code{\link{comparison_tests}}}
