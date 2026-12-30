\name{comparison_tests}
\alias{comparison_tests}
\title{Edge-count, matching and spectral comparisons}
\description{
Computes the comparison tests on the pooled observations or on a common
matrix of fitted residuals supplied by the caller. Each test uses its
independent-sample reference distribution.
}
\usage{
comparison_tests(x, group, methods = NULL, mst = 15L,
                 starts = 20L, seed = NULL)
}
\arguments{
  \item{x}{A finite numeric matrix with observations in rows, a numeric
    vector for univariate data, or a distance object of class \code{"dist"}
    for the graph and matching methods.}
  \item{group}{One label per observation. Each group must contain at least
    two observations. Unequal group sizes are allowed.}
  \item{methods}{Distinct names from \code{"EC"}, \code{"GEC"},
    \code{"WEC"}, \code{"MMCM"} and \code{"GLP"}. The default selects
    all methods applicable to the supplied data in this order.}
  \item{mst}{Positive integer number of successive minimum spanning trees
    for the edge-count methods.}
  \item{starts}{Positive integer number of valid Hartigan--Wong
    initializations per GLP order.}
  \item{seed}{Optional nonnegative integer for GLP rank ties and clustering.
    A supplied seed leaves the caller's random-number state unchanged.}
}
\details{
EC, GEC and WEC compare two groups. Each Kruskal pass excludes edges already
selected. A disconnected remainder gives a minimum spanning forest.
Distance ties follow upper-triangle column order. The null moments count
pairs of edges sharing zero or one endpoint under fixed group sizes.
EC uses the lower normal tail of the between-group count. GEC uses the
chi-squared reference for the joint within-group counts. WEC uses the
upper normal tail of the within-group counts weighted by the opposite
group sizes. For a small data set, reduce \code{mst} to avoid a complete
graph. A constant contrast has p-value one. Quadratic forms use the
positive eigenspace and the corresponding rank as degrees of freedom.

MMCM requires an even total number of observations. An alternating-tree
algorithm contracts odd cycles to minimize total matched distance. It
checks dual feasibility, tight matched edges and the crossing counts of
positively priced odd sets. Costs are rounded after multiplication by
\eqn{10^{11}}. When the positive maximum distance is below \eqn{10^{-3}}
or at least \eqn{2^{46}/10^{11}}, distances are divided by that maximum
before rounding. Ties can yield multiple optimal matchings. The test uses
the Mahalanobis distance of the between-group counts, with
\eqn{K(K-1)/2} degrees of freedom for full rank.

GLP requires the original coordinates and at least five observations.
For orders one through four, it computes orthogonal polynomial rank
scores, breaking ties randomly. It normalizes each nonzero score row
and uses a quadratic kernel with offset 0.5. After removing the leading
degree direction, it retains the next \eqn{K-1} directions by absolute
eigenvalue. The first clustering start uses the group centers when valid.
Subsequent starts sample rows without replacement. For each order, the
clustering with the smallest within-cluster sum of squares supplies a
Pearson test of the group-by-cluster table. If the first-order p-value
is below 0.05, even orders use coordinates centered at group medians.
Fisher's combination uses eight degrees of freedom.
}
\value{
A named numeric vector of p-values in the selected order.
}
\examples{
i <- 1:12
x <- cbind(sin(i), cos(2 * i), i / 12)
group <- rep(c("a", "b"), c(5, 7))
comparison_tests(x, group, mst = 1, starts = 3, seed = 13)
comparison_tests(dist(x), rep(1:3, 4), methods = "MMCM")
}
