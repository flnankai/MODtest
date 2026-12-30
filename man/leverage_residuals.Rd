\name{leverage_residuals}
\alias{leverage_residuals}
\title{Fit a common least squares coefficient matrix within each group}
\usage{leverage_residuals(x, group, W)}
\arguments{
\item{x}{Numeric responses in columns with observations in rows.}
\item{group}{Group labels in row order.}
\item{W}{Numeric design matrix or vector. No intercept is added.}
}
\description{Use a separate QR decomposition in each group to return least squares
residuals divided rowwise by \eqn{\sqrt{1-h_{ii}}}, where \eqn{h_{ii}} is the leverage.}
\details{The residual null theory assumes centered random design rows independent
of the errors and a fixed number of covariates. It excludes a deterministic
intercept. Rank deficiency or unit leverage results in an all-zero array and a
warning, following the convention of Section 3.}
\value{A numeric matrix in original row order with the same dimensions as \code{x}.}
\examples{
i <- seq_len(20)
e <- leverage_residuals(cbind(sin(i), cos(i)), rep(1:2, each = 10),
                        cbind(i, i^2))
dim(e)
}
