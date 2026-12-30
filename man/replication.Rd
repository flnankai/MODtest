\name{export_replication}
\alias{export_replication}
\alias{kim_curves}
\title{Export the original programs or plot the archived power curves}
\usage{
export_replication(path)
kim_curves(plot = TRUE)
}
\arguments{
\item{path}{A new directory for a writable copy of the replication files.}
\item{plot}{Draw the three comparison panels.}
}
\description{Copy the original source code and compact reference files to a
new location, or recover the four series for the supplementary power figure.}
\details{The two Kim curves use the archived ordinates. No new trials are
generated. Trial-level logs and the manuscript sources used by historical
verification scripts are in the full paper archive.}
\value{\code{export_replication} invisibly returns the destination path.
\code{kim_curves} returns a data frame with the parameters and rejection
frequencies, invisibly when drawing a plot.}
\examples{
\dontrun{
export_replication("replication-copy")
kim_curves()
}
}
