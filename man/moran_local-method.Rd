\name{moran_local-methods}
\docType{methods}
\alias{moran_local-methods}
\alias{moran_local,nbmatrix-method}
\title{Methods for Function \code{moran_local}}

\description{
 Methods for function \code{moran_local}
}

\section{Methods}{
\describe{

\item{\code{signature(
    object = "nbmatrix",
    alternative = "greater",
    nsim = 999,
    verbose = FALSE)}}{
Calculates the Local Moran's I statistic for the neighborhood matrix
for a specified data column to be analyzed.
The parameters \code{alternative} and \code{nsim} are passed to \code{sfdep::local_moran}}, 
which is internally used for the calculation.
}
}

\note{
  See the \href{https://geowieland.github.io/swash_official/autocorrelation-cluster-local.html}{Local statistics for spatial autocorrelation and clusters page} in the
  \href{https://geowieland.github.io/swash_official/}{\code{swash} methodological handbook} for details.
}

\author{
Thomas Wieland
}

\keyword{methods}