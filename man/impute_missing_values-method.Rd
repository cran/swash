\name{impute_missing_values-methods}
\docType{methods}
\alias{impute_missing_values-methods}
\alias{impute_missing_values,infpan-method}
\title{Methods for Function \code{impute_missing_values}}

\description{
 Methods for function \code{impute_missing_values}
}
\section{Methods}{
\describe{

\item{\code{signature(
    object = "infpan",
    verbose = FALSE)}}{
Imputes missing values within the panel data.
The method uses the function \code{na.approx()} from the \code{zoo} package (see the corresponding documentation).
}
}}

\note{
  See the \href{https://geowieland.github.io/swash_official/data-manipulation.html}{Data manipulation page} in the
  \href{https://geowieland.github.io/swash_official/}{\code{swash} methodological handbook} for details.
}

\author{
Thomas Wieland
}

\keyword{methods}