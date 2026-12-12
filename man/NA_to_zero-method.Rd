\name{NA_to_zero-methods}
\docType{methods}
\alias{NA_to_zero-methods}
\alias{NA_to_zero,infpan-method}
\title{Methods for Function \code{NA_to_zero}}

\description{
 Methods for function \code{NA_to_zero}
}
\section{Methods}{
\describe{

\item{\code{signature(
    object = "infpan",
    verbose = FALSE)}}{
Sets missing values in the cases column equal to 0.
This approach is advisable only in cases where the researcher knows that NA values represent 0 cases.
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