\name{growth_initial_generalized-methods}
\docType{methods}
\alias{growth_initial_generalized-methods}
\alias{growth_initial_generalized,infpan-method}
\title{Methods for Function \code{growth_initial_generalized}}
\description{
 Methods for function \code{growth_initial_generalized}
}
\section{Methods}{
\describe{

\item{\code{signature(object = "infpan", time_units = 10, nls = TRUE, nls_start = list(a = 1, b = 1), add_constant = 1, verbose = FALSE)}}{
Estimation of \eqn{N} generalized growth models for the initial phase of an epidemic spread for \eqn{N} regions. 
Control OLS/NLS estimation with arguments \code{nls}, \code{nls_start}, and \code{add_constant} (see \code{\link{generalized_growth}}).
}
}}

\author{
Thomas Wieland
}

\keyword{methods}