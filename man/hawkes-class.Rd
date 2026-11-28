\encoding{UTF-8}
\name{hawkes-class}
\docType{class}
\alias{hawkes-class}
\alias{summary,hawkes-method}
\alias{print,hawkes-method}
\alias{show,hawkes-method}
\alias{plot,hawkes-method}

\title{Class \code{"hawkes"}}
\description{
The class \code{"hawkes"} contains the results of the hawkes_growth() function. 
Use \code{summary(hawkes)} for results summary.
}

\section{Objects from the Class}{
Objects can be created by the function \code{hawkes_growth}.
}

\section{Slots}{
  \describe{
  \item{\code{t}:}{Object of class \code{numeric} Input time points data}
  \item{\code{y}:}{Object of class \code{numeric} Input infections data}
  \item{\code{mu}:}{Object of class \code{numeric} Estimated \eqn{\mu} parameter (background rate)}
  \item{\code{alpha}:}{Object of class \code{numeric} Estimated \eqn{\alpha} parameter (excitation parameter)}
  \item{\code{beta}:}{Object of class \code{numeric} Estimated \eqn{\beta} parameter (decay)}
  \item{\code{br}:}{Object of class \code{numeric} Estimated branching ratio (\eqn{\alpha}/\eqn{\beta})}
  \item{\code{y_pred}:}{Object of class \code{numeric} Predicted values of y}
  \item{\code{fit_metrics}:}{Object of class \code{list} Fit metrics for model, output from built-in function \code{fit_metrics}}
  \item{\code{config}:}{Object of class \code{list} Model fit configurations}
  }
}

\section{Methods}{
  \describe{
    \item{summary}{\code{signature(object = "hawkes")}: Prints a summary of \code{hawkes} objects}
    \item{print}{\code{signature(x = "hawkes")}: Prints an \code{hawkes} object; use \code{summary(hawkes)} for results }
    \item{plot}{\code{signature(x = "hawkes")}: Plots the results of the Hawkes model (observed, predicted) }
	 }
}

\author{
Thomas Wieland
}

\references{
Hardiman SJ, Bouchaud J (2014) 
Branching-ratio approximation for the self-exciting Hawkes process.
\emph{Physical Review E} 90, 062807. \doi{https://doi.org/10.1103/PhysRevE.90.062807}

Hawkes AG (1971)
Spectra of some self-exciting and mutually exciting point processes.
\emph{Biometrika} 58(1), 83-90. \doi{https://doi.org/10.2307/2334319}

Rizoiu MA, Mishra S, Kong Q, Carman M, Xie L. (2018) 
SIR-Hawkes: Linking Epidemic Models and Hawkes
Processes to Model Diffusions in Finite Populations. In: \emph{Proceedings of the 2018 World Wide Web Conference. 
WWW'18}. Republic and Canton of Geneva, CHE: International World Wide Web Conferences
Steering Committee, p. 419-428. \doi{https://doi.org/10.1145/3178876.3186108}

Unwin HJT, Routledge I, Flaxman S, Rizoiu M-A, Lai S, Cohen J, Weiss DJ, Mishra S, Bhatt S (2021) 
Using Hawkes Processes to model imported and local malaria cases in near-elimination settings. 
\emph{PLoS Computational Biology} 17(4), e1008830. \doi{https://doi.org/10.1371/journal.pcbi.1008830}
}

\examples{
showClass("hawkes")
}

\keyword{classes}