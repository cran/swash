\encoding{UTF-8}
\name{gengrowth-class}
\docType{class}
\alias{gengrowth-class}
\alias{summary,gengrowth-method}
\alias{print,gengrowth-method}
\alias{show,gengrowth-method}

\title{Class \code{"gengrowth"}}
\description{
The class \code{"gengrowth"} contains the results of the generalized_growth() function. 
Use \code{summary(gengrowth)} for results summary.
}

\section{Objects from the Class}{
Objects can be created by the function \code{generalized_growth}.
}

\section{Slots}{
  \describe{
  \item{\code{GrowthModel_OLS}:}{Object of class \code{list} Results of the OLS fit (predicted, parameters)}
  \item{\code{GrowthModel_NLS}:}{Object of class \code{list} Results of the NLS fit (predicted, parameters)}
  \item{\code{t}:}{Object of class \code{numeric} Input time points data}
  \item{\code{y}:}{Object of class \code{numeric} Input infections data}
  \item{\code{y_cum}:}{Object of class \code{numeric} Cumulative infections data}
  \item{\code{config}:}{Object of class \code{list} Model fit configurations}
  }
}

\section{Methods}{
  \describe{
    \item{summary}{\code{signature(object = "gengrowth")}: Prints a summary of \code{gengrowth} objects}
    \item{plot}{\code{signature(x = "gengrowth")}: Plots the results of the generalized growth model (observed, predicted) }
    \item{print}{\code{signature(x = "gengrowth")}: Prints an \code{gengrowth} object; use \code{summary(gengrowth)} for results }
	 }
}

\author{
Thomas Wieland
}

\references{
Chowell G, Viboud C, Hyman JM, Simonsen L (2015) 
The Western Africa ebola virus disease epidemic exhibits both global exponential and local polynomial growth rates. 
\emph{PLOS Currents Outbreaks}, ecurrents.outbreaks.8b55f4bad99ac5c5db3663e916803261. \doi{https://doi.org/10.1371/currents.outbreaks.8b55f4bad99ac5c5db3663e916803261}

Liyanage YR, Chowell G, Pogudin G, Tuncer N (2025) 
Structural and Practical Identifiability of Phenomenological Growth Models for Epidemic Forecasting. 
\emph{Viruses} 17(4), 496. \doi{https://doi.org/10.3390/v17040496}

Viboud C, Simonsen L, Chowell G (2016)
A generalized-growth model to characterize the early ascending phase of infectious disease outbreaks.
\emph{Epidemics} 16, 25-35. \doi{http://dx.doi.org/10.1016/j.epidem.2016.01.002}
}

\examples{
showClass("gengrowth")
}

\keyword{classes}