\encoding{UTF-8}
\name{growth_initial_generalized}
\alias{growth_initial_generalized}

\title{
Generalized Growth Models for Regional Infections
}

\description{
Estimates \eqn{N} generalized growth models for a given time period in \eqn{N} regions.
}

\usage{
growth_initial_generalized(
  object, 
  time_units = 10,
  nls = TRUE,
  nls_start = list(a = 1, b = 1),
  add_constant = 1,
  verbose = FALSE
  )
}

\arguments{
  \item{object}{
     object of class \code{infpan}
}
  \item{time_units}{
     \code{numeric} value for the analysis time (time units from start)
}
 \item{nls}{
     Nonlinear estimation? \code{TRUE} or \code{FALSE}
}
 \item{nls_start}{
     A \code{list} with start values for the two parameters to be estimated
}
  \item{add_constant}{
     Numeric constant to be added to y if zero values occur (only relevant for OLS estimation)
}
  \item{verbose}{
     \code{bool} argument which indicates whether progress messages are displayed
}
}

\details{
The method estimates generalized growth models (Viboud et al. 2016) for regional infections based on an \code{infpan} object. 
This model is designed for the analysis of the \emph{initial} phase of an epidemic spread. 
The user must state how many time units (from start) are included. 
See \code{\link{generalized_growth}} for further details of the estimation.
}

\value{
object of class \code{\link{growthmodels-class}}
}

\references{
Chowell G, Viboud C, Hyman JM, Simonsen L (2015) 
The Western Africa ebola virus disease epidemic exhibits both global exponential and local polynomial growth rates. 
\emph{PLOS Currents Outbreaks}, ecurrents.outbreaks.8b55f4bad99ac5c5db3663e916803261. \doi{https://doi.org/10.1371/currents.outbreaks.8b55f4bad99ac5c5db3663e916803261}

Liyanage YR, Chowell G, Pogudin G, Tuncer N (2025) 
Structural and Practical Identifiability of Phenomenological Growth Models for Epidemic Forecasting. 
\emph{Viruses} 17(4), 496. \doi{https://doi.org/10.3390/v17040496}

Rawlings JO, Pantula SG, Dickey DA (1998)
Applied Regression Analysis: A Research Tool. Second Edition.
New York: Springer.
\doi{https://doi.org/10.1007/b98890}

Viboud C, Simonsen L, Chowell G (2016)
A generalized-growth model to characterize the early ascending phase of infectious disease outbreaks.
\emph{Epidemics} 16, 25-35. \doi{http://dx.doi.org/10.1016/j.epidem.2016.01.002}
}

\author{
Thomas Wieland
}

\examples{
data(COVID19Cases_geoRegion)
# Get SWISS COVID19 cases at NUTS 3 level

COVID19Cases_geoRegion <- 
  COVID19Cases_geoRegion[!COVID19Cases_geoRegion$geoRegion \%in\% c("CH", "CHFL"),]
# Exclude CH = Switzerland total and CHFL = Switzerland and Liechtenstein total

COVID19Cases_geoRegion <- 
  COVID19Cases_geoRegion[COVID19Cases_geoRegion$datum <= "2020-05-31",]
# Extract first COVID-19 wave

infpan_CH <- load_infections_paneldata(
    data = COVID19Cases_geoRegion,
    col_cases = "entries",
    col_date = "datum",
    col_region = "geoRegion",
    other_cols = c("Population" = "pop"), 
    verbose = TRUE
  )
# Import as infections panel data set (class infpan)

CH_covidwave1_initialgrowth_generalized_3weeks <- 
  growth_initial_generalized(
    infpan_CH,
    time_units = 21
  )
CH_covidwave1_initialgrowth_generalized_3weeks
summary(CH_covidwave1_initialgrowth_generalized_3weeks)
# Generalized growth models for infpan object CH_covidwave1 
# initial growth in the first 3 weeks
}