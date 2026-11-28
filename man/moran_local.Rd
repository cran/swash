\encoding{UTF-8}
\name{moran_local}
\alias{moran_local}

\title{
Calculate Local Moran's I statistic
}

\description{
Calculating the Local Moran's I for detecting local spatial autocorrelation 
from an \code{nbmatrix} object
}

\usage{
moran_local(
  object,
  alternative = "greater",
  nsim = 999,
  verbose = FALSE
  )
}

\arguments{
  \item{object}{
     Object of class \code{nbmatrix}
}
  \item{alternative}{
     a character string specifying the alternative hypothesis, must be one of "greater" (default), "less" or "two.sided"; passed to \code{sfdep::local_moran}
}
  \item{nsim}{
     \code{numeric} value with number of simulations to run; passed to \code{sfdep::local_moran}
}
  \item{verbose}{
     \code{bool} argument which indicates whether progress messages are displayed
}
}

\details{
Unlike the global Moran's I statistic, which measures spatial autocorrelation across the entire study area, 
the local Moran's I statistic (Anselin 1995) is calculated for each spatial unit individually. 
Based on the resulting test statistics, \emph{z}-scores, and \emph{p}-values, the analysis identifies local patterns of 
spatial association, including clusters of regions with similarly high (High-High) or low (Low-Low) values, 
as well as spatial outliers where high values are surrounded by low values (High-Low) or vice versa (Low-High). 
A typical application is investigating whether high or low incidences of infectious diseases are spatially clustered, 
thereby identifying statistically significant hotspots and coldspots.
This function internally uses \code{sfdep::local_moran} for calculation (see the corresponding documentation).
The results are written in the \code{nbmatrix} instance and displayed in the summary.
}

\value{
object of class \code{\link{nbmatrix-class}}
}

\references{
Anselin L (1995) 
Local Indicators of Spatial Association—LISA. 
\emph{Geographical Analysis}, 27(2), 93–115.
\doi{https://doi.org/10.1111/j.1538-4632.1995.tb00338.x}

Cliff AD, Ord JK (1981) Spatial Processes: Models & Applications. 
\url{https://archive.org/details/spatialprocesses0000clif}

Getis A, Ord JK (1992). The analysis of spatial association by use of distance statistics. 
\emph{Geographical Analysis} 24 (3), 189–206. \doi{https://doi.org/10.1111/j.1538-4632.1992.tb00261.x}

Ord JK, Getis A (1995) Local Spatial Autocorrelation Statistics: Distributional Issues and an Application. 
\emph{Geographical Analysis} 27, 286-306. \doi{https://doi.org/10.1111/j.1538-4632.1995.tb00912.x}

Rotejanaprasert C, Chinpong K, Lawson AB, Chienwichai P, Maude RJ (2024)
Evaluation and comparison of spatial cluster detection methods for improved decision making of disease surveillance: 
a case study of national dengue surveillance in Thailand. 
\emph{BMC Medical Research Methodology} 24, 14. \doi{https://doi.org/10.1186/s12874-023-02135-9}
}

\author{
Thomas Wieland
}

\seealso{
\code{\link{nbmatrix}}, \code{\link{getisord}}, \code{\link{nbstat}}, \code{\link{moran}}, \code{\link{gstar}}
}

\examples{
data(RKI_Corona_counties)
# German counties (Source: Robert Koch Institute)

Corona_nbmat <- 
  nbmatrix (
    RKI_Corona_counties, 
    ID_col="AGS",
    verbose = TRUE
  )
# Creating neighborhood matrix

Corona_nbstat2 <- nbstat(
  Corona_nbmat,
  link_data = RKI_Corona_counties, 
  ID_col = "AGS", 
  data_col = "cases_per_", 
  func = NULL,
  verbose = TRUE
  )
# New nbmatrix instance
# Defining "cases_per_" (COVID-19 cases per 100,000 inhabitants) as analysis column

Corona_SpatialStatistics <- moran_local(
  Corona_nbstat2,
  verbose = TRUE
)
# Calculating Local Moran's I

summary(Corona_SpatialStatistics)
# Summary of nbmatrix object
}