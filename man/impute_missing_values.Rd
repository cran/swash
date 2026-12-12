\encoding{UTF-8}
\name{impute_missing_values}
\alias{impute_missing_values}

\title{
Imputing Missing Values in Infection Numbers
}

\description{
Imputing missing values of infection numbers for infections panel data.
}

\usage{
impute_missing_values(
  object,
  verbose = FALSE
  )
}

\arguments{
  \item{object}{
     object of class \code{infpan}
}
  \item{verbose}{
     \code{bool} argument which indicates whether progress messages are displayed
}
}

\details{
Imputes missing values of the cases column in the infections panel data for each region.
The method uses the function \code{na.approx()} from the \code{zoo} package (see the corresponding documentation).
}

\note{
  See the \href{https://geowieland.github.io/swash_official/data-manipulation.html}{Data manipulation page} in the
  \href{https://geowieland.github.io/swash_official/}{\code{swash} methodological handbook} for details.
}

\value{
\code{infpan} object with updated cases column
}

\references{
Jahangiri M, Kazemnejad A, Goldfeld KS, Daneshpour MS, Mostafaei S, Khalili D, Moghadas MR, Akbarzadeh M. (2023) 
A wide range of missing imputation approaches in longitudinal data: a simulation study and real data analysis. 
\emph{BMC Medical Research Methodology} 23(1), 161. \doi{https://doi.org/10.1186/s12874-023-01968-8}

Zeileis A, Grothendieck G (2005) 
zoo: S3 Infrastructure for Regular and Irregular Time Series. 
\emph{Journal of Statistical Software} 14(6), 1–27. \doi{https://doi.org/10.18637/jss.v014.i06}
}

\author{
Thomas Wieland
}

\seealso{
\code{\link{infpan-class}}, \code{\link{load_infections_paneldata}}, \code{\link{calculate_rollsum}},
\code{\link{calculate_Rt}}, \code{\link{calculate_cum}}, \code{\link{calculate_incidence}}, \code{\link{NA_to_zero}}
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

infpan_CH <-
  impute_missing_values(
    infpan_CH,
    verbose = TRUE
    )
# Imputing missing values
# (Note that there are no missing values in this data --> Warning)
}