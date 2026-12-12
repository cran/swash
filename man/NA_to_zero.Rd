\encoding{UTF-8}
\name{NA_to_zero}
\alias{NA_to_zero}

\title{
Replacing NA values with zero
}

\description{
Replacing missing values (NA) of infection numbers for infections panel data by zero.
}

\usage{
NA_to_zero(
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
Sets missing values in the cases column equal to 0.
This approach is advisable only in cases where the researcher knows that NA values represent 0 cases.
}

\note{
  See the \href{https://geowieland.github.io/swash_official/data-manipulation.html}{Data manipulation page} in the
  \href{https://geowieland.github.io/swash_official/}{\code{swash} methodological handbook} for details.
}

\value{
\code{infpan} object with updated cases column
}

\author{
Thomas Wieland
}

\seealso{
\code{\link{infpan-class}}, \code{\link{load_infections_paneldata}}, \code{\link{calculate_rollsum}},
\code{\link{calculate_Rt}}, \code{\link{calculate_cum}}, \code{\link{calculate_incidence}}, \code{\link{impute_missing_values}}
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
  NA_to_zero(
    infpan_CH,
    verbose = TRUE
    )
# (Note that there are no missing values in this data --> Warning)
}