\encoding{UTF-8}
\name{hawkes_growth}
\alias{hawkes_growth}

\title{
Hawkes Process Model for Epidemic Data
}

\description{
Estimation of Hawkes Process models from new infections data
}

\usage{
hawkes_growth(
  y,
  t = NULL,
  optim_method = "L-BFGS-B",
  impute_missing_values = FALSE,
  verbose = FALSE
  )
}

\arguments{
  \item{y}{
     \code{numeric vector} with new infection cases (e.g., daily, weekly) data over time (e.g., daily infections)
}
  \item{t}{
     \code{vector} of class \code{numeric} or \code{Date} with time points or dates
}
  \item{optim_method}{
     \code{character} specifying the optimization algorithm, passed to \code{stats::optim}
}
  \item{impute_missing_values}{
     \code{bool} argument which indicates whether missing values have to be imputed via linear imputation
}
  \item{verbose}{
     \code{bool} argument which indicates whether progress messages are displayed
}
}

\details{
This function allows the estimation of a Hawkes Process model, with the time decay being expressed as exponential function,
which results in three estimated parameters: \eqn{\mu} (background rate), \eqn{\alpha} (excitation parameter), and \eqn{\beta} (decay).
The user must specify the dependent variable (new infections). 
The estimation is performed using nonlinear estimation via \code{stats::optim}.
See the corresponding documentation for available optimization methods (default: "L-BFGS-B").
}

\value{
object of class \code{\link{hawkes-class}}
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

\author{
Thomas Wieland
}

\seealso{
\link{logistic_growth}, \link{exponential_growth}, \link{breaks_growth}
}

\examples{
data(Infections)
# Confirmed SARS-CoV-2 cases in Germany

hawkes_BS <- hawkes_growth(
  y = Infections$infections_daily
)
# Hawkes Process model

summary(hawkes_BS)
# Summary of Hawkes model estimates

plot(hawkes_BS)
# Plot of Hawkes Process model
}