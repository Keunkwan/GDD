\name{staggered}
\alias{gdd_staggered}
\alias{event_study}
\title{GDD for staggered adoption (Ryu 2026e)}
\description{Builds a 3-by-3 design in event time for every cohort against never-treated base and placebo control groups, aggregates with weights fixed in advance, and reports the aggregated, cohort-specific and max-cohort breakdown values, the cancellation index and their lower bounds, with the covariance clustered by unit across all cohorts' designs.}
\usage{
gdd_staggered(df, y, unit, time, cohort, control_group, base_label, placebo_label, T1, T0, T2, weights = "equal", sign = NULL, xi = 0.05, horizons = FALSE, max_cohort_specific = 7, small_sample = TRUE)
event_study(df, y, unit, time, cohort, control_group, base_label, placebo_label, T1, T0, T2, weights = "equal")
}
\arguments{
  \item{df}{Long data frame, one row per observation.}
  \item{y}{Outcome: a column name (for \code{fit_cells} and \code{reference_multiple}, a numeric vector).}
  \item{unit}{Column identifying units.}
  \item{time}{Column holding calendar time.}
  \item{cohort}{Column with the first treatment year (NA if never treated).}
  \item{control_group}{Column labelling never-treated units as base or placebo.}
  \item{base_label}{Label of the base control group.}
  \item{placebo_label}{Label of the placebo control group.}
  \item{T1}{Length of the far pre-period in event time.}
  \item{T0}{Length of the base period.}
  \item{T2}{Length of the post-treatment period.}
  \item{weights}{Regression weight column for \code{gdd}; cohort weights (\code{"equal"}, \code{"size"} or a named vector) for the staggered functions.}
  \item{sign}{Claimed sign of the effect, +1 or -1, fixed in advance. \code{NULL} uses the sign of the estimate.}
  \item{xi}{One-sided level; the bound has confidence 1 - xi.}
  \item{horizons}{Also compute bounds at each post-treatment event time.}
  \item{max_cohort_specific}{Skip the 6^C enumeration above this many cohorts.}
  \item{small_sample}{Apply the G/(G-1) factor.}
}
\value{A list (\code{gdd_staggered}); a data frame of aggregated treatment and placebo event studies (\code{event_study}).}
\examples{
cs <- load_castle(cohort_only_2006 = FALSE)
cs$ctrl <- ifelse(cs$region == "SouthNT", "base",
                  ifelse(cs$region == "OtherNT", "placebo", "treated"))
st <- gdd_staggered(cs, "l_homicide", "state", "year", "effyear", "ctrl",
                    "base", "placebo", 3, 3, 3, sign = 1)
st$MB
}
