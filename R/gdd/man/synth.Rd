\name{synth}
\alias{gdd_synth}
\alias{gdd_synth_adverse}
\alias{simplex_weights}
\title{GDD with a synthetic control group (Ryu 2026d)}
\description{Fits simplex weights on base-period deviations only, computes the interactions from the cell means, and bounds M_B holding the synthetic control fixed, with the noise variance from the gaps of the cells the fit does not use (optionally AR(1)).}
\usage{
gdd_synth(df, y, unit, time, period, treated, sc_donors, placebo_groups, base_period, post_period, far_periods, sign = NULL, xi = 0.05, variance = c("in_sample_only", "with_in_sample", "out_of_sample", "ar1"), label = "")
gdd_synth_adverse(df, y, unit, time, period, treated, parts, base_period, post_period, far_periods, ...)
simplex_weights(target, donors)
}
\arguments{
  \item{df}{Long data frame, one row per observation.}
  \item{y}{Outcome: a column name (for \code{fit_cells} and \code{reference_multiple}, a numeric vector).}
  \item{unit}{Column identifying units.}
  \item{time}{Column holding calendar time.}
  \item{period}{Column holding the period label of each row (or of each time point).}
  \item{treated}{Vector of treated units.}
  \item{sc_donors}{Units of the part that builds the synthetic control group.}
  \item{placebo_groups}{Label(s) of the placebo control group(s); for \code{gdd_synth}, a list of unit vectors.}
  \item{base_period}{Label of the base period, just before treatment.}
  \item{post_period}{Label of the post-treatment period.}
  \item{far_periods}{Label(s) of the far pre-period(s).}
  \item{sign}{Claimed sign of the effect, +1 or -1, fixed in advance. \code{NULL} uses the sign of the estimate.}
  \item{xi}{One-sided level; the bound has confidence 1 - xi.}
  \item{variance}{Variance options: \code{"out_of_sample"}, \code{"ar1"}, \code{"with_in_sample"}, \code{"in_sample_only"}.}
  \item{label}{Optional label stored in the result.}
  \item{parts}{Named list of donor parts; each part in turn builds the synthetic control.}
  \item{...}{Further arguments passed on.}
  \item{target}{Vector to be matched.}
  \item{donors}{Matrix of donor columns.}
}
\value{A list with weights, interactions, M_B, RMS gaps, variance estimates and bounds; \code{gdd_synth_adverse} adds the adverse bounds.}
\examples{
p99 <- load_prop99()
parts <- list(West = unique(p99$state[p99$region == "West"]),
              nonWest = unique(p99$state[p99$region == "nonWest"]))
gdd_synth_adverse(p99, "packs", "state", "year", "period", "California", parts,
                  "base", "post", "far", sign = -1)$adverse
}
