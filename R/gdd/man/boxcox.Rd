\name{boxcox}
\alias{boxcox_profile}
\alias{reference_multiple}
\title{Box-Cox profile and claim rule (Ryu 2026c)}
\description{Computes M_B and its normal lower bound at each lambda of a Box-Cox family fixed in advance. The claim rule reports the smallest bound over the family. \code{min_effect} tests a minimum proportional effect. \code{reference_multiple} gives R(lambda), the multiplier a wrong scale alone can produce.}
\usage{
boxcox_profile(df, y, group, period, cluster, base_group, treated_group, base_period, post_period, placebo_groups = c(), far_periods = c(), sign = NULL, lambdas = seq(0, 1, by = 0.1), min_effect = NULL, xi = 0.05, reference = TRUE)
reference_multiple(y, g, t, R, C, lam, candidates = seq(0, 1, by = 0.1))
}
\arguments{
  \item{df}{Long data frame, one row per observation.}
  \item{y}{Outcome: a column name (for \code{fit_cells} and \code{reference_multiple}, a numeric vector).}
  \item{group}{Column holding the group label of each row.}
  \item{period}{Column holding the period label of each row (or of each time point).}
  \item{cluster}{Column identifying clusters for the cluster-robust variance.}
  \item{base_group}{Label of the base control group (the untreated group nearest the treated one).}
  \item{treated_group}{Label of the treated group.}
  \item{base_period}{Label of the base period, just before treatment.}
  \item{post_period}{Label of the post-treatment period.}
  \item{placebo_groups}{Label(s) of the placebo control group(s); for \code{gdd_synth}, a list of unit vectors.}
  \item{far_periods}{Label(s) of the far pre-period(s).}
  \item{sign}{Claimed sign of the effect, +1 or -1, fixed in advance. \code{NULL} uses the sign of the estimate.}
  \item{lambdas}{Box-Cox family, fixed in advance.}
  \item{min_effect}{Factor d for a minimum proportional effect (0.95: a fall of at least 5 percent).}
  \item{xi}{One-sided level; the bound has confidence 1 - xi.}
  \item{reference}{Also compute the reference multiple R(lambda).}
  \item{g}{Integer group index 0..R.}
  \item{t}{Integer period index 0..C.}
  \item{R}{Index of the treated group.}
  \item{C}{Index of the post-treatment period.}
  \item{lam}{Box-Cox parameter at which R is computed.}
  \item{candidates}{Candidate data-generating lambdas.}
}
\value{A list with \code{table} and \code{claim} (\code{boxcox_profile}); a list with \code{R} and \code{detail} (\code{reference_multiple}).}
\examples{
p99 <- load_prop99()
boxcox_profile(p99, "packs", "region", "period", "state", "West", "California",
               "base", "post", "nonWest", "far", sign = -1)$claim
}
