\name{gdd}
\alias{gdd}
\alias{gdd_adverse}
\alias{fit_cells}
\alias{iut_lower_bound}
\alias{first_failure}
\alias{print.gdd_result}
\title{Generalized Difference-in-Differences (Ryu 2026a, 2026b)}
\description{Estimates the R-by-C GDD design: long-regression interactions (gamma) and short-regression coefficients (b = Omega gamma) with CR1 cluster-robust covariances, the breakdown values M_B and M_H, and their lower confidence bounds by inverting one-sided tests under the intersection-union principle (normal, stratified cluster bootstrap-t, Conley-Taber type). \code{gdd_adverse} runs several codings and keeps the smallest bound.}
\usage{
gdd(df, y, group, period, cluster, base_group, treated_group, base_period, post_period, placebo_groups = c(), far_periods = c(), sign = NULL, xi = 0.05, covariates = NULL, weights = NULL, bootstrap = 0, conley_taber = 0, conley_taber_sets = 1, seed = 1, label = "")
gdd_adverse(df, codings, ...)
fit_cells(y, g, t, cl, R, C, X = NULL, w = NULL)
iut_lower_bound(v, V, ti, sign = NULL, xi = 0.05)
first_failure(a, b, p, q, r, z)
\method{print}{gdd_result}(x, digits = 4, ...)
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
  \item{xi}{One-sided level; the bound has confidence 1 - xi.}
  \item{covariates}{Optional covariate columns entering the regression.}
  \item{weights}{Regression weight column for \code{gdd}; cohort weights (\code{"equal"}, \code{"size"} or a named vector) for the staggered functions.}
  \item{bootstrap}{Number of stratified cluster bootstrap-t draws (0 skips).}
  \item{conley_taber}{Number of Conley-Taber-type draws (0 skips).}
  \item{conley_taber_sets}{Number of independent sets of Conley-Taber draws; the median bound is reported.}
  \item{seed}{Random seed.}
  \item{label}{Optional label stored in the result.}
  \item{codings}{List of argument lists, one per coding of the control groups.}
  \item{...}{Further arguments passed on.}
  \item{g}{Integer group index 0..R.}
  \item{t}{Integer period index 0..C.}
  \item{cl}{Cluster identifier.}
  \item{R}{Index of the treated group.}
  \item{C}{Index of the post-treatment period.}
  \item{X}{Optional covariate matrix.}
  \item{w}{Optional regression weights.}
  \item{v}{Vector of interactions, treatment last.}
  \item{V}{Covariance matrix of \code{v}.}
  \item{ti}{Position of the treatment interaction in \code{v}.}
  \item{a}{Intercept of the numerator a + bM.}
  \item{b}{Slope of the numerator.}
  \item{p}{Variance at M = 0.}
  \item{q}{Covariance term.}
  \item{r}{Coefficient of M squared in the variance.}
  \item{z}{Critical value.}
  \item{x}{A \code{gdd_result}.}
  \item{digits}{Digits to print.}
}
\value{An object of class \code{gdd_result} (\code{gdd}); a list with \code{results} and \code{adverse} (\code{gdd_adverse}); lower-level pieces for the others.}
\examples{
p99 <- load_prop99()
r <- gdd(p99, "packs", "region", "period", "state", "West", "California",
         "base", "post", "nonWest", "far", sign = -1)
print(r)
}
