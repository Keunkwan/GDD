\name{gdd_data}
\alias{load_prop99}
\alias{load_card_krueger}
\alias{load_castle}
\title{Public data used in Ryu (2026b-e)}
\description{Proposition 99 cigarette panel (Abadie, Diamond and Hainmueller 2010), Card and Krueger (1994) fast-food stores, and Cheng and Hoekstra (2013) castle-doctrine panel, with labels ready for the GDD functions.}
\usage{
load_prop99(data_dir = NULL)
load_card_krueger(data_dir = NULL)
load_castle(data_dir = NULL, cohort_only_2006 = TRUE)
}
\arguments{
  \item{data_dir}{Directory holding the data files (default: the package copy).}
  \item{cohort_only_2006}{Keep only the 2006 cohort and never-treated states.}
}
\value{A data frame.}
\examples{
head(load_prop99())
}
