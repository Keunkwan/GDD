# Loaders for the public data sets used in Ryu (2026b-e).

.WEST <- c("Colorado", "Idaho", "Montana", "Nevada", "New Mexico", "Utah", "Wyoming")
.SOUTH_NT <- c("Arkansas", "Delaware", "Maryland", "North Carolina", "Virginia")

.gdd_file <- function(name, data_dir = NULL) {
  cands <- c(data_dir, system.file("extdata", package = "gdd"), "data", "../data", "../../data")
  for (d in cands) if (nzchar(d) && file.exists(file.path(d, name))) return(file.path(d, name))
  stop(name, " not found; pass data_dir")
}

#' Proposition 99 panel: state, year, packs, log_packs, region
#' (California / West / nonWest), period (far 1970-79, base 1980-88, post 1989-2000).
load_prop99 <- function(data_dir = NULL) {
  d <- read.csv(.gdd_file("prop99.csv", data_dir), sep = ";")
  names(d)[1:3] <- c("state", "year", "packs")
  d$log_packs <- log(d$packs)
  d$region <- ifelse(d$state == "California", "California",
                     ifelse(d$state %in% .WEST, "West", "nonWest"))
  d$period <- ifelse(d$year <= 1979, "far", ifelse(d$year <= 1988, "base", "post"))
  d[, c("state", "year", "packs", "log_packs", "region", "period")]
}

#' Card-Krueger stores, long: store, area (NJ/PA1/PA2), wave (before/after),
#' fte, log_fte (NA unless FTE > 0 in both waves).
load_card_krueger <- function(data_dir = NULL) {
  nm <- c('sheet','chain','co_owned','state','southj','centralj','northj','pa1','pa2',
          'shore','ncalls','empft','emppt','nmgrs','wage_st','inctime','firstinc','bonus',
          'pctaff','meals','open','hrsopen','psoda','pfry','pentree','nregs','nregs11',
          'type2','status2','date2','ncalls2','empft2','emppt2','nmgrs2','wage_st2',
          'inctime2','firstin2','special2','meals2','open2r','hrsopen2','psoda2','pfry2',
          'pentree2','nregs2','nregs112')
  d <- read.table(.gdd_file("card_krueger_public.dat", data_dir), col.names = nm, na.strings = ".")
  d$store <- seq_len(nrow(d)) - 1L
  d$fb <- d$empft + d$nmgrs + 0.5 * d$emppt
  d$fa <- d$empft2 + d$nmgrs2 + 0.5 * d$emppt2
  d <- d[!is.na(d$fb) & !is.na(d$fa), ]
  d$area <- ifelse(d$state == 1, "NJ", ifelse(d$pa1 == 1, "PA1", "PA2"))
  pos <- d$fb > 0 & d$fa > 0
  out <- rbind(data.frame(store = d$store, area = d$area, wave = "before", fte = d$fb, pos = pos),
               data.frame(store = d$store, area = d$area, wave = "after", fte = d$fa, pos = pos))
  out$log_fte <- ifelse(out$pos, log(pmax(out$fte, 1e-300)), NA)
  out$pos <- NULL
  out
}

#' Castle-doctrine panel (2006 cohort and never-treated states), with
#' region (Treated2006 / SouthNT / OtherNT) and period (far 2000-02,
#' base 2003-05, post 2006-10).
load_castle <- function(data_dir = NULL, cohort_only_2006 = TRUE) {
  d <- read.csv(.gdd_file("castle.csv", data_dir))
  if (cohort_only_2006) d <- d[is.na(d$effyear) | d$effyear == 2006, ]
  d$region <- ifelse(!is.na(d$effyear) & d$effyear == 2006, "Treated2006",
              ifelse(is.na(d$effyear) & d$state %in% .SOUTH_NT, "SouthNT",
              ifelse(is.na(d$effyear), "OtherNT", "OtherCohort")))
  d$period <- ifelse(d$year <= 2002, "far", ifelse(d$year <= 2005, "base", "post"))
  d
}
