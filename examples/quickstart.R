# Quick start (R): the four GDD tools on the bundled public data.
# install.packages("quadprog"); then from the repository root:
#   R CMD INSTALL R/gdd   and   Rscript examples/quickstart.R
library(gdd)
p99 <- load_prop99()

# 1. Core GDD (3x3)
r <- gdd(p99, y = "packs", group = "region", period = "period", cluster = "state",
         base_group = "West", treated_group = "California", placebo_groups = "nonWest",
         base_period = "base", far_periods = "far", post_period = "post",
         sign = -1, bootstrap = 999)
print(r)

# 2. Adverse reading over the two codings
adv <- gdd_adverse(p99, list(list(base_group = "West", placebo_groups = "nonWest"),
                             list(base_group = "nonWest", placebo_groups = "West")),
                   y = "packs", group = "region", period = "period", cluster = "state",
                   treated_group = "California", base_period = "base",
                   far_periods = "far", post_period = "post", sign = -1)
print(round(adv$adverse, 2))

# 3. Box-Cox profile and the claim rule
bc <- boxcox_profile(p99, "packs", "region", "period", "state", "West", "California",
                     "base", "post", "nonWest", "far", sign = -1)
print(round(bc$table, 2)); str(bc$claim)

# 4. Synthetic control group
parts <- list(West = sort(unique(p99$state[p99$region == "West"])),
              nonWest = sort(unique(p99$state[p99$region == "nonWest"])))
sc <- gdd_synth_adverse(p99, "packs", "state", "year", "period", "California", parts,
                        "base", "post", "far", sign = -1)
print(round(sc$adverse, 2))

# 5. Staggered adoption (castle-doctrine laws)
cs <- load_castle(cohort_only_2006 = FALSE)
cs$y <- 100 * cs$l_homicide
cs$ctrl <- ifelse(cs$region == "SouthNT", "base", ifelse(cs$region == "OtherNT", "placebo", "treated"))
st <- gdd_staggered(cs, "y", "state", "year", "effyear", "ctrl", "base", "placebo",
                    T1 = 3, T0 = 3, T2 = 3, weights = "size", sign = 1, horizons = TRUE)
print(unlist(st[c("MB", "MB_C", "MB_M", "kappa", "L_aggregated", "L_cohort_specific", "L_max_cohort")]))
print(st$horizons)
