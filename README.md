# gdd: Generalized Difference-in-Differences in Python and R

`gdd` implements Generalized Difference-in-Differences (GDD), a placebo-based
form of honest difference-in-differences, as developed in five papers by
Keunkwan Ryu (2026a–e). It gives one tool for each method in the papers,
with overlapping parts written once, in two languages that return the same numbers.

GDD extends the usual 2-by-2 comparison to a 3-by-3 design. A placebo control
group is added on the group axis and a far pre-period on the time axis. The
three placebo interactions show how far parallel trends fail where no
treatment took place. The treated cell's hidden bias is then bounded by a
multiple M of the largest placebo. The software reports:

- the **breakdown value** M_B, the largest M at which the sign of the effect
  survives;
- the **lower confidence bound** for M_B, which accounts for sampling error.

A lower bound of 1.5 means the sign is certified for hidden biases up to
1.5 times the largest placebo, at 95 percent confidence.

## Contents

```
GDD/
├── python/gdd/        Python package (core, boxcox, synth, staggered, data)
├── R/gdd/             R package, same functions and arguments
├── data/              public data used in the papers (see data/README.md)
├── examples/          quickstart.py, quickstart.R
├── replication/       scripts that reproduce the papers' numbers; REPRODUCTION.md
├── CITATION.cff, LICENSE (MIT)
```

## Installation

Python (3.9+, needs numpy, pandas, scipy):

```bash
pip install "git+https://github.com/Keunkwan/GDD.git#subdirectory=python"
# or, from a clone:   cd GDD/python && pip install -e .
```

R (3.6+, needs quadprog):

```r
install.packages(c("remotes", "quadprog"))
remotes::install_github("Keunkwan/GDD", subdir = "R/gdd")
# or, from a clone:   R CMD INSTALL GDD/R/gdd
```

## Which tool do I need?

| Your situation | Function | Paper |
|---|---|---|
| One treatment date, a treated group, and untreated units you can split into a base and a placebo control group | `gdd()` | 2026a (theory), 2026b (applications) |
| Same, and you want the result not to hinge on the choice of base control group | `gdd_adverse()` | 2026b |
| The result may depend on the scale (levels vs. logs), or you want to claim a minimum proportional effect | `boxcox_profile()` | 2026c |
| The base control group is a synthetic control (weighted donors) | `gdd_synth()`, `gdd_synth_adverse()` | 2026d |
| Units adopt treatment in different years (staggered adoption) | `gdd_staggered()`, `event_study()` | 2026e |

And for the lower bound inside `gdd()`:

| Clusters | Bound to report |
|---|---|
| Many clusters in every group | normal bound (default) |
| Moderate number of clusters, or skewed data | add `bootstrap=1999` (stratified cluster bootstrap-t) |
| One or a few treated clusters (one state, one city) | add `conley_taber=1999` (Conley–Taber type; `conley_taber_sets=20` reports the median of 20 sets) |

## Data layout

All functions take a long data frame, one row per observation (unit-year,
store-wave, and so on). You label each row's group and period with your own
values and tell the function which label plays which role:

| Role | Argument | Example (Proposition 99) |
|---|---|---|
| treated group | `treated_group` | `"California"` |
| base control group, the untreated group closest to the treated one | `base_group` | `"West"` |
| placebo control group(s) | `placebo_groups` | `["nonWest"]` |
| base period, just before treatment | `base_period` | `"base"` (1980–88) |
| far pre-period(s) | `far_periods` | `["far"]` (1970–79) |
| post-treatment period | `post_period` | `"post"` (1989–2000) |

With no far pre-period (`far_periods=[]`) the design is 3-by-2, as in Card and
Krueger. With no placebo group it is 2-by-3, as in honest DiD. Rows whose group
or period is not listed are dropped.

## Quick start

Python:

```python
from gdd import gdd, load_prop99
p99 = load_prop99()
r = gdd(p99, y="packs", group="region", period="period", cluster="state",
        base_group="West", treated_group="California", placebo_groups=["nonWest"],
        base_period="base", far_periods=["far"], post_period="post",
        sign=-1, bootstrap=1999)
print(r)            # interactions, M_B, M_H and the bounds
r.summary()         # dict, for tables
```

R:

```r
library(gdd)
p99 <- load_prop99()
r <- gdd(p99, y = "packs", group = "region", period = "period", cluster = "state",
         base_group = "West", treated_group = "California", placebo_groups = "nonWest",
         base_period = "base", far_periods = "far", post_period = "post",
         sign = -1, bootstrap = 1999)
print(r)
```

Output:

```
 cell           kind    gamma  se_gamma  b_short    se_b
(1,1) corner placebo -11.5043    4.8289 -15.0641  6.1287
(1,2)  group placebo   3.4561    3.9436  11.9597  5.5855
(2,1)   time placebo   2.1233    4.1128  23.6753  2.9622
(2,2)      treatment -18.4726    3.3212 -27.3491  2.7080
M_B = 1.606   M_H = 1.155   claimed sign = -1
  MB_L_normal        0.707
  MH_L_normal        1.086
  MB_L_bootstrap     0.364
  MH_L_bootstrap     0.737
```

- `gamma` holds the long-regression interactions, all estimated together.
  M_B and its bounds use these.
- `b_short` holds the short-regression coefficients, each interaction estimated
  alone, as one would by hand. M_H uses these.

`examples/quickstart.py` and `examples/quickstart.R` run all five tools,
including the Box–Cox profile, the synthetic control and the staggered design.

### Box–Cox profile (2026c)

```python
from gdd.boxcox import boxcox_profile
tab, claim = boxcox_profile(p99, "packs", "region", "period", "state", "West", "California",
                            "base", "post", ["nonWest"], ["far"], sign=-1)
claim["smallest_bound"]        # the claim rule: compare with your benchmark M0
boxcox_profile(..., min_effect=0.95)   # "a fall of at least 5 percent"
```

The table also gives the reference multiple `R_ref` at each lambda. A
breakdown value below R(lambda) is within what a wrong choice of scale alone
could produce.

### Synthetic control (2026d)

```python
from gdd.synth import gdd_synth_adverse
parts = {"West": [...west states...], "nonWest": [...other states...]}
res, adverse = gdd_synth_adverse(p99, "packs", "state", "year", "period", ["California"],
                                 parts, "base", "post", ["far"], sign=-1)
```

Each part in turn builds the synthetic control, with simplex weights fitted
to base-period deviations only. The other parts serve as plain-mean placebo
groups. The bounds are reported for four variance choices:

- `out_of_sample`, the default;
- `ar1`, for persistent outcomes;
- `with_in_sample`;
- `in_sample_only`, shown only to illustrate the bias.

The output also gives the root mean squared treated gap in the fitted base
period and in the unfitted far pre-period.

### Staggered adoption (2026e)

```python
from gdd.staggered import gdd_staggered, event_study
st = gdd_staggered(df, "y", unit="state", time="year", cohort="first_treat_year",
                   control_group="ctrl", base_label="base", placebo_label="placebo",
                   T1=5, T0=4, T2=5, weights="size", sign=-1, horizons=True)
st["MB"], st["MB_C"], st["MB_M"], st["kappa"]
st["L_aggregated"], st["L_cohort_specific"], st["L_max_cohort"]
```

`cohort` holds the first treatment year, NaN or NA for never-treated units.
`control_group` labels the never-treated units as base or placebo. The
windows T1 (far), T0 (base) and T2 (post) are counted in event time.

## Cautions

1. **Fix the design before looking at outcomes.** This covers:
   - the rule that splits the untreated units into base and placebo control
     groups (or the donors into parts);
   - the periods and windows;
   - the claimed sign;
   - the cohort weights;
   - for Box–Cox, the family Λ.

   The bounds are valid only for choices that do not depend on the outcomes.

2. **Always pass `sign`.** If it is omitted, the sign of the estimate is
   used, which is fine for description but not for a confirmatory claim.

3. **Report the adverse reading.** Run every coding of the control groups and
   report the smallest bound (`gdd_adverse`, `gdd_synth_adverse`, or two
   calls of `gdd_staggered`). No multiple-testing adjustment is needed.

4. **Report the bound, not only the breakdown value.** M_B is a point estimate.
   The lower bound is the claim. M_B is nonzero even when the true effect is
   zero, because the treatment interaction then equals the hidden bias. The
   bounds are conservative by construction (intersection–union tests).

5. **Match the bound to the number of clusters.**
   - The normal bound relies on cluster-robust asymptotics.
   - With one or a few treated clusters, the cluster-robust variance cannot
     measure the treated group's noise; use the Conley–Taber-type bound.
   - The bootstrap-t resamples clusters within each group and needs several
     clusters per group.

6. **Resampling bounds depend on the random seed.** Report B and the seed.
   Across seeds the Proposition 99 bootstrap bound varies by about ±0.03 and a
   single Conley–Taber set by about ±0.05. A larger B or several sets reduce
   this.

7. **Box–Cox needs a positive outcome.** Choose λ by the claim rule, the
   smallest bound over Λ, never by the best-looking bound. Compare M_B with
   the reference multiple R(λ).

8. **Synthetic control.**
   - Fit the weights on the base period only, as the function does.
   - Do not use `in_sample_only` for inference, because it makes the bound
     too high.
   - For persistent outcomes (most economic series), report `ar1`.
   - Keep several donor parts as separate placebo groups; do not pool them.
   - A balanced panel is required.

9. **Staggered adoption.**
   - Only never-treated units serve as controls.
   - A cohort enters only if all its window years lie in the sample; check
     `st["cohorts"]`.
   - The cohort-specific bound enumerates 6^C inequalities, so it is skipped
     above `max_cohort_specific=7` cohorts. Merge adjacent cohorts instead.
   - A cohort with one unit has no variance of its own; merge it.
   - A large cancellation index κ means the aggregated reading rests on
     placebos that cancel across cohorts. Report the cohort-specific bound
     then.

10. **Covariates** (`covariates=`) and regression weights (`weights=`) are
    available in `gdd()` with the normal and bootstrap bounds. They are not
    available in the Conley–Taber bound, the synthetic control or the
    staggered design.

11. **GDD is not a pretest.** Small placebos do not prove parallel trends. The
    bound states how large a failure of parallel trends, measured in units of
    the largest placebo, the sign survives.

## Reproduction

`replication/reproduce.py` recomputes the published numbers and writes
`replication/REPRODUCTION.md`. All 194 checks match:

| Paper | What is checked | Result |
|---|---|---|
| 2026a | Appendix A.3.3 numerical examples (balanced Ω) | exact |
| 2026b | Table 1 (Proposition 99), Table 2 (Card–Krueger), castle doctrine: interactions, M_B, M_H, normal and bootstrap bounds | exact to two decimals (bootstrap with seed 1) |
| 2026b | Conley–Taber bounds (median of 20 sets) | within simulation noise (±0.02) |
| 2026c | Table 5 and Table A.1: M_B and bounds by scale, claim rule, minimum effect, R(λ) | exact |
| 2026d | Table 4: interactions, M_B, RMS gaps, AR(1) coefficient, four bounds | exact |
| 2026e | Table 1 Monte Carlo (new draws, 1,000 replications): breakdown values, κ, coverage, median bounds | within Monte Carlo error; coverage ≥ 0.995 |

`replication/reproduce.R` does the same in R (`reproduce_R_output.txt`). The R
package returns the same numbers as the Python package for every
deterministic quantity. Resampling bounds differ only through the random
number generator.

Run the fast checks with `pytest python/tests`.

## Citation

Please cite the paper whose method you use, and this software (see
`CITATION.cff`).

- Ryu, K. (2026a). Generalized Difference-in-Differences: Extending Honest DiD through an Asymmetric LASSO Penalty. Zenodo, https://doi.org/10.5281/zenodo.24743295; SSRN 7777100, https://ssrn.com/abstract=7777100.
- Ryu, K. (2026b). Generalized Difference-in-Differences in Practice: A Robustness Audit of Published Studies. Zenodo, https://doi.org/10.5281/zenodo.24744435; SSRN 7777161, https://ssrn.com/abstract=7777161.
- Ryu, K. (2026c). Treatment Effect Identification When the Transformation Is Unknown: Generalized Difference-in-Differences over the Box–Cox Family. Zenodo, https://doi.org/10.5281/zenodo.24745071; SSRN 7777163, https://ssrn.com/abstract=7777163.
- Ryu, K. (2026d). Generalized Difference-in-Differences with Synthetic Controls: Fitting the Weights without Weakening the Placebos. Zenodo, https://doi.org/10.5281/zenodo.24745440; SSRN 7777258, https://ssrn.com/abstract=7777258.
- Ryu, K. (2026e). Staggered Adoption with Placebos on Both Axes: A Placebo Control Group for Cohort-Time Estimators. Zenodo, https://doi.org/10.5281/zenodo.24745823; SSRN 7777299, https://ssrn.com/abstract=7777299.

## License

The code is under the MIT license. The data in `data/` belong to their
original authors; see `data/README.md`.

Contact: Keunkwan Ryu, Department of Economics, Seoul National University (ryu@snu.ac.kr).
