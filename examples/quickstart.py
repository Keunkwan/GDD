"""Quick start: the four GDD tools on the bundled public data.
Run from the repository root:  python examples/quickstart.py"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'python'))
from gdd import gdd, gdd_adverse, load_prop99, load_card_krueger, load_castle
from gdd.boxcox import boxcox_profile
from gdd.synth import gdd_synth_adverse
from gdd.staggered import gdd_staggered, event_study

p99 = load_prop99()

# 1. Core GDD (3x3): California vs West (base) and non-West (placebo) states,
#    base period 1980-88, far pre-period 1970-79, post 1989-2000.
r = gdd(p99, y='packs', group='region', period='period', cluster='state',
        base_group='West', treated_group='California', placebo_groups=['nonWest'],
        base_period='base', far_periods=['far'], post_period='post',
        sign=-1, bootstrap=999)
print(r)

# 2. Adverse reading: swap the roles of the two control groups, keep the minimum.
res, adverse = gdd_adverse(p99, [dict(base_group='West', placebo_groups=['nonWest']),
                                 dict(base_group='nonWest', placebo_groups=['West'])],
                           y='packs', group='region', period='period', cluster='state',
                           treated_group='California', base_period='base',
                           far_periods=['far'], post_period='post', sign=-1)
print('\nadverse bounds:', {k: round(v, 2) for k, v in adverse.items()})

# 3. Scale: Box-Cox profile and the claim rule (smallest bound over lambda).
tab, claim = boxcox_profile(p99, 'packs', 'region', 'period', 'state', 'West', 'California',
                            'base', 'post', ['nonWest'], ['far'], sign=-1)
print('\n', tab.round(2).to_string(index=False))
print('claim rule:', claim)

# 4. Synthetic control group as the base control group.
parts = {'West': sorted(p99[p99.region == 'West'].state.unique()),
         'nonWest': sorted(p99[p99.region == 'nonWest'].state.unique())}
sc, sc_adv = gdd_synth_adverse(p99, 'packs', 'state', 'year', 'period', ['California'], parts,
                               'base', 'post', ['far'], sign=-1)
for k, v in sc.items():
    print(f"\nSC from {k}: M_B={v['MB']:.2f}, RMS gap base/far = {v['rms_gap_base']:.2f}/{v['rms_gap_far'][0]:.2f}, "
          f"rho={v['rho']:.2f}, bounds={ {a: round(b, 2) for a, b in v['bounds'].items()} }")
print('adverse:', {k: round(v, 2) for k, v in sc_adv.items()})

# 5. Staggered adoption (castle-doctrine laws, all cohorts; windows 3/3/3 years).
cs = load_castle(cohort_only_2006=False)
cs['y'] = 100 * cs.l_homicide
cs['ctrl'] = cs.region.map({'SouthNT': 'base', 'OtherNT': 'placebo'}).fillna('treated')
st = gdd_staggered(cs, 'y', 'state', 'year', 'effyear', 'ctrl', 'base', 'placebo',
                   T1=3, T0=3, T2=3, weights='size', sign=1, horizons=True)
print(f"\nstaggered: cohorts {st['cohorts']}, M_B={st['MB']:.2f}, M_B^C={st['MB_C']:.2f}, "
      f"M_B^M={st['MB_M']:.2f}, kappa={st['kappa']:.2f}, bounds: {st['L_aggregated']:.2f} / "
      f"{st['L_cohort_specific']:.2f} / {st['L_max_cohort']:.2f}")
print(event_study(cs, 'y', 'state', 'year', 'effyear', 'ctrl', 'base', 'placebo', 3, 3, 3, 'size').round(2).to_string(index=False))
